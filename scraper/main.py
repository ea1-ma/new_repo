"""
Single-cell / single-nucleus RNA-seq data scraper.

Downloads gene × cell count matrices (raw + processed) with full metadata for:
  - All lung cell types (HLCA, LungMAP, Travaglini, Deprez, …)
  - All blood / hematopoietic cell types (Tabula Sapiens, HCA, GEO atlases)

Data sources
------------
1. CellxGene Census  – programmatic SDK query + full h5ad downloads
2. LungMAP portal    – REST API + cell-card HTML scrape
3. NCBI GEO          – curated GSE accession list

Usage
-----
# Full scrape (all sources, all tissues):
    python main.py scrape --output-dir ./data

# Lung only:
    python main.py scrape --output-dir ./data --tissue lung

# Blood only:
    python main.py scrape --output-dir ./data --tissue blood

# Single GEO accession:
    python main.py geo --accession GSE171524 --output-dir ./data

# Show cell type list:
    python main.py cell-types
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import click
from rich.console import Console
from rich.logging import RichHandler
from rich.table import Table

console = Console()


def _setup_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(message)s",
        datefmt="[%X]",
        handlers=[RichHandler(console=console, rich_tracebacks=True)],
    )
    # Silence noisy third-party loggers
    for noisy in ("urllib3", "requests", "botocore", "s3transfer", "boto3"):
        logging.getLogger(noisy).setLevel(logging.WARNING)


# ---------------------------------------------------------------------------
# CLI root
# ---------------------------------------------------------------------------

@click.group()
@click.option("--verbose", "-v", is_flag=True, default=False,
              help="Enable debug logging.")
@click.pass_context
def cli(ctx: click.Context, verbose: bool) -> None:
    """scRNA-seq / snRNA-seq atlas scraper for lung and blood cell types."""
    ctx.ensure_object(dict)
    ctx.obj["verbose"] = verbose
    _setup_logging(verbose)


# ---------------------------------------------------------------------------
# Command: cell-types
# ---------------------------------------------------------------------------

@cli.command("cell-types")
@click.option("--tissue", type=click.Choice(["lung", "blood", "all"]),
              default="all", show_default=True)
def list_cell_types(tissue: str) -> None:
    """Print all configured cell types and their CL ontology IDs."""
    # Import here to keep startup fast
    sys.path.insert(0, str(Path(__file__).parent))
    from config import ALL_LUNG_CELL_TYPES, ALL_BLOOD_CELL_TYPES  # noqa: PLC0415

    cell_types = (
        ALL_LUNG_CELL_TYPES if tissue == "lung"
        else ALL_BLOOD_CELL_TYPES if tissue == "blood"
        else ALL_LUNG_CELL_TYPES + ALL_BLOOD_CELL_TYPES
    )

    table = Table(title=f"Configured cell types ({tissue})", show_lines=True)
    table.add_column("Name", style="cyan")
    table.add_column("CL term", style="yellow")
    table.add_column("Tissue", style="green")
    table.add_column("Category")
    table.add_column("Subcategory")

    seen = set()
    for ct in cell_types:
        key = (ct.name, ct.cl_term)
        if key in seen:
            continue
        seen.add(key)
        table.add_row(ct.name, ct.cl_term, ct.tissue_group,
                      ct.category, ct.subcategory)

    console.print(table)
    console.print(f"\n[bold]Total unique cell types: {len(seen)}[/bold]")


# ---------------------------------------------------------------------------
# Command: scrape (full pipeline)
# ---------------------------------------------------------------------------

@cli.command("scrape")
@click.option("--output-dir", "-o", required=True,
              type=click.Path(file_okay=False, path_type=Path),
              help="Root directory for all downloaded data.")
@click.option("--tissue", type=click.Choice(["lung", "blood", "all"]),
              default="all", show_default=True,
              help="Which tissue group to scrape.")
@click.option("--sources", default="cellxgene,lungmap,geo",
              show_default=True,
              help="Comma-separated list of sources to include.")
@click.option("--census-only", is_flag=True, default=False,
              help="Use Census SDK query only (no full h5ad collection downloads).")
@click.option("--skip-geo", is_flag=True, default=False,
              help="Skip NCBI GEO downloads.")
@click.option("--skip-lungmap", is_flag=True, default=False,
              help="Skip LungMAP downloads.")
@click.option("--max-cells", type=int, default=None,
              help="Cap cells per Census query (useful for testing).")
@click.pass_context
def scrape(
    ctx: click.Context,
    output_dir: Path,
    tissue: str,
    sources: str,
    census_only: bool,
    skip_geo: bool,
    skip_lungmap: bool,
    max_cells: int | None,
) -> None:
    """Run the full scraping pipeline."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))

    from scrapers.cellxgene import CellxGeneCensusScraper  # noqa: PLC0415
    from scrapers.lungmap import LungMAPScraper             # noqa: PLC0415
    from scrapers.geo import GEOScraper                     # noqa: PLC0415
    from utils.io_utils import summarise_adata, write_scrape_report  # noqa: PLC0415

    output_dir.mkdir(parents=True, exist_ok=True)
    active_sources = [s.strip() for s in sources.split(",")]
    report: dict = {}

    # ------------------------------------------------------------------
    # CellxGene Census
    # ------------------------------------------------------------------
    if "cellxgene" in active_sources:
        console.rule("[bold blue]CellxGene Census[/bold blue]")
        scraper = CellxGeneCensusScraper(output_dir)

        if tissue in ("lung", "all"):
            console.print("[cyan]Scraping lung cell types via Census…[/cyan]")
            try:
                results = scraper.scrape_lung_atlas(
                    use_census_api=True,
                    download_full_hlca=not census_only,
                )
                if "census_lung" in results:
                    report["census_lung"] = summarise_adata(results["census_lung"])
            except Exception as exc:
                logging.getLogger(__name__).error("Census lung scrape failed: %s", exc)

            if not census_only:
                try:
                    travaglini_paths = scraper.scrape_travaglini_2020()
                    report["travaglini_2020"] = {"paths": [str(p) for p in travaglini_paths]}
                except Exception as exc:
                    logging.getLogger(__name__).error("Travaglini download failed: %s", exc)

        if tissue in ("blood", "all"):
            console.print("[cyan]Scraping blood cell types via Census…[/cyan]")
            try:
                results = scraper.scrape_blood_atlas(
                    use_census_api=True,
                    download_immune_census=not census_only,
                )
                if "census_blood" in results:
                    report["census_blood"] = summarise_adata(results["census_blood"])
            except Exception as exc:
                logging.getLogger(__name__).error("Census blood scrape failed: %s", exc)

        if tissue == "all" and not census_only:
            console.print("[cyan]Downloading Tabula Sapiens…[/cyan]")
            try:
                ts_paths = scraper.scrape_tabula_sapiens()
                report["tabula_sapiens"] = {"paths": [str(p) for p in ts_paths]}
            except Exception as exc:
                logging.getLogger(__name__).error("Tabula Sapiens download failed: %s", exc)

    # ------------------------------------------------------------------
    # LungMAP
    # ------------------------------------------------------------------
    if "lungmap" in active_sources and not skip_lungmap and tissue in ("lung", "all"):
        console.rule("[bold green]LungMAP[/bold green]")
        lm_scraper = LungMAPScraper(output_dir)
        try:
            lm_results = lm_scraper.scrape_known_datasets()
            report["lungmap"] = {exp: [str(p) for p in paths]
                                 for exp, paths in lm_results.items()}
        except Exception as exc:
            logging.getLogger(__name__).error("LungMAP scrape failed: %s", exc)

    # ------------------------------------------------------------------
    # NCBI GEO
    # ------------------------------------------------------------------
    if "geo" in active_sources and not skip_geo:
        from scrapers.geo import GEO_ACCESSIONS  # noqa: PLC0415

        console.rule("[bold yellow]NCBI GEO[/bold yellow]")

        if tissue == "lung":
            acc_filter = {k: v for k, v in GEO_ACCESSIONS.items()
                          if v.get("tissue") == "lung"}
        elif tissue == "blood":
            acc_filter = {k: v for k, v in GEO_ACCESSIONS.items()
                          if v.get("tissue") == "blood"}
        else:
            acc_filter = GEO_ACCESSIONS

        geo_scraper = GEOScraper(output_dir, accessions=acc_filter)
        try:
            geo_results = geo_scraper.scrape_all(save=True)
            report["geo"] = {acc: [str(p) for p in paths]
                             for acc, paths in geo_results.items()}
        except Exception as exc:
            logging.getLogger(__name__).error("GEO scrape failed: %s", exc)

    # ------------------------------------------------------------------
    # Final report
    # ------------------------------------------------------------------
    from utils.io_utils import write_scrape_report  # noqa: PLC0415
    write_scrape_report(report, output_dir / "scrape_report.json")
    console.print("\n[bold green]Scraping complete![/bold green]")
    console.print(f"Report: {output_dir / 'scrape_report.json'}")


# ---------------------------------------------------------------------------
# Command: geo (single accession)
# ---------------------------------------------------------------------------

@cli.command("geo")
@click.option("--accession", "-a", required=True,
              help="GEO series accession (e.g. GSE171524).")
@click.option("--output-dir", "-o", required=True,
              type=click.Path(file_okay=False, path_type=Path))
@click.pass_context
def scrape_geo(ctx: click.Context, accession: str, output_dir: Path) -> None:
    """Download and standardise a single GEO series."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from scrapers.geo import GEOScraper  # noqa: PLC0415
    from utils.io_utils import summarise_adata  # noqa: PLC0415

    scraper = GEOScraper(output_dir, accessions={accession: {"description": accession}})
    adatas = scraper.download_accession(accession)

    for i, adata in enumerate(adatas):
        p = scraper.save_adata(adata, accession, i)
        console.print(f"Saved: {p}")
        summary = summarise_adata(adata)
        console.print_json(data=summary)


# ---------------------------------------------------------------------------
# Command: cellxgene (query Census)
# ---------------------------------------------------------------------------

@cli.command("census")
@click.option("--cl-terms", "-c", multiple=True,
              help="Cell ontology term IDs to query (repeat for multiple).")
@click.option("--tissue-terms", "-t", multiple=True,
              help="UBERON tissue ontology term IDs (repeat for multiple).")
@click.option("--output-dir", "-o", required=True,
              type=click.Path(file_okay=False, path_type=Path))
@click.option("--max-cells", type=int, default=None)
@click.option("--tag", default="custom_query", show_default=True)
@click.pass_context
def scrape_census(
    ctx: click.Context,
    cl_terms: tuple[str, ...],
    tissue_terms: tuple[str, ...],
    output_dir: Path,
    max_cells: int | None,
    tag: str,
) -> None:
    """Query the CellxGene Census for specific cell / tissue ontology terms."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from scrapers.cellxgene import CellxGeneCensusScraper  # noqa: PLC0415
    from utils.io_utils import save_adata, summarise_adata  # noqa: PLC0415

    if not cl_terms:
        console.print("[red]Provide at least one --cl-terms value.[/red]")
        raise SystemExit(1)

    scraper = CellxGeneCensusScraper(output_dir)
    adata = scraper.fetch_adata_by_cell_types(
        cl_terms=list(cl_terms),
        tissue_uberon_terms=list(tissue_terms) or None,
        max_cells=max_cells,
        tag=tag,
    )

    out_path = output_dir / "census" / f"{tag}.h5ad"
    save_adata(adata, out_path)
    console.print_json(data=summarise_adata(adata))


# ---------------------------------------------------------------------------
# Command: list-datasets
# ---------------------------------------------------------------------------

@cli.command("list-datasets")
def list_known_datasets() -> None:
    """Print all known high-value datasets configured in config.py."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from config import KNOWN_DATASETS  # noqa: PLC0415

    table = Table(title="Known datasets", show_lines=True)
    table.add_column("ID", style="cyan")
    table.add_column("Source", style="yellow")
    table.add_column("Description")
    table.add_column("Tissues", style="green")
    table.add_column("Has raw?")

    for ds_id, cfg in KNOWN_DATASETS.items():
        table.add_row(
            ds_id,
            cfg["source"],
            cfg["description"],
            ", ".join(cfg.get("tissues", [])),
            "yes" if cfg.get("has_raw") else "no",
        )
    console.print(table)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    cli()
