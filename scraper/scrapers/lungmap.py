"""
LungMAP Data Portal scraper.

LungMAP (https://lungmap.net/) hosts the Human Lung Cell Atlas (HLCA) and
many lung-specific scRNA-seq / snRNA-seq datasets.

Endpoints used
--------------
REST API:  https://data.lungmap.net/api/
  GET /experiments        – list all experiments
  GET /experiments/{id}   – experiment metadata
  GET /files/{id}         – file metadata + download URL

LungMAP Cell Cards:  https://lungmap.net/cell-cards/
  HTML page with links to individual cell-type gene expression summaries.

Data is primarily distributed as h5ad / Seurat RDS / 10x MEX tarballs.
"""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path
from typing import Optional

import anndata as ad
import pandas as pd
import requests
from bs4 import BeautifulSoup

logger = logging.getLogger(__name__)

LUNGMAP_API = "https://data.lungmap.net/api"
LUNGMAP_CELL_CARDS = "https://lungmap.net/cell-cards/"

# Known stable dataset URLs from LungMAP (as of 2024)
LUNGMAP_DATASETS = {
    "hlca_postnatal": {
        "description": "LungMAP HLCA – postnatal human lung (all cell types)",
        "experiment_ids": ["LMEX0000004488", "LMEX0000004489"],
    },
    "hlca_fetal": {
        "description": "LungMAP HLCA – fetal human lung",
        "experiment_ids": ["LMEX0000003503"],
    },
    "pbmc_reference": {
        "description": "LungMAP PBMC / immune reference",
        "experiment_ids": ["LMEX0000004130"],
    },
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _get(url: str, params: dict | None = None, retries: int = 5,
         headers: dict | None = None) -> requests.Response:
    delay = 2.0
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, headers=headers, timeout=60)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            logger.warning("GET %s failed (%s) – retrying in %.0fs", url, exc, delay)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def _download_file(url: str, dest: Path, retries: int = 5) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        logger.info("Already exists, skipping: %s", dest)
        return dest
    delay = 2.0
    for attempt in range(retries):
        try:
            with requests.get(url, stream=True, timeout=300) as resp:
                resp.raise_for_status()
                total = int(resp.headers.get("content-length", 0))
                downloaded = 0
                with open(dest, "wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        fh.write(chunk)
                        downloaded += len(chunk)
                        if total and downloaded % (50 << 20) < (1 << 20):
                            logger.debug("  %.1f%%", downloaded / total * 100)
            return dest
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            if dest.exists():
                dest.unlink()
            logger.warning("Attempt %d failed (%s) – retrying in %.0fs",
                           attempt + 1, exc, delay)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


# ---------------------------------------------------------------------------
# LungMAP REST API client
# ---------------------------------------------------------------------------

class LungMAPClient:
    """Wraps the LungMAP Data Portal REST API."""

    def __init__(self, api_base: str = LUNGMAP_API):
        self.api = api_base.rstrip("/")

    # -- Experiments ----------------------------------------------------------

    def list_experiments(self, organism: str = "Homo sapiens") -> list[dict]:
        url = f"{self.api}/experiments"
        params = {"organism": organism}
        try:
            resp = _get(url, params=params)
            data = resp.json()
            return data if isinstance(data, list) else data.get("data", [])
        except Exception as exc:
            logger.warning("Could not list LungMAP experiments: %s", exc)
            return []

    def get_experiment(self, experiment_id: str) -> dict:
        url = f"{self.api}/experiments/{experiment_id}"
        return _get(url).json()

    # -- Files ----------------------------------------------------------------

    def list_experiment_files(self, experiment_id: str) -> list[dict]:
        exp = self.get_experiment(experiment_id)
        return exp.get("files", [])

    def get_file_download_url(self, file_id: str) -> Optional[str]:
        url = f"{self.api}/files/{file_id}"
        try:
            meta = _get(url).json()
            return meta.get("download_url") or meta.get("url")
        except Exception as exc:
            logger.warning("Could not get download URL for file %s: %s", file_id, exc)
            return None

    # -- Cell type metadata ---------------------------------------------------

    def get_cell_type_marker_genes(self, cell_type: str) -> pd.DataFrame:
        """Query LungMAP for marker genes associated with a cell type name."""
        url = f"{self.api}/cell_cards"
        try:
            resp = _get(url, params={"cell_type": cell_type})
            return pd.DataFrame(resp.json())
        except Exception as exc:
            logger.warning("Marker gene query failed for %s: %s", cell_type, exc)
            return pd.DataFrame()


# ---------------------------------------------------------------------------
# Cell Cards HTML scraper
# ---------------------------------------------------------------------------

class LungMAPCellCardsScraper:
    """
    Scrapes the LungMAP Cell Cards page to discover all annotated cell types
    and their associated marker gene tables and expression data links.
    """

    def __init__(self, output_dir: Path):
        self.output_dir = Path(output_dir) / "lungmap" / "cell_cards"
        self.output_dir.mkdir(parents=True, exist_ok=True)

    def scrape_cell_card_index(self) -> pd.DataFrame:
        """Fetch the cell cards index page and parse all cell type links."""
        logger.info("[LungMAP] Fetching cell cards index: %s", LUNGMAP_CELL_CARDS)
        resp = _get(LUNGMAP_CELL_CARDS)
        soup = BeautifulSoup(resp.text, "lxml")

        records = []
        # Cell cards are listed as <a> tags within the cards grid
        for card in soup.select("a[href*='/cell-cards/']"):
            href = card.get("href", "")
            if "/cell-cards/" not in href or href == LUNGMAP_CELL_CARDS:
                continue
            name = card.get_text(strip=True)
            if name:
                records.append({"name": name, "url": href if href.startswith("http")
                                 else f"https://lungmap.net{href}"})

        df = pd.DataFrame(records).drop_duplicates(subset="url")
        out = self.output_dir / "cell_card_index.csv"
        df.to_csv(out, index=False)
        logger.info("[LungMAP] Found %d cell cards → %s", len(df), out)
        return df

    def scrape_cell_card(self, cell_name: str, url: str) -> dict:
        """Parse a single cell card page: marker genes, datasets, images."""
        logger.debug("[LungMAP] Fetching cell card: %s", url)
        try:
            resp = _get(url)
        except Exception as exc:
            logger.warning("Failed to fetch cell card %s: %s", url, exc)
            return {}

        soup = BeautifulSoup(resp.text, "lxml")
        result: dict = {"name": cell_name, "url": url, "marker_genes": [],
                        "datasets": [], "ontology_id": ""}

        # Ontology ID
        for tag in soup.find_all(string=True):
            if "CL:" in tag:
                import re
                match = re.search(r"CL:\d{7}", tag)
                if match:
                    result["ontology_id"] = match.group()
                    break

        # Marker gene table
        for table in soup.find_all("table"):
            headers = [th.get_text(strip=True) for th in table.find_all("th")]
            if any("gene" in h.lower() for h in headers):
                rows = []
                for tr in table.find_all("tr")[1:]:
                    cells = [td.get_text(strip=True) for td in tr.find_all("td")]
                    if cells:
                        rows.append(dict(zip(headers, cells)))
                result["marker_genes"] = rows

        # Dataset links
        for link in soup.find_all("a", href=True):
            href = link["href"]
            if "cellxgene" in href or "geo" in href or "lungmap" in href:
                result["datasets"].append({"text": link.get_text(strip=True),
                                            "url": href})

        return result

    def scrape_all(self) -> list[dict]:
        """Scrape all cell cards and save a combined JSON."""
        index = self.scrape_cell_card_index()
        all_cards = []
        for _, row in index.iterrows():
            card = self.scrape_cell_card(row["name"], row["url"])
            all_cards.append(card)
            time.sleep(0.3)  # polite crawl rate

        out = self.output_dir / "all_cell_cards.json"
        with open(out, "w") as fh:
            json.dump(all_cards, fh, indent=2)
        logger.info("[LungMAP] Saved %d cell cards → %s", len(all_cards), out)
        return all_cards


# ---------------------------------------------------------------------------
# Main LungMAP dataset scraper
# ---------------------------------------------------------------------------

class LungMAPScraper:
    """
    Download LungMAP scRNA-seq / snRNA-seq datasets.

    Strategy
    --------
    1. Use the REST API to enumerate experiments and their file assets.
    2. For h5ad files: download and return AnnData objects.
    3. For 10x MEX tarballs: download, extract, load via scanpy.
    4. Attach rich metadata (experiment info, cell type annotations).
    """

    def __init__(self, output_dir: Path):
        self.output_dir = Path(output_dir) / "lungmap"
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.client = LungMAPClient()
        self.cell_cards = LungMAPCellCardsScraper(output_dir)

    # ------------------------------------------------------------------
    # Experiment-level download
    # ------------------------------------------------------------------

    def _classify_file(self, file_meta: dict) -> str:
        """Return file type: h5ad | rds | 10x_mex | tsv | other."""
        name = (file_meta.get("name") or file_meta.get("file_name") or "").lower()
        fmt = (file_meta.get("format") or file_meta.get("file_type") or "").lower()
        combined = name + " " + fmt
        if ".h5ad" in combined:
            return "h5ad"
        if ".rds" in combined:
            return "rds"
        if "matrix.mtx" in combined or "10x" in combined or "mex" in combined:
            return "10x_mex"
        if ".tar" in combined or ".gz" in combined:
            return "archive"
        return "other"

    def download_experiment(self, experiment_id: str) -> list[Path]:
        """Download all usable files for a given experiment."""
        exp_dir = self.output_dir / experiment_id
        exp_dir.mkdir(parents=True, exist_ok=True)

        # Save experiment metadata
        try:
            meta = self.client.get_experiment(experiment_id)
            with open(exp_dir / "experiment_metadata.json", "w") as fh:
                json.dump(meta, fh, indent=2)
        except Exception as exc:
            logger.warning("Could not fetch experiment metadata for %s: %s",
                           experiment_id, exc)
            meta = {}

        files = self.client.list_experiment_files(experiment_id)
        logger.info("[LungMAP] Experiment %s: %d files", experiment_id, len(files))

        downloaded: list[Path] = []
        for f in files:
            ftype = self._classify_file(f)
            if ftype not in ("h5ad", "10x_mex", "archive"):
                continue
            fid = f.get("file_id") or f.get("id", "")
            fname = f.get("name") or f.get("file_name") or f"{fid}.bin"
            url = f.get("download_url") or self.client.get_file_download_url(fid)
            if not url:
                continue
            dest = exp_dir / fname
            try:
                path = _download_file(url, dest)
                downloaded.append(path)
            except Exception as exc:
                logger.error("Failed to download %s: %s", fname, exc)

        return downloaded

    # ------------------------------------------------------------------
    # Load h5ad and annotate
    # ------------------------------------------------------------------

    def load_and_annotate(self, h5ad_path: Path) -> ad.AnnData:
        """Load an h5ad, flag raw vs. processed, and normalise obs columns."""
        adata = ad.read_h5ad(h5ad_path)
        logger.info("[LungMAP] Loaded %s: %d cells × %d genes",
                    h5ad_path.name, adata.n_obs, adata.n_vars)

        # Detect raw vs processed
        if "raw" in adata.layers or (adata.raw is not None):
            adata.uns["count_type"] = "raw_available"
            if adata.raw is not None:
                adata.layers["raw_counts"] = adata.raw.X
        else:
            # Heuristic: if X contains non-integer values → processed
            import scipy.sparse as sp
            sample = adata.X[:100, :100]
            if sp.issparse(sample):
                sample = sample.toarray()
            is_integer = (sample == sample.astype(int)).all()
            adata.uns["count_type"] = "raw" if is_integer else "processed_log1p"

        adata.uns["data_source"] = "lungmap"
        adata.uns["source_file"] = str(h5ad_path)
        return adata

    # ------------------------------------------------------------------
    # Load 10x MEX directory or tarball
    # ------------------------------------------------------------------

    def load_10x_mex(self, path: Path) -> Optional[ad.AnnData]:
        """Load a 10x MEX directory or .tar.gz archive into AnnData."""
        import tarfile
        import scanpy as sc

        extract_dir = path.parent / (path.stem + "_extracted")

        if tarfile.is_tarfile(path):
            logger.info("[LungMAP] Extracting %s → %s", path.name, extract_dir)
            with tarfile.open(path) as tf:
                tf.extractall(extract_dir)
            mex_dir = extract_dir
        elif path.is_dir():
            mex_dir = path
        else:
            logger.warning("Cannot load 10x MEX from %s", path)
            return None

        # Find the actual matrix directory (may be nested)
        matrix_files = list(mex_dir.rglob("matrix.mtx*"))
        if not matrix_files:
            logger.warning("No matrix.mtx found under %s", mex_dir)
            return None
        mex_root = matrix_files[0].parent

        try:
            adata = sc.read_10x_mtx(mex_root, var_names="gene_symbols")
            adata.uns["count_type"] = "raw"
            adata.uns["data_source"] = "lungmap_10x"
            adata.uns["source_file"] = str(path)
            return adata
        except Exception as exc:
            logger.error("Failed to read 10x MEX from %s: %s", mex_root, exc)
            return None

    # ------------------------------------------------------------------
    # High-level scrape
    # ------------------------------------------------------------------

    def scrape_all_experiments(
        self,
        include_cell_cards: bool = True,
    ) -> dict[str, list[Path]]:
        """
        Enumerate all LungMAP human lung experiments and download them.

        Returns a dict mapping experiment_id → list of downloaded file paths.
        """
        results: dict[str, list[Path]] = {}

        # First scrape cell cards for metadata enrichment
        if include_cell_cards:
            try:
                self.cell_cards.scrape_all()
            except Exception as exc:
                logger.warning("[LungMAP] Cell cards scrape failed: %s", exc)

        # Known high-value experiments
        for label, cfg in LUNGMAP_DATASETS.items():
            for exp_id in cfg["experiment_ids"]:
                logger.info("[LungMAP] Fetching %s – %s", label, exp_id)
                paths = self.download_experiment(exp_id)
                results[exp_id] = paths

        # Discover additional experiments via API
        try:
            experiments = self.client.list_experiments()
            logger.info("[LungMAP] Found %d experiments via API", len(experiments))

            for exp in experiments:
                exp_id = exp.get("experiment_id") or exp.get("id", "")
                if not exp_id or exp_id in results:
                    continue
                # Only grab scRNA / snRNA-seq
                assay = (exp.get("assay") or exp.get("assay_type") or "").lower()
                if not any(kw in assay for kw in ("scrna", "snrna", "single")):
                    continue
                paths = self.download_experiment(exp_id)
                results[exp_id] = paths

        except Exception as exc:
            logger.warning("[LungMAP] API experiment list failed: %s", exc)

        return results

    def scrape_known_datasets(self) -> dict[str, list[Path]]:
        """Download only the explicitly listed LUNGMAP_DATASETS."""
        results: dict[str, list[Path]] = {}
        for label, cfg in LUNGMAP_DATASETS.items():
            for exp_id in cfg["experiment_ids"]:
                logger.info("[LungMAP] %s – experiment %s", cfg["description"], exp_id)
                paths = self.download_experiment(exp_id)
                results[exp_id] = paths
        return results
