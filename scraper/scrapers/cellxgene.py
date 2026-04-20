"""
CellxGene Discover Census scraper.

Uses the `cellxgene-census` Python SDK to:
  1. Query the Census for cells matching our cell type / tissue filters.
  2. Download raw counts (raw.X) and processed counts (X / log1p-normalised).
  3. Retrieve full obs (cell) and var (gene) metadata including clustering labels.
  4. Optionally download whole collection h5ad files from the CellxGene REST API.

References
----------
- Census Python SDK:  https://chanzuckerberg.github.io/cellxgene-census/
- REST API docs:       https://api.cellxgene.cziscience.com/
- HLCA collection:    https://cellxgene.cziscience.com/collections/b52eb423-5d0d-4645-b217-e1c6d38b2e72
"""

from __future__ import annotations

import json
import logging
import os
import time
from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd
import requests

logger = logging.getLogger(__name__)

CENSUS_BASE_URL = "https://api.cellxgene.cziscience.com"
CENSUS_VERSION = "stable"  # or e.g. "2023-12-15"


# ---------------------------------------------------------------------------
# Low-level REST helpers
# ---------------------------------------------------------------------------

def _get(url: str, params: dict | None = None, retries: int = 5) -> requests.Response:
    """GET with exponential-backoff retry."""
    delay = 2.0
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, timeout=60)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            logger.warning("GET %s failed (%s) – retrying in %.0fs", url, exc, delay)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def _download_file(url: str, dest: Path, chunk_size: int = 1 << 20,
                   retries: int = 5) -> Path:
    """Stream-download a file with progress logging and retry."""
    delay = 2.0
    dest.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries):
        try:
            with requests.get(url, stream=True, timeout=120) as resp:
                resp.raise_for_status()
                total = int(resp.headers.get("content-length", 0))
                downloaded = 0
                with open(dest, "wb") as fh:
                    for chunk in resp.iter_content(chunk_size=chunk_size):
                        fh.write(chunk)
                        downloaded += len(chunk)
                        if total:
                            pct = downloaded / total * 100
                            logger.debug("  %.1f%% (%d / %d MB)", pct,
                                         downloaded >> 20, total >> 20)
            logger.info("Downloaded %s → %s", url, dest)
            return dest
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            logger.warning("Download attempt %d failed (%s) – retrying in %.0fs",
                           attempt + 1, exc, delay)
            if dest.exists():
                dest.unlink()
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


# ---------------------------------------------------------------------------
# CellxGene Discover REST API
# ---------------------------------------------------------------------------

class CellxGeneRESTClient:
    """Thin wrapper around the CellxGene Discover REST API."""

    def __init__(self, base_url: str = CENSUS_BASE_URL):
        self.base = base_url.rstrip("/")

    # -- Collections ----------------------------------------------------------

    def list_collections(self) -> list[dict]:
        url = f"{self.base}/curation/v1/collections"
        return _get(url).json()

    def get_collection(self, collection_id: str) -> dict:
        url = f"{self.base}/curation/v1/collections/{collection_id}"
        return _get(url).json()

    # -- Datasets -------------------------------------------------------------

    def list_datasets(self, collection_id: str) -> list[dict]:
        col = self.get_collection(collection_id)
        return col.get("datasets", [])

    def get_dataset_metadata(self, dataset_id: str) -> dict:
        url = f"{self.base}/curation/v1/datasets/{dataset_id}"
        return _get(url).json()

    # -- Download assets ------------------------------------------------------

    def get_download_url(self, dataset_id: str, asset_type: str = "H5AD") -> Optional[str]:
        """Return a pre-signed S3 URL for the requested asset type."""
        meta = self.get_dataset_metadata(dataset_id)
        for asset in meta.get("assets", []):
            if asset.get("filetype", "").upper() == asset_type.upper():
                return asset.get("url") or asset.get("presigned_url")
        return None

    def download_dataset(self, dataset_id: str, dest_dir: Path,
                         asset_type: str = "H5AD") -> Optional[Path]:
        """Download a dataset h5ad to *dest_dir*/<dataset_id>.h5ad."""
        url = self.get_download_url(dataset_id, asset_type)
        if url is None:
            logger.warning("No %s asset for dataset %s", asset_type, dataset_id)
            return None
        dest = dest_dir / f"{dataset_id}.h5ad"
        if dest.exists():
            logger.info("Already downloaded: %s", dest)
            return dest
        return _download_file(url, dest)

    # -- Cell metadata endpoint -----------------------------------------------

    def query_cells(
        self,
        tissue_ontology_terms: list[str] | None = None,
        cell_type_ontology_terms: list[str] | None = None,
        organism: str = "Homo sapiens",
    ) -> pd.DataFrame:
        """
        Query the /wmg/v2/query endpoint for cell counts / metadata.
        Returns a DataFrame with one row per matching dataset x cell_type combo.
        """
        payload: dict = {"organism_ontology_term_id": "NCBITaxon:9606"}
        if tissue_ontology_terms:
            payload["tissue_ontology_term_ids"] = tissue_ontology_terms
        if cell_type_ontology_terms:
            payload["cell_type_ontology_term_ids"] = cell_type_ontology_terms

        url = f"{self.base}/wmg/v2/query"
        resp = requests.post(url, json=payload, timeout=120)
        resp.raise_for_status()
        data = resp.json()

        rows = []
        for entry in data.get("snapshot_id", []):
            rows.append(entry)
        # Fallback: flatten nested structure
        if not rows:
            rows = data if isinstance(data, list) else [data]
        return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Census SDK scraper
# ---------------------------------------------------------------------------

class CellxGeneCensusScraper:
    """
    Downloads gene-x-cell matrices from the CZ CELLxGENE Census using
    the `cellxgene_census` Python SDK.

    The Census stores:
      - raw.X   : raw integer counts (preferred for downstream analysis)
      - X       : log1p-normalised expression (processed)
    Both are retrieved and saved separately.
    """

    def __init__(
        self,
        output_dir: Path,
        census_version: str = CENSUS_VERSION,
        organism: str = "homo_sapiens",
    ):
        self.output_dir = Path(output_dir)
        self.census_version = census_version
        self.organism = organism
        self.rest_client = CellxGeneRESTClient()

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _import_census():
        """Lazy import so the module loads even without cellxgene-census installed."""
        try:
            import cellxgene_census  # noqa: PLC0415
            return cellxgene_census
        except ImportError as exc:
            raise ImportError(
                "cellxgene-census is required: pip install cellxgene-census"
            ) from exc

    def _census_context(self):
        census = self._import_census()
        return census.open_soma(census_version=self.census_version)

    # ------------------------------------------------------------------
    # Core matrix-download methods
    # ------------------------------------------------------------------

    def fetch_adata_by_cell_types(
        self,
        cl_terms: list[str],
        tissue_uberon_terms: list[str] | None = None,
        obs_value_filter: str | None = None,
        max_cells: int | None = None,
        tag: str = "query",
    ) -> ad.AnnData:
        """
        Query Census for cells matching given CL / UBERON terms and return
        an AnnData with *both* raw (layer ``raw_counts``) and normalised X.

        Parameters
        ----------
        cl_terms:
            List of Cell Ontology accession IDs (e.g. ["CL:0002063"]).
        tissue_uberon_terms:
            Optional UBERON tissue filter (e.g. ["UBERON:0002048"]).
        obs_value_filter:
            Additional TileDB-SOMA filter string applied to obs.
        max_cells:
            Cap on number of cells to retrieve (useful for testing).
        tag:
            Label used in log messages.
        """
        census = self._import_census()

        # Build the obs filter string
        cl_quoted = ", ".join(f'"{t}"' for t in cl_terms)
        base_filter = f"cell_type_ontology_term_id in [{cl_quoted}]"

        if tissue_uberon_terms:
            ub_quoted = ", ".join(f'"{t}"' for t in tissue_uberon_terms)
            base_filter += f" and tissue_ontology_term_id in [{ub_quoted}]"

        if obs_value_filter:
            base_filter += f" and ({obs_value_filter})"

        logger.info("[Census] Querying %s  filter=%s", tag, base_filter)

        with self._census_context() as ctx:
            human = ctx["census_data"][self.organism]

            # Retrieve normalised X + obs/var metadata
            adata = census.get_anndata(
                census=ctx,
                organism=self.organism,
                obs_value_filter=base_filter,
                var_value_filter="feature_biotype == 'gene'",
            )

            if max_cells and adata.n_obs > max_cells:
                idx = np.random.choice(adata.n_obs, max_cells, replace=False)
                adata = adata[idx].copy()

            logger.info("[Census] Retrieved %d cells × %d genes (%s)",
                        adata.n_obs, adata.n_vars, tag)

            # Also pull raw counts into a dedicated layer
            try:
                raw_adata = census.get_anndata(
                    census=ctx,
                    organism=self.organism,
                    obs_value_filter=base_filter,
                    var_value_filter="feature_biotype == 'gene'",
                    X_name="raw",
                )
                if max_cells and raw_adata.n_obs > max_cells:
                    raw_adata = raw_adata[raw_adata.obs_names.isin(adata.obs_names)].copy()

                # Align barcodes
                common = adata.obs_names.intersection(raw_adata.obs_names)
                adata = adata[common].copy()
                raw_adata = raw_adata[common].copy()

                adata.layers["raw_counts"] = raw_adata.X.copy()
                adata.uns["has_raw_counts"] = True
                logger.info("[Census] Attached raw counts layer (%s)", tag)
            except Exception as exc:
                logger.warning("[Census] Could not retrieve raw counts (%s): %s", tag, exc)
                adata.uns["has_raw_counts"] = False

        adata.uns["census_filter"] = base_filter
        adata.uns["data_source"] = "cellxgene_census"
        adata.uns["census_version"] = self.census_version
        return adata

    # ------------------------------------------------------------------
    # Whole-collection / dataset download via REST API
    # ------------------------------------------------------------------

    def fetch_collection(
        self,
        collection_id: str,
        description: str = "",
        tissues: list[str] | None = None,
    ) -> list[Path]:
        """
        Download every h5ad dataset belonging to a CellxGene collection.
        Returns list of paths to downloaded files.
        """
        col_dir = self.output_dir / "cellxgene" / collection_id
        col_dir.mkdir(parents=True, exist_ok=True)

        datasets = self.rest_client.list_datasets(collection_id)
        logger.info("[CellxGene] Collection %s (%s) – %d datasets",
                    collection_id, description, len(datasets))

        # Save collection-level metadata
        meta_path = col_dir / "collection_metadata.json"
        with open(meta_path, "w") as fh:
            json.dump({"collection_id": collection_id,
                       "description": description,
                       "tissues": tissues,
                       "datasets": datasets}, fh, indent=2)

        paths: list[Path] = []
        for ds in datasets:
            ds_id = ds.get("dataset_id") or ds.get("id", "")
            if not ds_id:
                continue

            # Optionally filter by tissue tag in dataset metadata
            if tissues:
                ds_tissues = [
                    t.get("label", "").lower()
                    for t in ds.get("tissue", [])
                ]
                if not any(t in " ".join(ds_tissues) for t in tissues):
                    logger.debug("Skipping dataset %s (tissues: %s)", ds_id, ds_tissues)
                    continue

            path = self.rest_client.download_dataset(ds_id, col_dir)
            if path:
                paths.append(path)

        return paths

    # ------------------------------------------------------------------
    # High-level workflows
    # ------------------------------------------------------------------

    def scrape_lung_atlas(
        self,
        use_census_api: bool = True,
        download_full_hlca: bool = True,
    ) -> dict[str, ad.AnnData | list[Path]]:
        """
        Full lung atlas scrape.

        Returns a dict with:
          'census_lung': AnnData from Census query (all lung CL terms)
          'hlca_files':  list of h5ad paths from HLCA collection download
        """
        from config import LUNG_CL_TERMS, TISSUE_TERMS, KNOWN_DATASETS  # noqa: PLC0415

        results: dict = {}

        if use_census_api:
            logger.info("=== Census: lung cell types query ===")
            adata = self.fetch_adata_by_cell_types(
                cl_terms=LUNG_CL_TERMS,
                tissue_uberon_terms=TISSUE_TERMS["lung"],
                tag="lung_all",
            )
            out_path = self.output_dir / "census" / "lung_all_celltypes.h5ad"
            out_path.parent.mkdir(parents=True, exist_ok=True)
            adata.write_h5ad(out_path, compression="gzip")
            logger.info("Saved lung census AnnData → %s", out_path)
            results["census_lung"] = adata

        if download_full_hlca:
            logger.info("=== Downloading HLCA collection h5ad files ===")
            hlca_cfg = KNOWN_DATASETS["hlca_core"]
            paths = self.fetch_collection(
                collection_id=hlca_cfg["collection_id"],
                description=hlca_cfg["description"],
                tissues=hlca_cfg["tissues"],
            )
            results["hlca_files"] = paths

        return results

    def scrape_blood_atlas(
        self,
        use_census_api: bool = True,
        download_immune_census: bool = True,
    ) -> dict[str, ad.AnnData | list[Path]]:
        """Full blood / hematopoietic atlas scrape."""
        from config import BLOOD_CL_TERMS, TISSUE_TERMS, KNOWN_DATASETS  # noqa: PLC0415

        results: dict = {}

        if use_census_api:
            logger.info("=== Census: blood / hematopoietic cell types query ===")
            adata = self.fetch_adata_by_cell_types(
                cl_terms=BLOOD_CL_TERMS,
                tissue_uberon_terms=TISSUE_TERMS["blood"] + TISSUE_TERMS["bone_marrow"],
                tag="blood_all",
            )
            out_path = self.output_dir / "census" / "blood_all_celltypes.h5ad"
            out_path.parent.mkdir(parents=True, exist_ok=True)
            adata.write_h5ad(out_path, compression="gzip")
            logger.info("Saved blood census AnnData → %s", out_path)
            results["census_blood"] = adata

        if download_immune_census:
            logger.info("=== Downloading HCA immune census collection ===")
            immune_cfg = KNOWN_DATASETS["hca_immune_census"]
            paths = self.fetch_collection(
                collection_id=immune_cfg["collection_id"],
                description=immune_cfg["description"],
                tissues=immune_cfg["tissues"],
            )
            results["immune_files"] = paths

        return results

    def scrape_tabula_sapiens(self) -> list[Path]:
        """Download Tabula Sapiens (multi-tissue, includes lung + blood)."""
        from config import KNOWN_DATASETS  # noqa: PLC0415

        cfg = KNOWN_DATASETS["tabula_sapiens"]
        return self.fetch_collection(
            collection_id=cfg["collection_id"],
            description=cfg["description"],
            tissues=cfg["tissues"],
        )

    def scrape_travaglini_2020(self) -> list[Path]:
        """Download Travaglini 2020 lung atlas (12 donors, 3 compartments)."""
        from config import KNOWN_DATASETS  # noqa: PLC0415

        cfg = KNOWN_DATASETS["travaglini_2020"]
        return self.fetch_collection(
            collection_id=cfg["collection_id"],
            description=cfg["description"],
            tissues=cfg["tissues"],
        )
