"""
NCBI GEO (Gene Expression Omnibus) scraper for scRNA-seq / snRNA-seq datasets.

Strategy
--------
1. Use GEOparse to fetch Series metadata (GSE) and their associated samples (GSM).
2. Identify supplementary files: h5ad, h5, MEX tarballs (matrix.mtx.gz bundles),
   loom, and CSV count matrices.
3. Download and normalise into AnnData objects.
4. Flag raw vs. processed counts using heuristics.

Key GEO datasets included
--------------------------
- GSE213517: Human lung scRNA-seq compendium (blood + lung)
- GSE196830: HLCA integration dataset
- GSE185538: Blood immune atlas
- GSE154826: Lung T cell atlas
- GSE150728: Human lung immune landscape
- GSE179994: Lung macrophage atlas
- GSE118184: Rare airway epithelial (ionocytes) – Ziegler 2018
- GSE132771: Human lung cell atlas – Deprez 2020 (airway)
- GSE160144: LungMAP snRNA-seq atlas
- GSE171524: Human PBMC reference (Hao 2021)
"""

from __future__ import annotations

import gzip
import io
import json
import logging
import os
import re
import shutil
import tarfile
import time
from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd
import requests
import scipy.sparse as sp

logger = logging.getLogger(__name__)

GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"
GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

# All GEO accessions to scrape (from config + extras)
GEO_ACCESSIONS: dict[str, dict] = {
    # Lung
    "GSE213517": {"description": "Human lung scRNA-seq compendium", "tissue": "lung"},
    "GSE196830": {"description": "HLCA integration (Sikkema 2023)", "tissue": "lung"},
    "GSE185538": {"description": "Human blood immune atlas", "tissue": "blood"},
    "GSE154826": {"description": "Lung T cell atlas", "tissue": "lung"},
    "GSE150728": {"description": "Human lung immune landscape (Liao 2020)", "tissue": "lung"},
    "GSE179994": {"description": "Lung macrophage atlas", "tissue": "lung"},
    "GSE118184": {"description": "Rare airway epithelial – Ziegler 2018", "tissue": "lung"},
    "GSE132771": {"description": "Airway epithelial atlas – Deprez 2020", "tissue": "lung"},
    "GSE160144": {"description": "LungMAP snRNA-seq atlas", "tissue": "lung"},
    "GSE173033": {"description": "Human lung snRNA-seq (Bhatt 2023)", "tissue": "lung"},
    "GSE136831": {"description": "IPF/lung fibrosis cell atlas (Adams 2020)", "tissue": "lung"},
    "GSE128169": {"description": "Lung immune cells atlas", "tissue": "lung"},
    # Blood / PBMC
    "GSE171524": {"description": "PBMC multimodal reference – Hao 2021", "tissue": "blood"},
    "GSE200996": {"description": "Human PBMC atlas", "tissue": "blood"},
    "GSE174072": {"description": "Human hematopoiesis atlas", "tissue": "blood"},
    "GSE181989": {"description": "Bone marrow scRNA-seq", "tissue": "blood"},
    # Stem / progenitor
    "GSE99254": {"description": "Lung stem cell atlas", "tissue": "lung"},
    "GSE103354": {"description": "Tracheal/airway stem cells", "tissue": "lung"},
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _get(url: str, params: dict | None = None, retries: int = 5,
         stream: bool = False) -> requests.Response:
    delay = 2.0
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, timeout=60, stream=stream)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            logger.warning("GET %s – attempt %d failed: %s – retry in %.0fs",
                           url, attempt + 1, exc, delay)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def _download(url: str, dest: Path, retries: int = 5) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        logger.debug("Already downloaded: %s", dest)
        return dest
    delay = 2.0
    for attempt in range(retries):
        try:
            with requests.get(url, stream=True, timeout=600) as resp:
                resp.raise_for_status()
                total = int(resp.headers.get("content-length", 0))
                done = 0
                with open(dest, "wb") as fh:
                    for chunk in resp.iter_content(1 << 20):
                        fh.write(chunk)
                        done += len(chunk)
                        if total and done % (100 << 20) < (1 << 20):
                            logger.debug("  %.1f%%  %s", done / total * 100, dest.name)
            logger.info("Downloaded %s", dest.name)
            return dest
        except requests.RequestException as exc:
            if dest.exists():
                dest.unlink()
            if attempt == retries - 1:
                raise
            logger.warning("Download attempt %d failed (%s): %s", attempt + 1, exc, dest.name)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def _is_integer_matrix(X) -> bool:
    """Heuristic: return True if X looks like raw integer counts."""
    if sp.issparse(X):
        sample = X[:min(200, X.shape[0]), :min(200, X.shape[1])].toarray()
    else:
        sample = np.array(X[:200, :200])
    return bool((sample == sample.astype(int)).all() and sample.max() > 1)


# ---------------------------------------------------------------------------
# GEO FTP utilities
# ---------------------------------------------------------------------------

def _gse_ftp_dir(accession: str) -> str:
    """Return the GEO FTP path for a GSE accession."""
    prefix = accession[:6] + "nnn"  # e.g. GSE213nnn
    return f"{GEO_FTP}/{prefix}/{accession}"


def _list_supplementary_files(accession: str) -> list[dict]:
    """
    Scrape the GEO SOFT record to get supplementary file names and FTP URLs.
    Returns list of dicts with keys: name, url, size_mb.
    """
    soft_url = f"{GEO_SOFT_URL}?acc={accession}&targ=self&form=text&view=full"
    try:
        resp = _get(soft_url)
    except Exception as exc:
        logger.warning("[GEO] Could not fetch SOFT for %s: %s", accession, exc)
        return []

    files = []
    for line in resp.text.splitlines():
        if "!Series_supplementary_file" in line or "!Sample_supplementary_file" in line:
            match = re.search(r"ftp://[^\s]+", line)
            if match:
                ftp_url = match.group().replace("ftp://", "https://")
                name = ftp_url.rsplit("/", 1)[-1]
                files.append({"name": name, "url": ftp_url})

    # Also try the suppl/ subdirectory listing via HTTPS
    suppl_url = f"{_gse_ftp_dir(accession)}/suppl/"
    try:
        page = _get(suppl_url.replace("https://ftp.ncbi.nlm.nih.gov",
                                      "https://ftp.ncbi.nlm.nih.gov"))
        for line in page.text.splitlines():
            match = re.search(r'href="([^"]+)"', line)
            if match:
                fname = match.group(1)
                if fname.endswith(("/", "?", "#")):
                    continue
                furl = suppl_url + fname
                if not any(f["url"] == furl for f in files):
                    files.append({"name": fname, "url": furl})
    except Exception:
        pass

    return files


def _prioritise_files(files: list[dict]) -> list[dict]:
    """
    Sort supplementary files by priority:
    h5ad > h5/hdf5 > tar.gz (MEX) > loom > tsv/csv > other.
    """
    priority = {".h5ad": 0, ".h5": 1, ".hdf5": 1, ".tar.gz": 2,
                ".tar.bz2": 2, ".loom": 3, ".csv.gz": 4, ".tsv.gz": 4}

    def score(f: dict) -> int:
        name = f["name"].lower()
        for ext, s in priority.items():
            if name.endswith(ext):
                return s
        return 99

    return sorted(files, key=score)


# ---------------------------------------------------------------------------
# Loaders for various file formats
# ---------------------------------------------------------------------------

def _load_h5ad(path: Path) -> ad.AnnData:
    adata = ad.read_h5ad(path)
    flag_raw_vs_processed(adata)
    adata.uns["source_file"] = str(path)
    adata.uns["data_source"] = "geo_h5ad"
    return adata


def _load_loom(path: Path) -> ad.AnnData:
    import scanpy as sc
    adata = sc.read_loom(path)
    flag_raw_vs_processed(adata)
    adata.uns["source_file"] = str(path)
    adata.uns["data_source"] = "geo_loom"
    return adata


def _load_mex_archive(path: Path, extract_dir: Path) -> Optional[ad.AnnData]:
    """Extract a tar.gz containing 10x MEX files and load with scanpy."""
    import scanpy as sc

    extract_dir.mkdir(parents=True, exist_ok=True)
    try:
        with tarfile.open(path) as tf:
            tf.extractall(extract_dir)
    except Exception as exc:
        logger.warning("Failed to extract %s: %s", path, exc)
        return None

    matrix_files = list(extract_dir.rglob("matrix.mtx*"))
    if not matrix_files:
        logger.warning("No matrix.mtx in %s", path)
        return None

    mex_dir = matrix_files[0].parent
    try:
        adata = sc.read_10x_mtx(mex_dir, var_names="gene_symbols")
        flag_raw_vs_processed(adata)
        adata.uns["source_file"] = str(path)
        adata.uns["data_source"] = "geo_10x_mex"
        return adata
    except Exception as exc:
        logger.warning("scanpy failed to read MEX from %s: %s", mex_dir, exc)
        return None


def _load_h5(path: Path) -> Optional[ad.AnnData]:
    """Load HDF5 (10x h5 or custom) into AnnData."""
    import scanpy as sc
    try:
        adata = sc.read_10x_h5(path)
        flag_raw_vs_processed(adata)
        adata.uns["source_file"] = str(path)
        adata.uns["data_source"] = "geo_h5"
        return adata
    except Exception:
        pass
    try:
        adata = ad.read_h5ad(path)
        flag_raw_vs_processed(adata)
        adata.uns["source_file"] = str(path)
        adata.uns["data_source"] = "geo_h5_anndata"
        return adata
    except Exception as exc:
        logger.warning("Could not load h5 %s: %s", path, exc)
        return None


def flag_raw_vs_processed(adata: ad.AnnData) -> None:
    """
    Annotate adata.uns['count_type'] as 'raw' or 'processed_log1p'.

    Heuristics:
    - If adata.raw exists → raw is available.
    - If 'counts' / 'raw_counts' / 'spliced' in adata.layers → raw present.
    - If X has integer values only → raw.
    - Else → processed (normalised / log-transformed).
    """
    if adata.raw is not None:
        adata.uns["count_type"] = "raw_available_in_raw_slot"
        adata.layers["raw_counts"] = adata.raw.X
        return

    raw_layer_names = {"counts", "raw_counts", "raw", "spliced", "unspliced"}
    for lname in raw_layer_names:
        if lname in adata.layers:
            adata.uns["count_type"] = f"raw_in_layer_{lname}"
            adata.layers["raw_counts"] = adata.layers[lname]
            return

    if _is_integer_matrix(adata.X):
        adata.uns["count_type"] = "raw"
    else:
        adata.uns["count_type"] = "processed_log1p"


# ---------------------------------------------------------------------------
# GEO scraper
# ---------------------------------------------------------------------------

class GEOScraper:
    """
    Downloads scRNA-seq / snRNA-seq datasets from NCBI GEO.

    For each GSE accession:
    1. Fetch supplementary file list from SOFT record.
    2. Prioritise h5ad > h5 > MEX > loom.
    3. Download, load, flag raw/processed, save standardised h5ad.
    4. Parse sample metadata (GSM SOFT) for clustering/annotation tables.
    """

    def __init__(self, output_dir: Path, accessions: dict[str, dict] | None = None):
        self.output_dir = Path(output_dir) / "geo"
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.accessions = accessions or GEO_ACCESSIONS

    # ------------------------------------------------------------------
    # Sample / series metadata
    # ------------------------------------------------------------------

    def _fetch_series_metadata(self, accession: str) -> dict:
        """Parse GSE SOFT record for series-level metadata."""
        soft_url = f"{GEO_SOFT_URL}?acc={accession}&targ=self&form=text&view=full"
        try:
            resp = _get(soft_url)
            meta: dict = {"accession": accession, "samples": [], "title": "",
                          "summary": "", "overall_design": ""}
            for line in resp.text.splitlines():
                if line.startswith("!Series_title"):
                    meta["title"] = line.split("=", 1)[-1].strip()
                elif line.startswith("!Series_summary"):
                    meta["summary"] += line.split("=", 1)[-1].strip() + " "
                elif line.startswith("!Series_overall_design"):
                    meta["overall_design"] += line.split("=", 1)[-1].strip() + " "
                elif line.startswith("!Series_sample_id"):
                    meta["samples"].append(line.split("=", 1)[-1].strip())
            return meta
        except Exception as exc:
            logger.warning("[GEO] Could not fetch metadata for %s: %s", accession, exc)
            return {"accession": accession}

    def _fetch_sample_metadata(self, gsm_ids: list[str]) -> pd.DataFrame:
        """Batch-fetch GSM metadata and return as DataFrame."""
        records = []
        for gsm in gsm_ids:
            url = f"{GEO_SOFT_URL}?acc={gsm}&targ=self&form=text&view=full"
            try:
                resp = _get(url)
                rec: dict = {"gsm_id": gsm}
                for line in resp.text.splitlines():
                    for key in ("title", "source_name_ch1", "organism_ch1",
                                "characteristics_ch1", "data_processing",
                                "library_strategy", "library_source"):
                        prefix = f"!Sample_{key}"
                        if line.startswith(prefix):
                            val = line.split("=", 1)[-1].strip()
                            existing = rec.get(key, "")
                            rec[key] = (existing + " | " + val).strip(" | ")
                records.append(rec)
                time.sleep(0.2)
            except Exception as exc:
                logger.warning("[GEO] Metadata fetch failed for %s: %s", gsm, exc)
        return pd.DataFrame(records)

    # ------------------------------------------------------------------
    # Download one accession
    # ------------------------------------------------------------------

    def download_accession(self, accession: str) -> list[ad.AnnData]:
        """
        Download and load all usable data files for a GEO series.
        Returns list of AnnData objects (one per file/sample).
        """
        acc_dir = self.output_dir / accession
        acc_dir.mkdir(parents=True, exist_ok=True)

        # Series metadata
        meta = self._fetch_series_metadata(accession)
        meta_path = acc_dir / "series_metadata.json"
        with open(meta_path, "w") as fh:
            json.dump(meta, fh, indent=2)

        # Supplementary files
        files = _list_supplementary_files(accession)
        files = _prioritise_files(files)
        logger.info("[GEO] %s – %d supplementary files", accession, len(files))

        if not files:
            logger.warning("[GEO] No supplementary files found for %s", accession)
            return []

        adatas: list[ad.AnnData] = []
        seen_barcodes: set = set()

        for finfo in files:
            fname = finfo["name"]
            url = finfo["url"]
            dest = acc_dir / fname

            # Skip non-data files
            if not any(fname.lower().endswith(ext) for ext in
                       (".h5ad", ".h5", ".hdf5", ".loom",
                        ".tar.gz", ".tar.bz2", ".mtx.gz")):
                continue

            try:
                _download(url, dest)
            except Exception as exc:
                logger.error("[GEO] Download failed %s: %s", fname, exc)
                continue

            adata = None
            name_lower = fname.lower()

            if name_lower.endswith(".h5ad"):
                adata = _load_h5ad(dest)
            elif name_lower.endswith((".h5", ".hdf5")):
                adata = _load_h5(dest)
            elif name_lower.endswith(".loom"):
                adata = _load_loom(dest)
            elif name_lower.endswith((".tar.gz", ".tar.bz2")):
                extract_dir = acc_dir / (fname.replace(".tar.gz", "")
                                               .replace(".tar.bz2", ""))
                adata = _load_mex_archive(dest, extract_dir)

            if adata is None:
                continue

            # Deduplicate by barcodes (avoid loading the same cells twice)
            if len(seen_barcodes) and set(adata.obs_names) <= seen_barcodes:
                logger.debug("[GEO] Skipping duplicate barcodes in %s", fname)
                continue
            seen_barcodes |= set(adata.obs_names)

            # Attach series metadata
            adata.uns["geo_accession"] = accession
            adata.uns["geo_title"] = meta.get("title", "")
            adata.uns["geo_summary"] = meta.get("summary", "")
            adata.uns["source_file"] = fname

            adatas.append(adata)
            logger.info("[GEO] Loaded %s: %d cells × %d genes  type=%s",
                        fname, adata.n_obs, adata.n_vars,
                        adata.uns.get("count_type", "unknown"))

        # Fetch sample metadata if GSM IDs were found
        gsm_ids = meta.get("samples", [])
        if gsm_ids:
            logger.info("[GEO] Fetching metadata for %d GSM records", len(gsm_ids[:50]))
            gsm_df = self._fetch_sample_metadata(gsm_ids[:50])
            gsm_path = acc_dir / "sample_metadata.csv"
            gsm_df.to_csv(gsm_path, index=False)
            # Attach to each AnnData in uns
            for adata in adatas:
                adata.uns["sample_metadata"] = gsm_df.to_dict(orient="records")

        return adatas

    # ------------------------------------------------------------------
    # Save standardised outputs
    # ------------------------------------------------------------------

    def save_adata(self, adata: ad.AnnData, accession: str, idx: int = 0) -> Path:
        """Save an AnnData to compressed h5ad in the output directory."""
        out_dir = self.output_dir / accession
        out_dir.mkdir(parents=True, exist_ok=True)
        fname = f"{accession}_{idx:02d}_count_{adata.uns.get('count_type', 'unknown')}.h5ad"
        out_path = out_dir / fname
        adata.write_h5ad(out_path, compression="gzip")
        logger.info("[GEO] Saved → %s", out_path)
        return out_path

    # ------------------------------------------------------------------
    # High-level scrape
    # ------------------------------------------------------------------

    def scrape_all(self, save: bool = True) -> dict[str, list[Path]]:
        """
        Scrape all configured GEO accessions.

        Returns mapping accession → list of saved h5ad paths.
        """
        results: dict[str, list[Path]] = {}

        for accession, cfg in self.accessions.items():
            logger.info("=" * 60)
            logger.info("[GEO] Scraping %s – %s", accession, cfg["description"])
            logger.info("=" * 60)

            try:
                adatas = self.download_accession(accession)
            except Exception as exc:
                logger.error("[GEO] Failed to scrape %s: %s", accession, exc)
                results[accession] = []
                continue

            paths: list[Path] = []
            if save:
                for i, adata in enumerate(adatas):
                    try:
                        p = self.save_adata(adata, accession, i)
                        paths.append(p)
                    except Exception as exc:
                        logger.error("[GEO] Save failed for %s[%d]: %s", accession, i, exc)

            results[accession] = paths

        # Write summary
        summary = {acc: [str(p) for p in paths]
                   for acc, paths in results.items()}
        summary_path = self.output_dir / "geo_scrape_summary.json"
        with open(summary_path, "w") as fh:
            json.dump(summary, fh, indent=2)
        logger.info("[GEO] Summary written to %s", summary_path)

        return results

    def scrape_lung(self, save: bool = True) -> dict[str, list[Path]]:
        lung_acc = {k: v for k, v in self.accessions.items()
                    if v.get("tissue") == "lung"}
        return GEOScraper(
            self.output_dir.parent,
            accessions=lung_acc,
        ).scrape_all(save=save)

    def scrape_blood(self, save: bool = True) -> dict[str, list[Path]]:
        blood_acc = {k: v for k, v in self.accessions.items()
                     if v.get("tissue") == "blood"}
        return GEOScraper(
            self.output_dir.parent,
            accessions=blood_acc,
        ).scrape_all(save=save)
