"""
I/O utilities for saving, loading, and summarising scRNA-seq AnnData objects.

Conventions
-----------
- Raw integer counts are always stored in adata.layers['raw_counts'].
- Normalised / log-transformed counts are in adata.X.
- adata.uns['count_type'] describes the data in .X:
    'raw'              – .X contains raw integer counts
    'raw_available_in_raw_slot' – adata.raw holds raw; .X is processed
    'processed_log1p'  – .X is log1p-normalised
    'raw_in_layer_*'   – raw is in a named layer
- Full cell metadata (obs) is preserved as-is from the source.
- adata.uns['data_source'] names the origin (cellxgene_census, lungmap, geo_*).
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------

def save_adata(
    adata: ad.AnnData,
    path: Path,
    *,
    compression: str = "gzip",
    overwrite: bool = False,
) -> Path:
    """
    Write *adata* to an h5ad file.

    The function:
    - Ensures sparse matrices are in CSR format (saves memory on disk).
    - Adds a ``saved_path`` entry to ``adata.uns``.
    """
    path = Path(path)
    if path.exists() and not overwrite:
        logger.info("Already exists (skip): %s", path)
        return path

    path.parent.mkdir(parents=True, exist_ok=True)

    # Canonicalise sparse format
    if sp.issparse(adata.X) and not sp.isspmatrix_csr(adata.X):
        adata.X = adata.X.tocsr()
    for layer in adata.layers:
        if sp.issparse(adata.layers[layer]) and not sp.isspmatrix_csr(adata.layers[layer]):
            adata.layers[layer] = adata.layers[layer].tocsr()

    adata.uns["saved_path"] = str(path)
    adata.write_h5ad(path, compression=compression)
    logger.info("Saved %d × %d  →  %s", adata.n_obs, adata.n_vars, path)
    return path


def save_metadata(
    adata: ad.AnnData,
    out_dir: Path,
    prefix: str = "dataset",
) -> dict[str, Path]:
    """
    Export obs, var, and uns as separate TSV / JSON files alongside the h5ad.

    Returns a dict of output paths.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}

    # Cell (obs) metadata
    obs_path = out_dir / f"{prefix}_obs_metadata.tsv.gz"
    adata.obs.to_csv(obs_path, sep="\t", compression="gzip")
    paths["obs"] = obs_path

    # Gene (var) metadata
    var_path = out_dir / f"{prefix}_var_metadata.tsv.gz"
    adata.var.to_csv(var_path, sep="\t", compression="gzip")
    paths["var"] = var_path

    # uns (dataset-level metadata)
    uns_serialisable = {}
    for k, v in adata.uns.items():
        try:
            json.dumps(v)
            uns_serialisable[k] = v
        except (TypeError, ValueError):
            uns_serialisable[k] = str(v)

    uns_path = out_dir / f"{prefix}_uns_metadata.json"
    with open(uns_path, "w") as fh:
        json.dump(uns_serialisable, fh, indent=2)
    paths["uns"] = uns_path

    # Embeddings / reductions (obsm)
    if adata.obsm:
        obsm_path = out_dir / f"{prefix}_obsm.npz"
        np.savez_compressed(obsm_path, **{k: np.array(v) for k, v in adata.obsm.items()})
        paths["obsm"] = obsm_path

    logger.debug("Metadata saved to %s", out_dir)
    return paths


# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------

def load_adata(path: Path) -> ad.AnnData:
    """Load an h5ad and ensure raw_counts layer is present if possible."""
    adata = ad.read_h5ad(path)

    if "raw_counts" not in adata.layers and adata.raw is not None:
        adata.layers["raw_counts"] = adata.raw.X

    logger.info("Loaded %s: %d × %d  count_type=%s",
                Path(path).name, adata.n_obs, adata.n_vars,
                adata.uns.get("count_type", "unknown"))
    return adata


# ---------------------------------------------------------------------------
# Summarise
# ---------------------------------------------------------------------------

def summarise_adata(adata: ad.AnnData) -> dict:
    """Return a dict of key statistics for a quick sanity check."""
    info: dict = {
        "n_cells": adata.n_obs,
        "n_genes": adata.n_vars,
        "count_type": adata.uns.get("count_type", "unknown"),
        "data_source": adata.uns.get("data_source", "unknown"),
        "obs_columns": list(adata.obs.columns),
        "var_columns": list(adata.var.columns),
        "layers": list(adata.layers.keys()),
        "obsm_keys": list(adata.obsm.keys()),
        "has_raw_slot": adata.raw is not None,
    }

    # Cell type distribution
    for col in ("cell_type", "cell_type_ontology_term_id", "cell_type_label",
                "leiden", "louvain", "cluster", "seurat_clusters"):
        if col in adata.obs.columns:
            info[f"cell_type_col_{col}_n_categories"] = adata.obs[col].nunique()
            info[f"cell_type_col_{col}_top10"] = (
                adata.obs[col].value_counts().head(10).to_dict()
            )
            break

    # Tissue
    for col in ("tissue", "tissue_ontology_term_id", "organ", "tissue_type"):
        if col in adata.obs.columns:
            info["tissues"] = adata.obs[col].unique().tolist()[:20]
            break

    # Sparsity
    if sp.issparse(adata.X):
        total = adata.n_obs * adata.n_vars
        nnz = adata.X.nnz
        info["sparsity"] = round(1 - nnz / total, 4) if total > 0 else None
        info["mean_counts_per_cell"] = float(np.array(adata.X.sum(axis=1)).mean())
    return info


def write_scrape_report(
    results: dict[str, dict],
    out_path: Path,
) -> None:
    """
    Write a JSON report summarising all scraped datasets.

    *results* should be a dict mapping dataset_id → summarise_adata() output.
    """
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(results, fh, indent=2, default=str)
    logger.info("Scrape report written → %s", out_path)


# ---------------------------------------------------------------------------
# Matrix I/O helpers
# ---------------------------------------------------------------------------

def sparse_to_df(X: sp.spmatrix | np.ndarray,
                 obs_names: pd.Index,
                 var_names: pd.Index,
                 max_genes: int = 5000) -> pd.DataFrame:
    """
    Convert a (possibly sparse) count matrix to a pandas DataFrame.
    Clips to *max_genes* most variable genes to keep memory reasonable.
    """
    if sp.issparse(X):
        dense = X.toarray()
    else:
        dense = np.array(X)

    if dense.shape[1] > max_genes:
        variance = dense.var(axis=0)
        top_idx = np.argsort(variance)[::-1][:max_genes]
        dense = dense[:, top_idx]
        var_names = var_names[top_idx]

    return pd.DataFrame(dense, index=obs_names, columns=var_names)


def concatenate_adatas(adatas: list[ad.AnnData], batch_key: str = "dataset") -> ad.AnnData:
    """
    Concatenate a list of AnnData objects with outer join on genes.
    Adds a *batch_key* column to obs identifying the source dataset.
    """
    if not adatas:
        raise ValueError("Empty list of AnnData objects")
    if len(adatas) == 1:
        return adatas[0].copy()

    keys = [a.uns.get("data_source", f"batch_{i}") for i, a in enumerate(adatas)]
    combined = ad.concat(adatas, keys=keys, label=batch_key, join="outer")
    combined.obs_names_make_unique()
    return combined
