"""
Cell type configuration with Cell Ontology (CL) term mappings.

Sources:
  - CellxGene Discover: https://cellxgene.cziscience.com/
  - LungMAP HLCA: https://lungmap.net/
  - NCBI GEO: https://www.ncbi.nlm.nih.gov/geo/
"""

from dataclasses import dataclass, field
from typing import Optional


@dataclass
class CellType:
    name: str
    cl_term: str           # Cell Ontology accession
    tissue_group: str      # lung | blood | universal
    category: str          # epithelial | endothelial | mesenchymal | immune | stem | hematopoietic
    subcategory: str
    aliases: list[str] = field(default_factory=list)
    raw_preferred: bool = True  # prefer raw counts when available


# ---------------------------------------------------------------------------
# LUNG – EPITHELIAL
# ---------------------------------------------------------------------------
LUNG_EPITHELIAL: list[CellType] = [
    CellType("Basal cell", "CL:0000646", "lung", "epithelial", "airway",
             aliases=["basal", "BC", "p63+", "KRT5+"]),
    CellType("Ciliated cell", "CL:0000064", "lung", "epithelial", "airway",
             aliases=["ciliated", "FOXJ1+", "multiciliated"]),
    CellType("Goblet cell", "CL:0000160", "lung", "epithelial", "airway",
             aliases=["goblet", "MUC5AC+", "secretory"]),
    CellType("Club cell", "CL:0000158", "lung", "epithelial", "airway",
             aliases=["Clara cell", "club", "SCGB1A1+", "CCSP+"]),
    CellType("Pulmonary neuroendocrine cell", "CL:0002328", "lung", "epithelial", "airway",
             aliases=["PNEC", "neuroendocrine", "CGRP+", "ASCL1+"]),
    CellType("Tuft cell", "CL:0002204", "lung", "epithelial", "airway",
             aliases=["tuft", "brush cell", "POU2F3+"]),
    CellType("Ionocyte", "CL:0005006", "lung", "epithelial", "airway",
             aliases=["ionocyte", "FOXI1+", "CFTR+"]),
    CellType("Alveolar type 1 cell", "CL:0002062", "lung", "epithelial", "alveolar",
             aliases=["AT1", "ATI", "AGER+", "PDPN+"]),
    CellType("Alveolar type 2 cell", "CL:0002063", "lung", "epithelial", "alveolar",
             aliases=["AT2", "ATII", "SFTPC+", "SFTPB+"]),
    CellType("Secretory cell", "CL:0000151", "lung", "epithelial", "airway",
             aliases=["secretory", "MUC5B+"]),
]

# ---------------------------------------------------------------------------
# LUNG – ENDOTHELIAL
# ---------------------------------------------------------------------------
LUNG_ENDOTHELIAL: list[CellType] = [
    CellType("Arterial endothelial cell", "CL:1001568", "lung", "endothelial", "vascular",
             aliases=["arterial EC", "arterial endothelial", "HEY1+", "DLL4+"]),
    CellType("Venous endothelial cell", "CL:0002543", "lung", "endothelial", "vascular",
             aliases=["venous EC", "venous endothelial", "NR2F2+"]),
    CellType("Capillary endothelial cell", "CL:0002144", "lung", "endothelial", "vascular",
             aliases=["capillary EC", "CAP1", "CAP2", "general capillary", "aerocyte",
                      "EDNRB+", "APLNR+"]),
    CellType("Lymphatic endothelial cell", "CL:0002138", "lung", "endothelial", "lymphatic",
             aliases=["lymphatic EC", "LEC", "PROX1+", "LYVE1+"]),
]

# ---------------------------------------------------------------------------
# LUNG – MESENCHYMAL / STROMAL
# ---------------------------------------------------------------------------
LUNG_MESENCHYMAL: list[CellType] = [
    CellType("Adventitial fibroblast", "CL:0002548", "lung", "mesenchymal", "fibroblast",
             aliases=["adventitial fibroblast", "Fib-Ad", "PI16+"]),
    CellType("Alveolar fibroblast", "CL:0002503", "lung", "mesenchymal", "fibroblast",
             aliases=["alveolar fibroblast", "Fib-Alv", "MFAP5+"]),
    CellType("Myofibroblast", "CL:0000186", "lung", "mesenchymal", "myofibroblast",
             aliases=["myofibroblast", "ACTA2+", "αSMA+"]),
    CellType("Lipofibroblast", "CL:0002503", "lung", "mesenchymal", "fibroblast",
             aliases=["lipofibroblast", "lipid-droplet fibroblast", "PLIN2+"]),
    CellType("Smooth muscle cell", "CL:0000192", "lung", "mesenchymal", "smooth_muscle",
             aliases=["SMC", "smooth muscle", "ACTA2+", "TAGLN+"]),
    CellType("Pericyte", "CL:0000669", "lung", "mesenchymal", "pericyte",
             aliases=["pericyte", "PDGFRB+", "RGS5+"]),
    CellType("Mesothelial cell", "CL:0000077", "lung", "mesenchymal", "mesothelial",
             aliases=["mesothelial", "pleural mesothelial", "MSLN+", "WT1+"]),
]

# ---------------------------------------------------------------------------
# LUNG – IMMUNE (non-T)
# ---------------------------------------------------------------------------
LUNG_IMMUNE_NONT: list[CellType] = [  # noqa: N816 – non-T immune cells
    CellType("Alveolar macrophage", "CL:0000583", "lung", "immune", "macrophage",
             aliases=["AM", "alveolar macrophage", "MARCO+", "SIGLEC1+"]),
    CellType("Interstitial macrophage", "CL:0000862", "lung", "immune", "macrophage",
             aliases=["IM", "interstitial macrophage", "CX3CR1+"]),
    CellType("Classical dendritic cell type 1", "CL:0002399", "lung", "immune", "DC",
             aliases=["cDC1", "CLEC9A+", "XCR1+"]),
    CellType("Classical dendritic cell type 2", "CL:0002400", "lung", "immune", "DC",
             aliases=["cDC2", "CD1C+", "CLEC10A+"]),
    CellType("Plasmacytoid dendritic cell", "CL:0000784", "lung", "immune", "DC",
             aliases=["pDC", "LILRA4+", "CLEC4C+"]),
    CellType("Classical monocyte", "CL:0000860", "lung", "immune", "monocyte",
             aliases=["classical monocyte", "CD14+", "LY6C+"]),
    CellType("Non-classical monocyte", "CL:0000875", "lung", "immune", "monocyte",
             aliases=["non-classical monocyte", "CD16+", "CX3CR1+"]),
    CellType("Neutrophil", "CL:0000775", "lung", "immune", "granulocyte",
             aliases=["neutrophil", "PMN", "S100A8+", "CXCR2+"]),
    CellType("Mast cell", "CL:0000097", "lung", "immune", "mast_cell",
             aliases=["mast cell", "KIT+", "TPSAB1+"]),
    CellType("Eosinophil", "CL:0000771", "lung", "immune", "granulocyte",
             aliases=["eosinophil", "CCR3+", "Siglec8+"]),
    CellType("Basophil", "CL:0000767", "lung", "immune", "granulocyte",
             aliases=["basophil", "IL4+", "FcεRI+"]),
    CellType("Natural killer cell", "CL:0000623", "lung", "immune", "NK_ILC",
             aliases=["NK cell", "NK", "NKG7+", "GNLY+"]),
    CellType("Innate lymphoid cell", "CL:0001065", "lung", "immune", "NK_ILC",
             aliases=["ILC", "ILC1", "ILC2", "ILC3", "KLRB1+"]),
    CellType("B cell", "CL:0000236", "lung", "immune", "B_cell",
             aliases=["B cell", "MS4A1+", "CD19+"]),
    CellType("Plasma cell", "CL:0000786", "lung", "immune", "B_cell",
             aliases=["plasma cell", "MZB1+", "IGHA1+"]),
]

# ---------------------------------------------------------------------------
# LUNG – T CELLS (detailed)
# ---------------------------------------------------------------------------
LUNG_T_CELLS: list[CellType] = [
    CellType("CD4-positive alpha-beta T cell", "CL:0000624", "lung", "immune", "T_cell_CD4",
             aliases=["CD4 T cell", "helper T cell", "CD4+"]),
    CellType("T-helper 1 cell", "CL:0000545", "lung", "immune", "T_cell_CD4",
             aliases=["Th1", "IFNG+", "TBX21+"]),
    CellType("T-helper 2 cell", "CL:0000546", "lung", "immune", "T_cell_CD4",
             aliases=["Th2", "IL4+", "GATA3+"]),
    CellType("T-helper 17 cell", "CL:0000899", "lung", "immune", "T_cell_CD4",
             aliases=["Th17", "IL17A+", "RORC+"]),
    CellType("T follicular helper cell", "CL:0002038", "lung", "immune", "T_cell_CD4",
             aliases=["Tfh", "CXCR5+", "BCL6+"]),
    CellType("Regulatory T cell", "CL:0000815", "lung", "immune", "T_cell_CD4",
             aliases=["Treg", "FOXP3+", "CD25+"]),
    CellType("CD8-positive alpha-beta T cell", "CL:0000625", "lung", "immune", "T_cell_CD8",
             aliases=["CD8 T cell", "cytotoxic T cell", "CTL", "CD8+"]),
    CellType("Tissue-resident memory T cell", "CL:0001093", "lung", "immune", "T_cell_CD8",
             aliases=["TRM", "tissue-resident memory", "CD103+", "CD69+"]),
    CellType("Gamma-delta T cell", "CL:0000798", "lung", "immune", "T_cell_gd",
             aliases=["gamma-delta T cell", "γδ T cell", "TRDC+", "TRGC+"]),
    CellType("Natural killer T cell", "CL:0000814", "lung", "immune", "T_cell_NKT",
             aliases=["NKT cell", "KLRB1+", "ZBTB16+"]),
]

# ---------------------------------------------------------------------------
# LUNG STEM / PROGENITOR
# ---------------------------------------------------------------------------
LUNG_STEM: list[CellType] = [
    CellType("Basal cell", "CL:0000646", "lung", "stem", "airway_progenitor",
             aliases=["basal progenitor", "airway stem", "KRT5+ KRT14+"]),
    CellType("Club cell variant", "CL:0000158", "lung", "stem", "airway_progenitor",
             aliases=["variant club cell", "v-club", "SCGB3A2+"]),
    CellType("Alveolar type 2 cell", "CL:0002063", "lung", "stem", "alveolar_progenitor",
             aliases=["AT2 progenitor", "SFTPC+ SCA1+"]),
    CellType("Bronchoalveolar stem cell", "CL:0002063", "lung", "stem", "BASC",
             aliases=["BASC", "bronchoalveolar stem", "SCA1+ CD34+"]),
    CellType("Submucosal gland progenitor", "CL:0002202", "lung", "stem", "gland_progenitor",
             aliases=["SMG progenitor", "submucosal gland", "KRT14+ NGFR+"]),
]

# ---------------------------------------------------------------------------
# BLOOD / HEMATOPOIETIC
# ---------------------------------------------------------------------------
BLOOD_CELLS: list[CellType] = [
    # Myeloid lineage
    CellType("Hematopoietic stem cell", "CL:0000037", "blood", "hematopoietic", "stem",
             aliases=["HSC", "CD34+ CD38-", "long-term HSC"]),
    CellType("Common myeloid progenitor", "CL:0000049", "blood", "hematopoietic", "progenitor",
             aliases=["CMP", "myeloid progenitor"]),
    CellType("Granulocyte-monocyte progenitor", "CL:0000557", "blood", "hematopoietic", "progenitor",
             aliases=["GMP"]),
    CellType("Megakaryocyte-erythroid progenitor", "CL:0000050", "blood", "hematopoietic", "progenitor",
             aliases=["MEP"]),
    CellType("Erythrocyte", "CL:0000232", "blood", "hematopoietic", "erythroid",
             aliases=["RBC", "red blood cell", "HBB+", "HBA1+"]),
    CellType("Reticulocyte", "CL:0000558", "blood", "hematopoietic", "erythroid",
             aliases=["reticulocyte", "immature RBC"]),
    CellType("Megakaryocyte", "CL:0000556", "blood", "hematopoietic", "megakaryocyte",
             aliases=["megakaryocyte", "ITGA2B+", "PF4+"]),
    CellType("Platelet", "CL:0000233", "blood", "hematopoietic", "platelet",
             aliases=["platelet", "thrombocyte", "PPBP+", "GP9+"]),
    CellType("Neutrophil", "CL:0000775", "blood", "hematopoietic", "granulocyte",
             aliases=["neutrophil", "PMN", "S100A8+", "CXCR2+"]),
    CellType("Eosinophil", "CL:0000771", "blood", "hematopoietic", "granulocyte",
             aliases=["eosinophil", "CCR3+"]),
    CellType("Basophil", "CL:0000767", "blood", "hematopoietic", "granulocyte",
             aliases=["basophil"]),
    CellType("Classical monocyte", "CL:0000860", "blood", "hematopoietic", "monocyte",
             aliases=["classical monocyte", "CD14++CD16-"]),
    CellType("Non-classical monocyte", "CL:0000875", "blood", "hematopoietic", "monocyte",
             aliases=["non-classical monocyte", "CD14+CD16+"]),
    CellType("Dendritic cell", "CL:0000451", "blood", "hematopoietic", "DC",
             aliases=["DC", "myeloid DC", "THBD+"]),
    CellType("Plasmacytoid dendritic cell", "CL:0000784", "blood", "hematopoietic", "DC",
             aliases=["pDC", "LILRA4+"]),
    CellType("Macrophage", "CL:0000235", "blood", "hematopoietic", "macrophage",
             aliases=["macrophage", "CD68+", "MRC1+"]),
    # Lymphoid lineage
    CellType("Common lymphoid progenitor", "CL:0000051", "blood", "hematopoietic", "progenitor",
             aliases=["CLP"]),
    CellType("B cell", "CL:0000236", "blood", "hematopoietic", "B_cell",
             aliases=["B cell", "MS4A1+", "PAX5+"]),
    CellType("Naive B cell", "CL:0000788", "blood", "hematopoietic", "B_cell",
             aliases=["naive B", "IgD+ IgM+"]),
    CellType("Memory B cell", "CL:0000787", "blood", "hematopoietic", "B_cell",
             aliases=["memory B", "CD27+"]),
    CellType("Plasma cell", "CL:0000786", "blood", "hematopoietic", "B_cell",
             aliases=["plasma cell", "PRDM1+", "MZB1+"]),
    CellType("Natural killer cell", "CL:0000623", "blood", "hematopoietic", "NK",
             aliases=["NK cell", "NK", "CD56+", "NKG7+"]),
    CellType("CD4-positive alpha-beta T cell", "CL:0000624", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["CD4 T cell", "helper T", "CD4+"]),
    CellType("Naive CD4 T cell", "CL:0000895", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["naive CD4", "CCR7+ CD45RA+"]),
    CellType("Central memory CD4 T cell", "CL:0000904", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["TCM CD4", "CCR7+ CD45RO+"]),
    CellType("Effector memory CD4 T cell", "CL:0000905", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["TEM CD4", "CCR7- CD45RO+"]),
    CellType("Regulatory T cell", "CL:0000815", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["Treg", "FOXP3+", "CD25+"]),
    CellType("CD8-positive alpha-beta T cell", "CL:0000625", "blood", "hematopoietic", "T_cell_CD8",
             aliases=["CD8 T cell", "CTL", "CD8+"]),
    CellType("Naive CD8 T cell", "CL:0000900", "blood", "hematopoietic", "T_cell_CD8",
             aliases=["naive CD8", "CCR7+ CD45RA+"]),
    CellType("Effector memory CD8 T cell", "CL:0000913", "blood", "hematopoietic", "T_cell_CD8",
             aliases=["TEM CD8", "GZMB+", "KLRG1+"]),
    CellType("Tissue-resident memory T cell", "CL:0001093", "blood", "hematopoietic", "T_cell_CD8",
             aliases=["TRM", "CD103+", "CD69+"]),
    CellType("Gamma-delta T cell", "CL:0000798", "blood", "hematopoietic", "T_cell_gd",
             aliases=["gamma-delta T", "γδ T", "TRDC+"]),
    CellType("T-helper 1 cell", "CL:0000545", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["Th1", "IFNG+", "TBX21+"]),
    CellType("T-helper 2 cell", "CL:0000546", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["Th2", "IL4+", "GATA3+"]),
    CellType("T-helper 17 cell", "CL:0000899", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["Th17", "IL17A+", "RORC+"]),
    CellType("T follicular helper cell", "CL:0002038", "blood", "hematopoietic", "T_cell_CD4",
             aliases=["Tfh", "CXCR5+", "BCL6+"]),
]

# ---------------------------------------------------------------------------
# Aggregated views
# ---------------------------------------------------------------------------
ALL_LUNG_CELL_TYPES: list[CellType] = (
    LUNG_EPITHELIAL
    + LUNG_ENDOTHELIAL
    + LUNG_MESENCHYMAL
    + LUNG_IMMUNE_NONT
    + LUNG_T_CELLS
    + LUNG_STEM
)

ALL_BLOOD_CELL_TYPES: list[CellType] = BLOOD_CELLS

ALL_CELL_TYPES: list[CellType] = ALL_LUNG_CELL_TYPES + ALL_BLOOD_CELL_TYPES

# Unique CL terms for CellxGene Census queries
LUNG_CL_TERMS: list[str] = list({ct.cl_term for ct in ALL_LUNG_CELL_TYPES})
BLOOD_CL_TERMS: list[str] = list({ct.cl_term for ct in ALL_BLOOD_CELL_TYPES})
ALL_CL_TERMS: list[str] = list({ct.cl_term for ct in ALL_CELL_TYPES})

# Tissue ontology terms (UBERON)
TISSUE_TERMS = {
    "lung": ["UBERON:0002048", "UBERON:0001004", "UBERON:0002185"],  # lung, respiratory system, bronchus
    "blood": ["UBERON:0000178", "UBERON:0002193"],                   # blood, haematopoietic system
    "bone_marrow": ["UBERON:0002371"],
    "trachea": ["UBERON:0003126"],
    "pleura": ["UBERON:0000977"],
}

# ---------------------------------------------------------------------------
# Known high-value dataset IDs (CellxGene collection/dataset IDs)
# ---------------------------------------------------------------------------
KNOWN_DATASETS = {
    # Human Lung Cell Atlas (HLCA) – Sikkema et al. 2023 Nature Medicine
    "hlca_core": {
        "source": "cellxgene",
        "collection_id": "b52eb423-5d0d-4645-b217-e1c6d38b2e72",
        "description": "HLCA core – 584k cells, 107 datasets, full lung atlas",
        "tissues": ["lung"],
        "has_raw": True,
    },
    # LungMAP Human Lung Cell Atlas v2
    "lungmap_v2": {
        "source": "lungmap",
        "url": "https://lungmap.net/cell-cards/",
        "api_base": "https://data.lungmap.net/api",
        "description": "LungMAP HLCA v2 postnatal lung atlas",
        "tissues": ["lung"],
        "has_raw": True,
    },
    # Tabula Sapiens – lung + blood + many tissues
    "tabula_sapiens": {
        "source": "cellxgene",
        "collection_id": "e5f58829-1a66-40b5-a624-9046778e74f5",
        "description": "Tabula Sapiens multi-tissue atlas (includes lung and blood)",
        "tissues": ["lung", "blood"],
        "has_raw": True,
    },
    # Human Cell Atlas immune cell census – blood
    "hca_immune_census": {
        "source": "cellxgene",
        "collection_id": "62ef75e4-cbea-454e-a0ce-998ec40223d3",
        "description": "HCA immune cell census – PBMC and blood",
        "tissues": ["blood"],
        "has_raw": True,
    },
    # Blueprint/ENCODE blood cell atlas
    "blueprint_encode": {
        "source": "geo",
        "geo_ids": ["GSE213517", "GSE196830", "GSE185538"],
        "description": "Blueprint/ENCODE blood scRNA-seq compendium",
        "tissues": ["blood"],
        "has_raw": True,
    },
    # Travaglini et al. 2020 Nature – lung single-cell atlas
    "travaglini_2020": {
        "source": "cellxgene",
        "collection_id": "5d445965-6f1a-4b68-ba3a-b8f765155d3a",
        "description": "Human lung cell atlas – Travaglini 2020",
        "tissues": ["lung"],
        "has_raw": True,
    },
    # Mayr et al. 2021 / He et al. lung-T cell atlas
    "lung_t_cells": {
        "source": "geo",
        "geo_ids": ["GSE154826", "GSE150728", "GSE179994"],
        "description": "Lung T cell and immune cell atlases",
        "tissues": ["lung"],
        "has_raw": True,
    },
    # Ziegler et al. – ionocytes and rare airway epithelial
    "rare_airway": {
        "source": "geo",
        "geo_ids": ["GSE118184"],
        "description": "Rare airway epithelial cell types – Ziegler 2018",
        "tissues": ["lung"],
        "has_raw": True,
    },
}
