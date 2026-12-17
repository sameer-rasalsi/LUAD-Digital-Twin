import os
import pandas as pd

PROC_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
DOCS_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs"
JUHI_TOP100_PATH = os.path.join(
    DOCS_DIR,
    "team_gene_inputs",
    "juhi_biomarker_prioritization",
    "LUAD_Balanced_Top100_Biomarker_Candidates.tsv",
)
QC_OUT = os.path.join(DOCS_DIR, "Stage5_Set3_Team_Genes_QC.txt")

BASE_LUAD_DRIVER_GENES = [
    "EGFR", "KRAS", "NRAS", "HRAS", "BRAF", "ALK", "ROS1", "RET", "MET", "ERBB2",
    "ERBB3", "FGFR1", "FGFR2", "FGFR3", "NTRK1", "NTRK2", "NTRK3", "PIK3CA", "PTEN",
    "AKT1", "MTOR", "STK11", "KEAP1", "NFE2L2", "TP53", "RB1", "CDKN2A", "CDKN2B",
    "CCND1", "CDK4", "CDK6", "MDM2", "MYC", "NF1", "RASA1", "RIT1", "U2AF1", "RBM10",
    "SMARCA4", "ARID1A", "ARID1B", "SETD2", "KMT2C", "KMT2D", "ATM", "ATR", "BRCA1",
    "BRCA2", "PALB2", "CHEK2", "PARP1", "BCL2", "MCL1", "BIRC5", "VEGFA", "KDR",
    "PDCD1", "CD274", "CTLA4", "STAT3", "JAK1", "JAK2", "CTNNB1", "APC", "SOX2", "NKX2-1",
]

juhi_df = pd.read_csv(JUHI_TOP100_PATH, sep="\t")
juhi_genes = sorted(juhi_df["Gene_Symbol"].dropna().astype(str).str.strip().unique())

# Srishti's 19 consensus PPI hub genes:
SRISHTI_HUB_GENES = [
    "ASPM", "BIRC5", "BUB1B", "CCNB1", "CDC20", "CDCA8", "CENPF",
    "CEP55", "DLGAP5", "HJURP", "KIF11", "KIF20A", "KIF2C", "KIF4A",
    "MELK", "NUF2", "TOP2A", "TPX2", "TTK",
]

set2_dep_X = pd.read_csv(os.path.join(PROC_DIR, "ML_Set2_DepMap_MultiOmics_RNA_MUT.tsv"), sep="\t", index_col=0)
set2_tcga_X = pd.read_csv(os.path.join(PROC_DIR, "ML_Set2_TCGA_MultiOmics_RNA_MUT.tsv"), sep="\t", index_col=0)

combined_genes = set(BASE_LUAD_DRIVER_GENES) | set(juhi_genes) | set(SRISHTI_HUB_GENES)
selected_cols = [c for c in set2_dep_X.columns if c.split("__", 1)[1] in combined_genes]
present_genes = sorted({c.split("__", 1)[1] for c in selected_cols})

set3_dep_X = set2_dep_X[selected_cols].copy()
set3_tcga_X = set2_tcga_X[selected_cols].copy()

assert list(set3_dep_X.columns) == list(set3_tcga_X.columns)
assert set3_dep_X.isna().sum().sum() == 0 and set3_tcga_X.isna().sum().sum() == 0

set3_dep_X.to_csv(os.path.join(PROC_DIR, "ML_Set3_DepMap_LUAD_Drivers.tsv"), sep="\t")
set3_tcga_X.to_csv(os.path.join(PROC_DIR, "ML_Set3_TCGA_LUAD_Drivers.tsv"), sep="\t")

qc_text = "\n".join([
    "=== STAGE 5 SET 3: TEAM BIOMARKER & HUB GENE INTEGRATION QC ===",
    f"Juhi Top 100 Genes Loaded:       {len(juhi_genes)}",
    f"Srishti Hub Genes Added:          {len(SRISHTI_HUB_GENES)}",
    f"Updated Set 3 Matrix (DepMap):    {set3_dep_X.shape[0]} cell lines x {set3_dep_X.shape[1]} features",
    f"Updated Set 3 Matrix (TCGA):      {set3_tcga_X.shape[0]} patients   x {set3_tcga_X.shape[1]} features",
    f"Matched Genes Included ({len(present_genes)}):   {', '.join(present_genes)}",
])

print(qc_text)
with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write(qc_text + "\n")