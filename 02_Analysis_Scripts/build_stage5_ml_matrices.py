import os
import pandas as pd
import numpy as np

PROC_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
QC_OUT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage5_ML_Integration_QC.txt"

# 1. Load Stage 4 Harmonized Molecular Matrices
dep_rna_z = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_RNA_common_zscore.tsv"), sep="\t", index_col=0)
tcga_rna_z = pd.read_csv(os.path.join(PROC_DIR, "TCGA_LUAD_RNA_common_zscore.tsv"), sep="\t", index_col=0)

dep_mut = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_MUT_common.tsv"), sep="\t", index_col=0)
tcga_mut = pd.read_csv(os.path.join(PROC_DIR, "TCGA_LUAD_MUT_common.tsv"), sep="\t", index_col=0)

dep_cnv = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_CNV_common_RNAgenes.tsv"), sep="\t", index_col=0)

# 2. Load Stage 3 Drug-Response Matrices (AUC & Log2_IC50)
wide_auc = pd.read_csv(os.path.join(PROC_DIR, "LUAD_drug_AUC_wide_matrix.tsv"), sep="\t", index_col=0)
wide_ic50 = pd.read_csv(os.path.join(PROC_DIR, "LUAD_drug_Log2IC50_wide_matrix.tsv"), sep="\t", index_col=0)
long_master = pd.read_csv(os.path.join(PROC_DIR, "LUAD_pharmacogenomics_long_master.tsv"), sep="\t")

drug_models = set(wide_auc.index) | set(wide_ic50.index)

# ---------------------------------------------------------
# Feature Set 1: RNA-Only Cross-Domain (DepMap + TCGA)
# ---------------------------------------------------------
set1_models = sorted(set(dep_rna_z.index) & drug_models)
set1_dep_X = dep_rna_z.loc[set1_models].copy()
set1_tcga_X = tcga_rna_z[set1_dep_X.columns].copy()

set1_dep_X.to_csv(os.path.join(PROC_DIR, "ML_Set1_DepMap_RNA_Zscore.tsv"), sep="\t")
set1_tcga_X.to_csv(os.path.join(PROC_DIR, "ML_Set1_TCGA_RNA_Zscore.tsv"), sep="\t")

# ---------------------------------------------------------
# Feature Set 2: Multi-Omics Cross-Domain (RNA + MUT)
# ---------------------------------------------------------
set2_models = sorted(set(dep_rna_z.index) & set(dep_mut.index) & drug_models)
set2_dep_X = pd.concat([dep_rna_z.loc[set2_models], dep_mut.loc[set2_models]], axis=1)
set2_tcga_X = pd.concat([tcga_rna_z, tcga_mut], axis=1)[set2_dep_X.columns]

set2_dep_X.to_csv(os.path.join(PROC_DIR, "ML_Set2_DepMap_MultiOmics_RNA_MUT.tsv"), sep="\t")
set2_tcga_X.to_csv(os.path.join(PROC_DIR, "ML_Set2_TCGA_MultiOmics_RNA_MUT.tsv"), sep="\t")

# Feature Set 2B: Full 3-Omics DepMap Benchmark (RNA + MUT + CNV)
set2b_models = sorted(set(dep_rna_z.index) & set(dep_mut.index) & set(dep_cnv.index) & drug_models)
set2b_dep_X = pd.concat(
    [dep_rna_z.loc[set2b_models], dep_mut.loc[set2b_models], dep_cnv.loc[set2b_models]],
    axis=1,
)
set2b_dep_X.to_csv(os.path.join(PROC_DIR, "ML_Set2B_DepMap_Full3Omics_RNA_MUT_CNV.tsv"), sep="\t")

# ---------------------------------------------------------
# Feature Set 3: Biologically Selected LUAD Driver & Pathway Panel
# ---------------------------------------------------------
LUAD_DRIVER_GENES = [
    "EGFR", "KRAS", "NRAS", "HRAS", "BRAF", "ALK", "ROS1", "RET", "MET", "ERBB2",
    "ERBB3", "FGFR1", "FGFR2", "FGFR3", "NTRK1", "NTRK2", "NTRK3", "PIK3CA", "PTEN",
    "AKT1", "MTOR", "STK11", "KEAP1", "NFE2L2", "TP53", "RB1", "CDKN2A", "CDKN2B",
    "CCND1", "CDK4", "CDK6", "MDM2", "MYC", "NF1", "RASA1", "RIT1", "U2AF1", "RBM10",
    "SMARCA4", "ARID1A", "ARID1B", "SETD2", "KMT2C", "KMT2D", "ATM", "ATR", "BRCA1",
    "BRCA2", "PALB2", "CHEK2", "PARP1", "BCL2", "MCL1", "BIRC5", "VEGFA", "KDR",
    "PDCD1", "CD274", "CTLA4", "STAT3", "JAK1", "JAK2", "CTNNB1", "APC", "SOX2", "NKX2-1"
]

driver_cols = [
    c for c in set2_dep_X.columns
    if c.split("__", 1)[1] in set(LUAD_DRIVER_GENES)
]
set3_dep_X = set2_dep_X[driver_cols].copy()
set3_tcga_X = set2_tcga_X[driver_cols].copy()

set3_dep_X.to_csv(os.path.join(PROC_DIR, "ML_Set3_DepMap_LUAD_Drivers.tsv"), sep="\t")
set3_tcga_X.to_csv(os.path.join(PROC_DIR, "ML_Set3_TCGA_LUAD_Drivers.tsv"), sep="\t")

# ---------------------------------------------------------
# Aligned Drug-Response Target Matrices (Indexed on Set 1 Models)
# ---------------------------------------------------------
targets_auc = wide_auc.reindex(set1_models)
targets_ic50 = wide_ic50.reindex(set1_models)

targets_auc.to_csv(os.path.join(PROC_DIR, "ML_Targets_DepMap_AUC.tsv"), sep="\t")
targets_ic50.to_csv(os.path.join(PROC_DIR, "ML_Targets_DepMap_Log2IC50.tsv"), sep="\t")

# ---------------------------------------------------------
# Priority LUAD & Targeted Oncology Drugs Summary
# ---------------------------------------------------------
PRIORITY_DRUGS = {
    "OSIMERTINIB", "GEFITINIB", "ERLOTINIB", "AFATINIB", "LAPATINIB",
    "CRIZOTINIB", "ALECTINIB", "CERITINIB", "LORLATINIB",
    "TRAMETINIB", "SELUMETINIB", "DABRAFENIB", "VEMURAFENIB", "BINIMETINIB",
    "CISPLATIN", "CARBOPLATIN", "PACLITAXEL", "DOCETAXEL", "PEMETREXED",
    "GEMCITABINE", "VINORELBINE", "ETOPOSIDE", "TOPOTECAN", "IRINOTECAN",
    "OLAPARIB", "TALAZOPARIB", "RUCAPARIB", "NIRAPARIB",
    "ALPELISIB", "PICTILISIB", "EVEROLIMUS", "TEMSIROLIMUS", "SIROLIMUS",
    "PALBOCICLIB", "RIBOCICLIB", "ABEMACICLIB", "VENETOCLAX", "NAVITOCLAX",
    "SORAFENIB", "SUNITINIB", "PAZOPANIB", "AXITINIB", "CABOZANTINIB",
    "VORINOSTAT", "PANOBINOSTAT", "ENTINOSTAT", "JQ1", "BORTEZOMIB"
}

prio_sub = long_master[
    long_master["ModelID"].isin(set1_models)
    & long_master["Drug_Standard_ID"].isin(PRIORITY_DRUGS)
].copy()

prio_summary = (
    prio_sub.groupby(["Source", "Drug_Standard_ID", "Drug_Name", "External_Drug_ID"], as_index=False)
    .agg(
        n_cell_lines=("ModelID", "nunique"),
        n_AUC=("AUC", lambda s: int(s.notna().sum())),
        AUC_mean=("AUC", "mean"),
        AUC_std=("AUC", "std"),
        n_Log2IC50=("Log2_IC50", lambda s: int(s.notna().sum())),
        Log2IC50_mean=("Log2_IC50", "mean"),
        Log2IC50_std=("Log2_IC50", "std"),
    )
    .sort_values(["Drug_Standard_ID", "Source"])
)
prio_summary.to_csv(os.path.join(PROC_DIR, "ML_LUAD_Priority_Drugs_Summary.tsv"), sep="\t", index=False)

# ---------------------------------------------------------
# Write Stage 5 QC Report
# ---------------------------------------------------------
qc_lines = [
    "=== STAGE 5: MOLECULAR-DRUG INTEGRATION & MODULAR ML FEATURE MATRICES QC ===",
    f"Set 1 (RNA-Only Cross-Domain):",
    f"  - DepMap ML Matrix: {set1_dep_X.shape[0]} cell lines x {set1_dep_X.shape[1]} features (NaN={int(set1_dep_X.isna().sum().sum())})",
    f"  - TCGA   ML Matrix: {set1_tcga_X.shape[0]} patients   x {set1_tcga_X.shape[1]} features (NaN={int(set1_tcga_X.isna().sum().sum())})",
    f"  - Exact Column Match: {list(set1_dep_X.columns) == list(set1_tcga_X.columns)}",
    "",
    f"Set 2 (Multi-Omics RNA + MUT Cross-Domain):",
    f"  - DepMap ML Matrix: {set2_dep_X.shape[0]} cell lines x {set2_dep_X.shape[1]} features (NaN={int(set2_dep_X.isna().sum().sum())})",
    f"  - TCGA   ML Matrix: {set2_tcga_X.shape[0]} patients   x {set2_tcga_X.shape[1]} features (NaN={int(set2_tcga_X.isna().sum().sum())})",
    f"  - Exact Column Match: {list(set2_dep_X.columns) == list(set2_tcga_X.columns)}",
    "",
    f"Set 2B (Full 3-Omics DepMap Benchmark RNA + MUT + CNV):",
    f"  - DepMap ML Matrix: {set2b_dep_X.shape[0]} cell lines x {set2b_dep_X.shape[1]} features (NaN={int(set2b_dep_X.isna().sum().sum())})",
    "",
    f"Set 3 (Biologically Selected LUAD Drivers & Pathways):",
    f"  - DepMap ML Matrix: {set3_dep_X.shape[0]} cell lines x {set3_dep_X.shape[1]} features",
    f"  - TCGA   ML Matrix: {set3_tcga_X.shape[0]} patients   x {set3_tcga_X.shape[1]} features",
    f"  - Exact Column Match: {list(set3_dep_X.columns) == list(set3_tcga_X.columns)}",
    "",
    f"Aligned Drug-Response Targets (indexed on Set 1 {len(set1_models)} LUAD cell lines):",
    f"  - AUC Target Matrix:      {targets_auc.shape[0]} cell lines x {targets_auc.shape[1]} screen-drug targets",
    f"  - Log2_IC50 Target Matrix: {targets_ic50.shape[0]} cell lines x {targets_ic50.shape[1]} GDSC1/2 targets",
    f"  - Priority LUAD Drug Entries Cataloged: {len(prio_summary)} screen-drug pairs across {prio_summary['Drug_Standard_ID'].nunique()} unique priority drugs",
]

report = "\n".join(qc_lines)
print(report)
with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write(report + "\n")
print(f"\nSaved Stage 5 QC report to: {QC_OUT}")