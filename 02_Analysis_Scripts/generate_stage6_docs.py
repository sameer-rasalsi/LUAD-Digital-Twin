import os
import pandas as pd

PROC_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
SPLIT_DIR = os.path.join(PROC_DIR, "data_splits")
DOCS_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs"
os.makedirs(DOCS_DIR, exist_ok=True)

# 1. Build Master Feature Dictionary across all Stage 5 & Stage 5B ML Files
catalog_specs = [
    ("ML_Set1_DepMap_RNA_Zscore.tsv", "Predictor Matrix (DepMap Train/Eval)", "ModelID (ACH-xxxxxx)", "Z-score standardized log2(TPM+1) RNA expression across 758 common TCGA-DepMap genes"),
    ("ML_Set1_TCGA_RNA_Zscore.tsv", "Predictor Matrix (TCGA Inference)", "Case_ID (TCGA-xx-xxxx)", "Z-score standardized VST RNA expression across exact same 758 common genes"),
    ("ML_Set2_DepMap_MultiOmics_RNA_MUT.tsv", "Predictor Matrix (DepMap Train/Eval)", "ModelID (ACH-xxxxxx)", "758 Z-scored RNA__ features + 987 binary MUT__ somatic mutation features"),
    ("ML_Set2_TCGA_MultiOmics_RNA_MUT.tsv", "Predictor Matrix (TCGA Inference)", "Case_ID (TCGA-xx-xxxx)", "Exact same 1,745 RNA__ + MUT__ features aligned for patient-level prediction"),
    ("ML_Set2B_DepMap_Full3Omics_RNA_MUT_CNV.tsv", "Predictor Matrix (DepMap Benchmark)", "ModelID (ACH-xxxxxx)", "758 RNA__ + 987 MUT__ + 742 WGS gene-level CNV__ features (cell-line benchmark)"),
    ("ML_Set3_DepMap_LUAD_Drivers.tsv", "Predictor Matrix (DepMap Drivers)", "ModelID (ACH-xxxxxx)", "33 curated LUAD driver & pathway features (RNA__ and MUT__)"),
    ("ML_Set3_TCGA_LUAD_Drivers.tsv", "Predictor Matrix (TCGA Drivers)", "Case_ID (TCGA-xx-xxxx)", "Exact same 33 curated LUAD driver & pathway features for TCGA patients"),
    ("ML_Targets_DepMap_AUC.tsv", "Target Matrix (Drug Sensitivity AUC)", "ModelID (ACH-xxxxxx)", "Area Under Dose-Response Curve [0, 1] across CTRP, GDSC1, GDSC2, and PRISM (lower = more sensitive)"),
    ("ML_Targets_DepMap_Log2IC50.tsv", "Target Matrix (Drug Sensitivity Log2_IC50)", "ModelID (ACH-xxxxxx)", "Log2(IC50 in uM) across GDSC1 and GDSC2 screens (lower = more potent/sensitive)"),
    ("DepMap_LUAD_Master_Data_Splits.tsv", "Deterministic Train/Val/Test & 5-Fold CV Registry", "ModelID (ACH-xxxxxx)", "Stratified 70/15/15 holdout split assignments and 5-fold CV fold IDs (seed=42)"),
    ("LUAD_pharmacogenomics_long_master.tsv", "Tidy Master Drug-Response Table", "Row-wise (ModelID x Drug x Source)", "Unified long table with ModelID, CellLineName, Drug_Standard_ID, Source, AUC, and Log2_IC50"),
    ("ML_LUAD_Priority_Drugs_Summary.tsv", "Priority Oncology Drug Summary", "Row-wise (Drug x Source)", "Sample counts and summary statistics for 40 key LUAD & targeted therapies"),
]

dict_rows = []
for fname, role, index_desc, desc in catalog_specs:
    fpath = os.path.join(PROC_DIR, fname)
    if not os.path.exists(fpath):
        continue

    df = pd.read_csv(fpath, sep="\t", nrows=5)
    full_rows = sum(1 for _ in open(fpath, encoding="utf-8")) - 1
    cols = list(df.columns)
    prefixes = sorted({c.split("__")[0] + "__" for c in cols[1:] if "__" in c})
    dict_rows.append({
        "Filename": fname,
        "Role": role,
        "Rows": full_rows,
        "Columns": len(cols),
        "Index_Key": index_desc,
        "Column_Prefixes": ", ".join(prefixes) if prefixes else "Metadata / Split Registry",
        "Sample_Columns": ", ".join(cols[:5]),
        "Description": desc,
    })

# Also catalog partitioned split files inside 03_processed_matrices/data_splits/
if os.path.isdir(SPLIT_DIR):
    for sfile in sorted(os.listdir(SPLIT_DIR)):
        if not sfile.endswith(".tsv"):
            continue
        spath = os.path.join(SPLIT_DIR, sfile)
        df = pd.read_csv(spath, sep="\t", nrows=5)
        full_rows = sum(1 for _ in open(spath, encoding="utf-8")) - 1
        cols = list(df.columns)
        prefixes = sorted({c.split("__")[0] + "__" for c in cols[1:] if "__" in c})
        role_type = "Target Partition" if "_Targets_" in sfile else "Predictor Partition"
        dict_rows.append({
            "Filename": f"data_splits/{sfile}",
            "Role": f"Pre-Split {role_type} (70/15/15)",
            "Rows": full_rows,
            "Columns": len(cols),
            "Index_Key": "ModelID (ACH-xxxxxx)",
            "Column_Prefixes": ", ".join(prefixes) if prefixes else "Metadata",
            "Sample_Columns": ", ".join(cols[:4]),
            "Description": f"Ready-to-load stratified partition file ({sfile.replace('.tsv', '')})",
        })

dict_df = pd.DataFrame(dict_rows)
dict_out = os.path.join(DOCS_DIR, "Phase3_Feature_Dictionary.tsv")
dict_df.to_csv(dict_out, sep="\t", index=False)

# 2. Generate Updated Phase 3 Markdown README for GitHub & Team Handoff
readme_text = """# Phase III: Pharmacogenomic Data Curation & Cross-Domain Alignment (LUAD Digital Twin)

## Overview
Phase III links **TCGA-LUAD patient multi-omics profiles (n = 506)** with **DepMap/CCLE LUAD cancer cell line multi-omics (n = 98)** and **large-scale pharmacogenomic drug screens (CTRP, GDSC1, GDSC2, and PRISM)** so machine learning models trained on cell-line drug response can predict drug sensitivity in LUAD patients.

## Pipeline Execution Summary
1. **Stage 1 — TCGA-LUAD Baseline Verification:** Verified `HARMONIZED_multiomics_complete.tsv` (`506 patients x 2,022 features`, zero duplicate `Case_ID`s, zero `NaN`s in `RNA_VST__`, `MUT__`, and `CNV__`).
2. **Stage 2 — DepMap/CCLE LUAD Extraction:** Filtered `2,554` DepMap models to **98 LUAD cell lines** (`ModelID`: `ACH-xxxxxx`), extracting `87` RNA-seq profiles (`19,219` genes), `66` WGS gene-level CNV profiles (`19,340` genes), and `90` somatic mutation profiles (`14,323` features), with **66 cell lines** complete across all 3 modalities.
3. **Stage 3 — Pharmacogenomic Standardization:** Harmonized **118,995 valid `(Cell Line x Drug)` AUC pairs** across **73 LUAD cell lines** (`2,625` screen-drug columns spanning `CTRP`, `GDSC1`, `GDSC2`, and `PRISM`) and merged **8,753 GDSC1/2 `Log2_IC50` pairs** (`444` columns across `61` cell lines).
4. **Stage 4 — HGNC Gene Harmonization & Cross-Domain Z-Score Alignment:** Mapped `1,000 / 1,000` TCGA Ensembl IDs to official HGNC symbols, identifying **758 common RNA genes** and **987 common somatic mutation genes**, and standardized expression scales (`mean = 0.0000`, `std = 1.0000`).
5. **Stage 5 & 5B — Modular AI/ML Feature Matrices & Deterministic Splits:** Exported column-aligned predictor matrices (`Set 1: RNA-only`, `Set 2: Multi-Omics RNA+MUT`, `Set 2B: Full 3-Omics`, `Set 3: LUAD Drivers`), aligned `AUC` and `Log2_IC50` target matrices, and deterministic **70% Train / 15% Validation / 15% Test** splits plus **5-Fold CV** assignments (`DepMap_LUAD_Master_Data_Splits.tsv` and `data_splits/`).
6. **Stage 6 — Documentation & Feature Dictionary:** Generated `Phase3_Feature_Dictionary.tsv` and `Phase3_Pharmacogenomics_README.md` in `05_qc_and_docs/` alongside all Stage 1–5B QC reports.

## Column Naming Conventions for ML Modeling
- **`ModelID`**: DepMap cell line primary key (`ACH-xxxxxx`)
- **`Case_ID`**: TCGA-LUAD patient primary key (`TCGA-xx-xxxx`)
- **`RNA__<GENE>`**: Gene-wise Z-score standardized expression (identical scale across DepMap & TCGA)
- **`MUT__<GENE>`**: Binary non-silent somatic mutation indicator (`1` = mutated, `0` = wild-type)
- **`CNV__<GENE>`**: WGS gene-level copy number ratio (DepMap benchmark)
- **`CTRP__<DRUG>`, `GDSC1__<DRUG>`, `GDSC2__<DRUG>`, `PRISM__<DRUG>`**: Target drug-response columns in `ML_Targets_DepMap_AUC.tsv` and `ML_Targets_DepMap_Log2IC50.tsv`
"""

readme_out = os.path.join(DOCS_DIR, "Phase3_Pharmacogenomics_README.md")
with open(readme_out, "w", encoding="utf-8") as f:
    f.write(readme_text)

print("=== STAGE 6 DOCUMENTATION REFRESH COMPLETE ===")
print(f"1. Feature Dictionary saved to: {dict_out} ({len(dict_df)} total cataloged files)")
print(f"2. Pipeline README saved to:    {readme_out}")
print("\nMaster Files Summary:")
print(dict_df[~dict_df["Filename"].str.startswith("data_splits/")][["Filename", "Rows", "Columns", "Column_Prefixes"]].to_string(index=False))