import os
import pandas as pd
import numpy as np

TCGA_PATH = r"D:\DigitalTwin_LUAD_Project\LUAD-Digital-Twin_Upload\01_Data_Processed\HARMONIZED_multiomics_complete.tsv"
PROC_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
SPLIT_DIR = os.path.join(PROC_DIR, "data_splits")
DOCS_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs"
os.makedirs(DOCS_DIR, exist_ok=True)

# 1. Verify exact TCGA-LUAD column breakdown (2,022 total columns = Case_ID + 2,021 features)
tcga_cols = list(pd.read_csv(TCGA_PATH, sep="\t", nrows=1).columns)
total_cols = len(tcga_cols)
total_features = total_cols - 1  # excluding Case_ID
clin_n = sum(c.startswith("CLIN__") for c in tcga_cols)
cnv_n = sum(c.startswith("CNV__") for c in tcga_cols)
mut_n = sum(c.startswith("MUT__") for c in tcga_cols)
rna_n = sum(c.startswith("RNA_VST__") for c in tcga_cols)

assert total_cols == 2022 and total_features == 2021, f"Unexpected TCGA column count: {total_cols}"

# 2. Load AUC and Log2_IC50 Target Matrices + Drug Metadata
targets_auc = pd.read_csv(os.path.join(PROC_DIR, "ML_Targets_DepMap_AUC.tsv"), sep="\t", index_col=0)
targets_ic50 = pd.read_csv(os.path.join(PROC_DIR, "ML_Targets_DepMap_Log2IC50.tsv"), sep="\t", index_col=0)
drug_meta = pd.read_csv(os.path.join(PROC_DIR, "drug_metadata_master.tsv"), sep="\t")
drug_meta["Target_Column"] = drug_meta["Source"] + "__" + drug_meta["Drug_Standard_ID"]
meta_lookup = (
    drug_meta.groupby("Target_Column", as_index=False)
    .agg(
        Drug_Name=("Drug_Name", "first"),
        External_Drug_ID=("External_Drug_ID", lambda s: "; ".join(sorted({str(x) for x in s if pd.notna(x) and str(x).strip()}))),
    )
    .set_index("Target_Column")
    .to_dict(orient="index")
)

coverage_rows = []
n_set1_models = len(targets_auc)

for metric_name, mat_df in [("AUC", targets_auc), ("Log2_IC50", targets_ic50)]:
    for col in mat_df.columns:
        source, drug_std = col.split("__", 1)
        vals = mat_df[col].dropna()
        n_valid = int(len(vals))
        info = meta_lookup.get(col, {})
        coverage_rows.append({
            "Metric": metric_name,
            "Target_Column": col,
            "Source": source,
            "Drug_Standard_ID": drug_std,
            "Drug_Name": info.get("Drug_Name", drug_std),
            "External_Drug_ID": info.get("External_Drug_ID", ""),
            "n_Profiled_Cell_Lines": n_valid,
            "Total_Set1_Cell_Lines": n_set1_models,
            "Coverage_Pct": round(100.0 * n_valid / n_set1_models, 2),
            "Min": round(float(vals.min()), 4) if n_valid > 0 else np.nan,
            "Median": round(float(vals.median()), 4) if n_valid > 0 else np.nan,
            "Mean": round(float(vals.mean()), 4) if n_valid > 0 else np.nan,
            "Std": round(float(vals.std()), 4) if n_valid > 1 else np.nan,
            "Max": round(float(vals.max()), 4) if n_valid > 0 else np.nan,
        })

cov_df = pd.DataFrame(coverage_rows).sort_values(
    ["Metric", "n_Profiled_Cell_Lines", "Source", "Drug_Standard_ID"],
    ascending=[True, False, True, True],
)
cov_out = os.path.join(DOCS_DIR, "Phase3_Drug_Wise_Sample_Coverage.tsv")
cov_df.to_csv(cov_out, sep="\t", index=False)

# 3. Rewrite Phase3_Pharmacogenomics_README.md with explicit 2,021 vs 2,022 & separated AUC/Log2_IC50 docs
readme_text = f"""# Phase III: Pharmacogenomic Data Curation & Cross-Domain Alignment (LUAD Digital Twin)

## Overview
Phase III links **TCGA-LUAD patient multi-omics profiles (`n = 506` patients)** with **DepMap/CCLE LUAD cancer cell line multi-omics (`n = 98` cell lines)** and **large-scale pharmacogenomic drug screens (`CTRP`, `GDSC1`, `GDSC2`, and `PRISM`)** so machine learning models trained on cell-line drug sensitivity can predict patient-level drug response in LUAD.

---

## 1. TCGA-LUAD Baseline Dimensions (`2,021` Features vs `2,022` Total Columns)
In `HARMONIZED_multiomics_complete.tsv` (`506 rows x 2,022 columns`):
- **Primary Index Column (`1` column):** `Case_ID` (`TCGA-xx-xxxx`, 506 unique patients, 0 duplicates).
- **Total Feature Columns (`{total_features}` features):**
  - `CLIN__`: **{clin_n}** clinical features (`0` NaN)
  - `CNV__`: **{cnv_n}** copy-number summary features (`0` NaN)
  - `MUT__`: **{mut_n}** somatic mutation features (`1,000` binary gene mutation indicators + `1` `MUT__total_nonsilent_mutations` count; `0` NaN)
  - `RNA_VST__`: **{rna_n}** variance-stabilized gene expression features (`0` NaN)
- **Check:** `1 (Case_ID) + {clin_n} + {cnv_n} + {mut_n} + {rna_n} = {total_cols} total columns` (`{total_features} features`).

---

## 2. Pipeline Execution Summary (Stages 1–6)
1. **Stage 1 — TCGA-LUAD Baseline Verification (`validate_stage1_tcga.py`):** Verified `506 patients x 2,022 columns` (`2,021` features), zero duplicate `Case_ID`s, and zero missing values.
2. **Stage 2 — DepMap/CCLE LUAD Extraction (`extract_stage2_depmap_luad.py`):** Filtered `2,554` DepMap models to **98 LUAD cell lines** (`ModelID`: `ACH-xxxxxx`), extracting `87` RNA-seq profiles (`19,219` genes), `66` WGS gene-level CNV profiles (`19,340` genes), and `90` somatic mutation profiles (`14,323` features), with **66 cell lines** complete across all 3 modalities.
3. **Stage 3 — Pharmacogenomic Standardization (`process_stage3_depmap_export.py` & `merge_stage3_gdsc_ic50.py`):**
   - **AUC Endpoint:** Standardized **118,995 valid `(Cell Line x Drug)` AUC pairs** across **73 LUAD cell lines** (`2,625` screen-drug targets spanning `CTRP`, `GDSC1`, `GDSC2`, and `PRISM`).
   - **Log2(IC50) Endpoint:** Separately extracted and standardized **8,753 GDSC1/2 `Log2_IC50` pairs** (`444` screen-drug targets across **61 LUAD cell lines**).
4. **Stage 4 — HGNC Gene Harmonization & Cross-Domain Z-Score Alignment (`harmonize_stage4_genes.py`):** Mapped `1,000 / 1,000` TCGA Ensembl IDs to official HGNC symbols, identifying **758 common RNA genes** and **987 common somatic mutation genes**, and standardized expression scales (`mean = 0.0000`, `std = 1.0000`).
5. **Stage 5 & 5B — Modular ML Feature Matrices & Cell-Line Splits (`build_stage5_ml_matrices.py` & `generate_stage5b_data_splits.py`):** Exported column-aligned predictor sets (`Set 1`, `Set 2`, `Set 2B`, `Set 3`), separate `AUC` and `Log2_IC50` target matrices, and leakage-free cell-line-level **70% Train / 15% Validation / 15% Test** splits plus **5-Fold CV** assignments (`seed = 42`).
6. **Stage 6 — Documentation, Feature Dictionary & Drug-Wise Coverage (`generate_stage6_docs.py` & `generate_drug_coverage_and_fix_docs.py`):** Generated `Phase3_Feature_Dictionary.tsv`, `Phase3_Drug_Wise_Sample_Coverage.tsv`, and this README inside `05_qc_and_docs/`.

---

## 3. Dataset Dimensions Summary

### A. Cross-Domain Predictor Matrices (`03_processed_matrices/`)
| Feature Set | DepMap Train/Eval File | DepMap Shape (Rows x Features) | TCGA Inference File | TCGA Shape (Rows x Features) | Description |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Set 1 (RNA-Only)** | `ML_Set1_DepMap_RNA_Zscore.tsv` | `66 x 758` (`NaN=0`) | `ML_Set1_TCGA_RNA_Zscore.tsv` | `506 x 758` (`NaN=0`) | Gene-wise Z-scored expression across 758 common genes |
| **Set 2 (Multi-Omics)** | `ML_Set2_DepMap_MultiOmics_RNA_MUT.tsv` | `64 x 1,745` (`NaN=0`) | `ML_Set2_TCGA_MultiOmics_RNA_MUT.tsv` | `506 x 1,745` (`NaN=0`) | 758 `RNA__` + 987 binary `MUT__` features |
| **Set 2B (3-Omics Bench)** | `ML_Set2B_DepMap_Full3Omics_RNA_MUT_CNV.tsv` | `51 x 2,487` | — | — | DepMap-only benchmark (758 `RNA__` + 987 `MUT__` + 742 `CNV__`) |
| **Set 3 (LUAD Drivers)** | `ML_Set3_DepMap_LUAD_Drivers.tsv` | `64 x 33` (`NaN=0`) | `ML_Set3_TCGA_LUAD_Drivers.tsv` | `506 x 33` (`NaN=0`) | Curated LUAD driver & pathway panel (`RNA__` + `MUT__`) |

### B. Separate Drug-Response Target Matrices & Drug-Wise Coverage (`03_processed_matrices/`)
`AUC` and `Log2(IC50)` are maintained as **separate wide target matrices** indexed on the exact same `66` Set 1 DepMap LUAD cell lines (`ModelID`):
1. **`ML_Targets_DepMap_AUC.tsv` (`66 cell lines x 2,625 screen-drug columns`):**
   - Covers `CTRP`, `GDSC1`, `GDSC2`, and `PRISM` Area Under the Dose-Response Curve (`[0, 1]`; lower `AUC` = higher drug sensitivity).
2. **`ML_Targets_DepMap_Log2IC50.tsv` (`66 cell lines x 444 screen-drug columns`):**
   - Covers `GDSC1` and `GDSC2` $\\log_2(\\text{{IC}}_{{50}})$ in $\\mu\\text{{M}}$ (lower `Log2_IC50` = higher drug potency/sensitivity).
3. **Full Drug-Wise Sample Coverage:** See `05_qc_and_docs/Phase3_Drug_Wise_Sample_Coverage.tsv` for exact profiled cell-line counts, coverage percentages, and min/median/mean/SD/max distributions across all `2,625` `AUC` targets and `444` `Log2_IC50` targets.

### C. Cell-Line-Level Train / Validation / Test Splits (`03_processed_matrices/data_splits/`)
- **Master Registry:** `DepMap_LUAD_Master_Data_Splits.tsv` (`66` cell lines, `random_state = 42`, stratified by screen coverage and multi-omics completeness, zero cell-line overlap across partitions).
- **Set 1 (`n = 66`):** `46` Train (`69.7%`) / `10` Validation (`15.2%`) / `10` Test (`15.2%`) + 5-Fold CV (`14, 13, 13, 13, 13`).
- **Set 2 & Set 3 (`n = 64`):** `45` Train (`70.3%`) / `9` Validation (`14.1%`) / `10` Test (`15.6%`), strictly nested inside Set 1.
"""

readme_out = os.path.join(DOCS_DIR, "Phase3_Pharmacogenomics_README.md")
with open(readme_out, "w", encoding="utf-8") as f:
    f.write(readme_text)

# 4. Append Phase3_Drug_Wise_Sample_Coverage.tsv to Phase3_Feature_Dictionary.tsv if not already listed
dict_path = os.path.join(DOCS_DIR, "Phase3_Feature_Dictionary.tsv")
if os.path.exists(dict_path):
    dict_df = pd.read_csv(dict_path, sep="\t")
    dict_df = dict_df[dict_df["Filename"] != "05_qc_and_docs/Phase3_Drug_Wise_Sample_Coverage.tsv"]
    new_row = pd.DataFrame([{
        "Filename": "05_qc_and_docs/Phase3_Drug_Wise_Sample_Coverage.tsv",
        "Role": "Drug-Wise Sample Coverage & Distribution Report",
        "Rows": len(cov_df),
        "Columns": len(cov_df.columns),
        "Index_Key": "Metric + Target_Column (Source__Drug)",
        "Column_Prefixes": "CTRP__, GDSC1__, GDSC2__, PRISM__",
        "Sample_Columns": ", ".join(cov_df.columns[:5]),
        "Description": "Exact cell-line sample counts, coverage %, and min/median/mean/std/max across all 2,625 AUC and 444 Log2_IC50 targets",
    }])
    dict_df = pd.concat([dict_df, new_row], ignore_index=True)
    dict_df.to_csv(dict_path, sep="\t", index=False)

print("=== ITEM #4 RESOLVED: FEATURE COUNT CLARIFICATION & DRUG-WISE COVERAGE COMPLETE ===")
print(f"1. TCGA Column Verification: {total_cols} total columns = 1 (Case_ID) + {total_features} features "
      f"(CLIN={clin_n}, CNV={cnv_n}, MUT={mut_n}, RNA_VST={rna_n})")
print(f"2. Drug-Wise Coverage Table: {cov_out} ({len(cov_df)} total screen-drug entries: "
      f"{(cov_df['Metric']=='AUC').sum()} AUC + {(cov_df['Metric']=='Log2_IC50').sum()} Log2_IC50)")
print(f"3. Updated README saved to:  {readme_out}")
print("\nTop 10 Most-Profiled Drug Targets (AUC & Log2_IC50):")
print(
    cov_df.groupby("Metric", group_keys=False).head(5)[
        ["Metric", "Target_Column", "n_Profiled_Cell_Lines", "Coverage_Pct", "Median", "Min", "Max"]
    ].to_string(index=False)
)