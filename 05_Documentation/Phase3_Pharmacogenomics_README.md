# Phase III: Pharmacogenomic Data Curation & Cross-Domain Alignment (LUAD Digital Twin)

## Overview
Phase III links **TCGA-LUAD patient multi-omics profiles (`n = 506` patients)** with **DepMap/CCLE LUAD cancer cell line multi-omics (`n = 98` cell lines)** and **large-scale pharmacogenomic drug screens (`CTRP`, `GDSC1`, `GDSC2`, and `PRISM`)** so machine learning models trained on cell-line drug sensitivity can predict patient-level drug response in LUAD.

---

## 1. TCGA-LUAD Baseline Dimensions (`2,021` Features vs `2,022` Total Columns)
In `HARMONIZED_multiomics_complete.tsv` (`506 rows x 2,022 columns`):
- **Primary Index Column (`1` column):** `Case_ID` (`TCGA-xx-xxxx`, 506 unique patients, 0 duplicates).
- **Total Feature Columns (`2021` features):**
  - `CLIN__`: **14** clinical features (`0` NaN)
  - `CNV__`: **6** copy-number summary features (`0` NaN)
  - `MUT__`: **1001** somatic mutation features (`1,000` binary gene mutation indicators + `1` `MUT__total_nonsilent_mutations` count; `0` NaN)
  - `RNA_VST__`: **1000** variance-stabilized gene expression features (`0` NaN)
- **Check:** `1 (Case_ID) + 14 + 6 + 1001 + 1000 = 2022 total columns` (`2021 features`).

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
   - Covers `GDSC1` and `GDSC2` $\log_2(\text{IC}_{50})$ in $\mu\text{M}$ (lower `Log2_IC50` = higher drug potency/sensitivity).
3. **Full Drug-Wise Sample Coverage:** See `05_qc_and_docs/Phase3_Drug_Wise_Sample_Coverage.tsv` for exact profiled cell-line counts, coverage percentages, and min/median/mean/SD/max distributions across all `2,625` `AUC` targets and `444` `Log2_IC50` targets.

### C. Cell-Line-Level Train / Validation / Test Splits (`03_processed_matrices/data_splits/`)
- **Master Registry:** `DepMap_LUAD_Master_Data_Splits.tsv` (`66` cell lines, `random_state = 42`, stratified by screen coverage and multi-omics completeness, zero cell-line overlap across partitions).
- **Set 1 (`n = 66`):** `46` Train (`69.7%`) / `10` Validation (`15.2%`) / `10` Test (`15.2%`) + 5-Fold CV (`14, 13, 13, 13, 13`).
- **Set 2 & Set 3 (`n = 64`):** `45` Train (`70.3%`) / `9` Validation (`14.1%`) / `10` Test (`15.6%`), strictly nested inside Set 1.
