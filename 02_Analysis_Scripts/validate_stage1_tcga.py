import os
import pandas as pd
import numpy as np

# Paths (adjust DATA_DIR if your uploaded .tsv files are in LUAD-Digital-Twin_Upload\01_Data_Processed)
DATA_DIR = r"D:\DigitalTwin_LUAD_Project\LUAD-Digital-Twin_Upload\01_Data_Processed"
OUT_REPORT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage1_TCGA_Validation_Report.txt"

harmonized_path = os.path.join(DATA_DIR, "HARMONIZED_multiomics_complete.tsv")
index_path = os.path.join(DATA_DIR, "master_patient_index_final.tsv")

df = pd.read_csv(harmonized_path, sep="\t")
idx_df = pd.read_csv(index_path, sep="\t")

report_lines = []
report_lines.append("=== STAGE 1: TCGA-LUAD HARMONIZED DATASET VALIDATION REPORT ===")
report_lines.append(f"Harmonized Matrix Shape: {df.shape[0]} rows x {df.shape[1]} columns")
report_lines.append(f"Master Index Shape:      {idx_df.shape[0]} rows x {idx_df.shape[1]} columns")

# 1. Check Case_ID uniqueness & format
dup_ids = df["Case_ID"].duplicated().sum()
valid_len = (df["Case_ID"].astype(str).str.len() == 12).all()
report_lines.append(f"\n[1] Case_ID Checks:")
report_lines.append(f"    - Duplicate Case_IDs: {dup_ids}")
report_lines.append(f"    - All 12-char TCGA IDs: {valid_len}")

# 2. Check alignment with master_patient_index_final.tsv
expected_complete = set(
    idx_df.loc[
        (idx_df["has_CNV"] == 1)
        & (idx_df["has_Mutation"] == 1)
        & (idx_df["has_RNA_Tumor"] == 1)
        & (idx_df["has_Clinical"] == 1),
        "Case_ID",
    ]
)
actual_complete = set(df["Case_ID"])
report_lines.append(f"\n[2] Master Index Alignment:")
report_lines.append(f"    - Expected 4-modality complete cases: {len(expected_complete)}")
report_lines.append(f"    - Actual rows in harmonized matrix:   {len(actual_complete)}")
report_lines.append(f"    - Exact set match:                    {expected_complete == actual_complete}")

# 3. Modality prefix breakdown & missingness
prefixes = ["CLIN__", "CNV__", "MUT__", "RNA_VST__"]
report_lines.append(f"\n[3] Modality Breakdown & Missing Value Check:")
for p in prefixes:
    cols = [c for c in df.columns if c.startswith(p)]
    na_count = int(df[cols].isna().sum().sum())
    inf_count = int(np.isinf(df[cols].select_dtypes(include=[np.number])).sum().sum())
    report_lines.append(f"    - {p:<10}: {len(cols):>4} features | Missing (NaN): {na_count} | Inf: {inf_count}")

# 4. Binary range check for MUT__ columns
mut_cols = [c for c in df.columns if c.startswith("MUT__") and c != "MUT__total_nonsilent_mutations"]
mut_vals = set(pd.unique(df[mut_cols].values.ravel()))
report_lines.append(f"\n[4] Somatic Mutation Matrix Integrity:")
report_lines.append(f"    - Gene binary columns: {len(mut_cols)} | Unique values: {sorted(mut_vals)}")

# 5. Summary stats check for RNA_VST__ and CNV__
rna_cols = [c for c in df.columns if c.startswith("RNA_VST__")]
cnv_cols = [c for c in df.columns if c.startswith("CNV__")]
report_lines.append(f"\n[5] Numeric Distribution Sanity Check:")
report_lines.append(f"    - RNA_VST__ min={df[rna_cols].min().min():.3f}, max={df[rna_cols].max().max():.3f}")
report_lines.append(f"    - CNV__     min={df[cnv_cols].min().min():.3f}, max={df[cnv_cols].max().max():.3f}")

report_text = "\n".join(report_lines)
print(report_text)

with open(OUT_REPORT, "w", encoding="utf-8") as f:
    f.write(report_text + "\n")
print(f"\nSaved report to: {OUT_REPORT}")