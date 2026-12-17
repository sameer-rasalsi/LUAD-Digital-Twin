import os
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold, train_test_split

PROC_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
SPLIT_DIR = os.path.join(PROC_DIR, "data_splits")
QC_OUT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage5B_Data_Splits_QC.txt"
RANDOM_SEED = 42

os.makedirs(SPLIT_DIR, exist_ok=True)

# 1. Load Set 1 (66 models), Set 2 (64 models), and Drug Target Matrices
set1_X = pd.read_csv(os.path.join(PROC_DIR, "ML_Set1_DepMap_RNA_Zscore.tsv"), sep="\t", index_col=0)
set2_X = pd.read_csv(os.path.join(PROC_DIR, "ML_Set2_DepMap_MultiOmics_RNA_MUT.tsv"), sep="\t", index_col=0)
set3_X = pd.read_csv(os.path.join(PROC_DIR, "ML_Set3_DepMap_LUAD_Drivers.tsv"), sep="\t", index_col=0)

targets_auc = pd.read_csv(os.path.join(PROC_DIR, "ML_Targets_DepMap_AUC.tsv"), sep="\t", index_col=0)
targets_ic50 = pd.read_csv(os.path.join(PROC_DIR, "ML_Targets_DepMap_Log2IC50.tsv"), sep="\t", index_col=0)
meta = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_cell_metadata.tsv"), sep="\t").set_index("ModelID")

all_models = list(set1_X.index)
set2_models_set = set(set2_X.index)

# 2. Build Stratification Label Based on Screen Coverage (GDSC1, GDSC2, CTRP, PRISM)
has_gdsc = targets_auc[[c for c in targets_auc.columns if c.startswith(("GDSC1__", "GDSC2__"))]].notna().any(axis=1)
has_ctrp = targets_auc[[c for c in targets_auc.columns if c.startswith("CTRP__")]].notna().any(axis=1)
has_prism = targets_auc[[c for c in targets_auc.columns if c.startswith("PRISM__")]].notna().any(axis=1)
in_set2 = pd.Series([m in set2_models_set for m in all_models], index=all_models)

# Combine into clean strata (fallback to total screen count if any stratum has < 3 samples)
screen_count = has_gdsc.astype(int) + has_ctrp.astype(int) + has_prism.astype(int)
strata = screen_count.astype(str) + "_S2_" + in_set2.astype(int).astype(str)
if strata.value_counts().min() < 3:
    strata = screen_count.astype(str)

# 3. Deterministic 70% Train / 15% Validation / 15% Test Split on Set 1 (66 Models)
train_ids, temp_ids, _, temp_strata = train_test_split(
    all_models,
    strata.loc[all_models],
    test_size=0.30,
    random_state=RANDOM_SEED,
    stratify=strata.loc[all_models],
)

val_ids, test_ids = train_test_split(
    temp_ids,
    test_size=0.50,
    random_state=RANDOM_SEED,
    stratify=temp_strata if temp_strata.value_counts().min() >= 2 else None,
)

split_map = {}
for m in train_ids:
    split_map[m] = "Train"
for m in val_ids:
    split_map[m] = "Validation"
for m in test_ids:
    split_map[m] = "Test"

# 4. Deterministic 5-Fold Cross-Validation Fold Assignment (1 to 5)
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=RANDOM_SEED)
fold_map = {}
for fold_idx, (_, val_idx) in enumerate(skf.split(all_models, strata.loc[all_models]), start=1):
    for i in val_idx:
        fold_map[all_models[i]] = fold_idx

# 5. Assemble Master Split Registry Table
split_df = pd.DataFrame({
    "ModelID": all_models,
    "CellLineName": [meta.loc[m, "CellLineName"] if m in meta.index else "" for m in all_models],
    "In_Set1_RNA": True,
    "In_Set2_MultiOmics": [m in set2_models_set for m in all_models],
    "Split_70_15_15": [split_map[m] for m in all_models],
    "CV_Fold_5": [fold_map[m] for m in all_models],
    "Valid_AUC_Drugs": targets_auc.loc[all_models].notna().sum(axis=1).values,
    "Valid_Log2IC50_Drugs": targets_ic50.loc[all_models].notna().sum(axis=1).values,
})
split_df = split_df.sort_values(["Split_70_15_15", "CV_Fold_5", "ModelID"])
master_split_path = os.path.join(PROC_DIR, "DepMap_LUAD_Master_Data_Splits.tsv")
split_df.to_csv(master_split_path, sep="\t", index=False)

# 6. Export Ready-to-Load Partitioned Files into 03_processed_matrices/data_splits/
def export_partitions(X_df, prefix, valid_models):
    sub_splits = split_df[split_df["ModelID"].isin(valid_models)]
    for part in ["Train", "Validation", "Test"]:
        part_ids = sub_splits[sub_splits["Split_70_15_15"] == part]["ModelID"].tolist()
        X_df.loc[part_ids].to_csv(os.path.join(SPLIT_DIR, f"{prefix}_{part}.tsv"), sep="\t")
        targets_auc.loc[part_ids].to_csv(os.path.join(SPLIT_DIR, f"{prefix}_Targets_AUC_{part}.tsv"), sep="\t")
        targets_ic50.loc[part_ids].to_csv(os.path.join(SPLIT_DIR, f"{prefix}_Targets_Log2IC50_{part}.tsv"), sep="\t")

export_partitions(set1_X, "Set1_RNA", set(set1_X.index))
export_partitions(set2_X, "Set2_MultiOmics", set(set2_X.index))
export_partitions(set3_X, "Set3_Drivers", set(set3_X.index))

# 7. Write Stage 5B Split QC Report
qc_lines = [
    "=== STAGE 5B: DETERMINISTIC TRAIN / VALIDATION / TEST SPLITS QC ===",
    f"Random Seed: {RANDOM_SEED} (Stratified by screen coverage & multi-omics completeness)",
    f"Master Split Registry: {master_split_path}",
    f"Partitioned Matrices Folder: {SPLIT_DIR}\n",
    "Set 1 (RNA-Only, n = 66 LUAD cell lines) Partition Counts:",
]
for part in ["Train", "Validation", "Test"]:
    n = (split_df["Split_70_15_15"] == part).sum()
    qc_lines.append(f"  - {part:<10}: {n:>2} cell lines ({100*n/len(split_df):.1f}%)")

qc_lines.append("\nSet 2 & Set 3 (Multi-Omics RNA+MUT & Drivers, n = 64 LUAD cell lines) Partition Counts:")
s2_sub = split_df[split_df["In_Set2_MultiOmics"]]
for part in ["Train", "Validation", "Test"]:
    n = (s2_sub["Split_70_15_15"] == part).sum()
    qc_lines.append(f"  - {part:<10}: {n:>2} cell lines ({100*n/len(s2_sub):.1f}%)")

qc_lines.append("\n5-Fold Cross-Validation Fold Distribution (All 66 Set 1 Cell Lines):")
for f_idx, cnt in split_df["CV_Fold_5"].value_counts().sort_index().items():
    qc_lines.append(f"  - Fold {f_idx}: {cnt} cell lines")

report = "\n".join(qc_lines)
print(report)
with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write(report + "\n")
print(f"\nSaved Stage 5B Split QC report to: {QC_OUT}")