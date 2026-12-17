import os
import re
import glob
import pandas as pd
import numpy as np

META_PATH = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices\DepMap_LUAD_cell_metadata.tsv"
DRUG_RAW_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\02_raw_drug_response"
OUT_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
QC_OUT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage3_Pharmacogenomics_QC.txt"

meta = pd.read_csv(META_PATH, sep="\t")
luad_ids = set(meta["ModelID"].dropna().unique())
id_to_name = dict(zip(meta["ModelID"], meta["CellLineName"]))

def find_file(pattern):
    matches = sorted(glob.glob(os.path.join(DRUG_RAW_DIR, pattern)))
    if not matches:
        raise FileNotFoundError(f"Could not find {pattern} in {DRUG_RAW_DIR}")
    return matches[0]

def standardize_drug_name(name):
    return re.sub(r"[^A-Z0-9]", "", str(name).upper())

ic50_records = []

for source_tag, mat_pat, cond_pat in [
    ("GDSC1", "GDSC1Log2IC50Matrix*.csv", "GDSC1Log2ViabilityCollapsedConditions*.csv"),
    ("GDSC2", "GDSC2Log2IC50Matrix*.csv", "GDSC2Log2ViabilityCollapsedConditions*.csv"),
]:
    mat_path = find_file(mat_pat)
    cond_path = find_file(cond_pat)

    cond_df = pd.read_csv(cond_path, low_memory=False)[["CompoundID", "CompoundName", "SampleID"]].drop_duplicates()
    dpc_to_meta = cond_df.set_index("CompoundID").to_dict(orient="index")

    ic50_mat = pd.read_csv(mat_path, low_memory=False).rename(columns={"Unnamed: 0": "ModelID"})
    ic50_luad = ic50_mat[ic50_mat["ModelID"].isin(luad_ids)].copy()

    long_ic50 = ic50_luad.melt(id_vars="ModelID", var_name="CompoundID", value_name="Log2_IC50").dropna(subset=["Log2_IC50"])
    long_ic50["Drug_Name"] = long_ic50["CompoundID"].map(lambda x: dpc_to_meta.get(x, {}).get("CompoundName", x))
    long_ic50["External_Drug_ID"] = long_ic50["CompoundID"].map(lambda x: dpc_to_meta.get(x, {}).get("SampleID", ""))
    long_ic50["Drug_Standard_ID"] = long_ic50["Drug_Name"].apply(standardize_drug_name)
    long_ic50["Source"] = source_tag
    long_ic50["CellLineName"] = long_ic50["ModelID"].map(id_to_name)

    ic50_records.append(long_ic50)

ic50_all = pd.concat(ic50_records, ignore_index=True)

# Merge Log2_IC50 into the existing Stage 3 master long table (which holds AUC across all 4 screens)
master_path = os.path.join(OUT_DIR, "LUAD_pharmacogenomics_long_master.tsv")
master_df = pd.read_csv(master_path, sep="\t")
if "Log2_IC50" in master_df.columns:
    master_df = master_df.drop(columns=["Log2_IC50"])

# Outer merge on (ModelID, Source, Drug_Standard_ID, External_Drug_ID) so no AUC or IC50 pair is lost
ic50_merge_sub = ic50_all[["ModelID", "Source", "Drug_Standard_ID", "External_Drug_ID", "Log2_IC50"]].groupby(
    ["ModelID", "Source", "Drug_Standard_ID", "External_Drug_ID"], as_index=False
)["Log2_IC50"].mean()

merged_master = pd.merge(
    master_df,
    ic50_merge_sub,
    on=["ModelID", "Source", "Drug_Standard_ID", "External_Drug_ID"],
    how="outer",
)
merged_master["CellLineName"] = merged_master["CellLineName"].fillna(merged_master["ModelID"].map(id_to_name))
merged_master = merged_master.sort_values(["Source", "Drug_Standard_ID", "ModelID"])
merged_master.to_csv(master_path, sep="\t", index=False)

# Save wide Log2_IC50 matrix (ModelID x Source__Drug_Standard_ID)
ic50_all["Source_Drug_Col"] = ic50_all["Source"] + "__" + ic50_all["Drug_Standard_ID"]
wide_ic50 = ic50_all.pivot_table(index="ModelID", columns="Source_Drug_Col", values="Log2_IC50", aggfunc="mean")
wide_ic50.to_csv(os.path.join(OUT_DIR, "LUAD_drug_Log2IC50_wide_matrix.tsv"), sep="\t")

# Append IC50 verification stats to Stage 3 QC report
qc_add = [
    "\n=== STAGE 3 ADD-ON: GDSC1 & GDSC2 LOG2(IC50) MERGE QC ===",
    f"Total Valid Log2_IC50 Pairs Merged: {merged_master['Log2_IC50'].notna().sum()}",
    f"Wide Log2_IC50 Matrix Shape: {wide_ic50.shape[0]} cell lines x {wide_ic50.shape[1]} GDSC1/2 drug columns",
]
for src in ["GDSC1", "GDSC2"]:
    sub = merged_master[merged_master["Source"] == src]
    qc_add.append(
        f"  - {src}: {sub['Log2_IC50'].notna().sum()} valid Log2_IC50 pairs | "
        f"Both AUC & Log2_IC50 present: {(sub['AUC'].notna() & sub['Log2_IC50'].notna()).sum()}"
    )

qc_text = "\n".join(qc_add)
print(qc_text)
with open(QC_OUT, "a", encoding="utf-8") as f:
    f.write(qc_text + "\n")