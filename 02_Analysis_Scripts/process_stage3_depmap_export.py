import os
import re
import pandas as pd
import numpy as np

META_PATH = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices\DepMap_LUAD_cell_metadata.tsv"
DRUG_RAW_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\02_raw_drug_response"
OUT_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
QC_OUT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage3_Pharmacogenomics_QC.txt"

os.makedirs(OUT_DIR, exist_ok=True)
meta = pd.read_csv(META_PATH, sep="\t")
luad_ids = set(meta["ModelID"].dropna().unique())
id_to_name = dict(zip(meta["ModelID"], meta["CellLineName"]))

# Locate the depmap_export CSV in 02_raw_drug_response
export_files = [f for f in os.listdir(DRUG_RAW_DIR) if f.startswith("depmap_export") and f.endswith(".csv")]
if not export_files:
    raise FileNotFoundError(f"No depmap_export*.csv found in {DRUG_RAW_DIR}")

export_path = os.path.join(DRUG_RAW_DIR, sorted(export_files)[-1])
raw_df = pd.read_csv(export_path, low_memory=False)
first_col = raw_df.columns[0]
raw_df = raw_df.rename(columns={first_col: "ModelID"})

# Filter to LUAD cell lines
luad_df = raw_df[raw_df["ModelID"].isin(luad_ids)].copy()

def parse_drug_header(col):
    patterns = [
        (r"^Drug sensitivity AUC \(CTD\^2\)\s+(.+)$", "CTRP"),
        (r"^Drug sensitivity AUC \(Sanger GDSC1\)\s+(.+)$", "GDSC1"),
        (r"^Drug sensitivity AUC \(Sanger GDSC2\)\s+(.+)$", "GDSC2"),
        (r"^PRISM Repurposing Secondary \(AUC\)\s+(.+)$", "PRISM"),
    ]
    for pat, source in patterns:
        m = re.match(pat, col)
        if m:
            rest = m.group(1).strip()
            # Extract trailing source ID like (CTRP:616354) or (GDSC2:1003) if present
            id_match = re.search(r"\((CTRP:\d+|GDSC1:\d+|GDSC2:\d+)\)$", rest)
            ext_id = id_match.group(1) if id_match else ""
            drug_name = re.sub(r"\s*\((CTRP:\d+|GDSC1:\d+|GDSC2:\d+)\)$", "", rest).strip()
            std_id = re.sub(r"[^A-Z0-9]", "", drug_name.upper())
            return source, drug_name, std_id, ext_id
    return None, col, "", ""

long_records = []
meta_records = []

for col in luad_df.columns[1:]:
    source, drug_name, std_id, ext_id = parse_drug_header(col)
    if source is None:
        continue

    meta_records.append({
        "Drug_Standard_ID": std_id,
        "Drug_Name": drug_name,
        "Source": source,
        "External_Drug_ID": ext_id,
        "Raw_Column": col,
    })

    sub = luad_df[["ModelID", col]].dropna(subset=[col]).copy()
    sub = sub.rename(columns={col: "AUC"})
    sub["CellLineName"] = sub["ModelID"].map(id_to_name)
    sub["Drug_Standard_ID"] = std_id
    sub["Drug_Name"] = drug_name
    sub["Source"] = source
    sub["External_Drug_ID"] = ext_id
    long_records.append(sub)

master_long = pd.concat(long_records, ignore_index=True)
master_long = master_long[
    ["ModelID", "CellLineName", "Drug_Standard_ID", "Drug_Name", "Source", "External_Drug_ID", "AUC"]
].sort_values(["Source", "Drug_Standard_ID", "ModelID"])

master_long.to_csv(os.path.join(OUT_DIR, "LUAD_pharmacogenomics_long_master.tsv"), sep="\t", index=False)

# Save standardized drug metadata catalog
drug_meta_df = pd.DataFrame(meta_records).drop_duplicates().sort_values(["Source", "Drug_Standard_ID"])
drug_meta_df.to_csv(os.path.join(OUT_DIR, "drug_metadata_master.tsv"), sep="\t", index=False)

# Create wide matrix (ModelID x Source__Drug_Standard_ID) for direct ML alignment
master_long["Source_Drug_Col"] = master_long["Source"] + "__" + master_long["Drug_Standard_ID"]
wide_auc = master_long.pivot_table(index="ModelID", columns="Source_Drug_Col", values="AUC", aggfunc="mean")
wide_auc.to_csv(os.path.join(OUT_DIR, "LUAD_drug_AUC_wide_matrix.tsv"), sep="\t")

# Generate Stage 3 QC report
qc_lines = [
    "=== STAGE 3: PHARMACOGENOMIC DRUG-RESPONSE STANDARDIZATION QC ===",
    f"Input File: {os.path.basename(export_path)}",
    f"Total LUAD Cell Lines with >=1 Drug Measurement: {master_long['ModelID'].nunique()} / {len(luad_ids)}",
    f"Total Valid (Cell Line x Drug) AUC Records: {len(master_long)}",
    f"Total Unique Standardized Drug IDs Across Screens: {master_long['Drug_Standard_ID'].nunique()}",
    f"Wide AUC Matrix Shape: {wide_auc.shape[0]} cell lines x {wide_auc.shape[1]} screen-drug features\n",
    "Breakdown by Screen Source:",
]
for src, grp in master_long.groupby("Source"):
    qc_lines.append(
        f"  - {src:<6}: {grp['ModelID'].nunique():>2} LUAD cell lines | "
        f"{grp['Drug_Standard_ID'].nunique():>4} unique drugs | "
        f"{len(grp):>5} valid AUC pairs | AUC range=[{grp['AUC'].min():.4f}, {grp['AUC'].max():.4f}]"
    )

report = "\n".join(qc_lines)
print(report)
with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write(report + "\n")
print(f"\nSaved Stage 3 QC report to: {QC_OUT}")