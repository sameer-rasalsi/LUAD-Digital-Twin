"""
Build the DESeq2 count matrix for Srishti's half (301 files / 293 cases).

Run from the 'Luad phase II' folder:
    python3 build_count_matrix.py --counts_dir raw_counts

Output (written to the current folder):
    Srishti_count_matrix.csv      rows = genes, columns = Sample_ID, values = raw integer counts
    Srishti_sample_metadata.csv   Sample_ID | Case_ID | Sample_Type | Group | GDC_File_UUID | Student
    Srishti_count_matrix_QC.txt   checks performed
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--counts_dir", required=True,
                help="Folder containing the unzipped GDC count files (searched recursively)")
args = ap.parse_args()

SAMPLE_RE = re.compile(r"^TCGA-\w{2}-\w{4}-\d{2}[A-Z]$")   # e.g. TCGA-44-2655-01A
CASE_RE = re.compile(r"^TCGA-\w{2}-\w{4}$")                # e.g. TCGA-44-2655
TYPE_NAMES = {"01": "Primary Tumor", "02": "Recurrent Tumor", "11": "Solid Tissue Normal"}

# ---------- 1. Load my validated inventory ----------
inv_path = next(Path(".").rglob("Srishti_inventory_validated.csv"))
inv = pd.read_csv(inv_path, dtype=str)
print("Inventory:", inv_path, "| rows:", len(inv))


def pick_matching(cands, regex, label):
    """First candidate column whose values ALL look like TCGA IDs of the right shape."""
    for c in cands:
        if c in inv.columns and inv[c].notna().all() and inv[c].map(lambda v: bool(regex.match(v.strip()))).all():
            return c
    sys.exit(f"\nSTOP: no column holds proper TCGA {label} values. Tried: {cands}\n"
             + "\n".join(f"  {c}: {inv[c].head(3).tolist()}" for c in cands if c in inv.columns)
             + "\nTell Claude which column has the TCGA IDs.")


uuid_col = "file_id"
fname_col = "file_name" if "file_name" in inv.columns else None
sample_col = pick_matching(["sample_barcode", "sample_id", "entity_id"], SAMPLE_RE, "Sample ID")
case_col = pick_matching(["case_barcode", "case_id"], CASE_RE, "Case ID")
print(f"Using: Sample_ID <- '{sample_col}', Case_ID <- '{case_col}', file UUID <- '{uuid_col}'")
print("  example:", inv[sample_col].iloc[0], "|", inv[case_col].iloc[0], "|", inv[uuid_col].iloc[0])

# ---------- 2. Index the count files on disk ----------
counts_dir = Path(args.counts_dir)
by_folder, by_name = {}, {}
for p in counts_dir.rglob("*.tsv"):
    by_folder[p.parent.name] = p        # GDC layout: <file UUID>/<name>.tsv
    by_name[p.name] = p
print("Count .tsv files found on disk:", len(by_name))

# ---------- 3. Read each file, keep gene_id + unstranded ----------
cols, missing = {}, []
for _, r in inv.iterrows():
    uuid = r[uuid_col]
    p = by_folder.get(uuid) or (by_name.get(r[fname_col]) if fname_col else None)
    if p is None:
        missing.append(uuid)
        continue
    d = pd.read_csv(p, sep="\t", comment="#", dtype={"gene_id": str})
    d = d[~d["gene_id"].str.startswith("N_")]          # drop STAR summary rows
    if "unstranded" not in d.columns:
        sys.exit(f"STOP: no 'unstranded' column in {p}. Columns: {list(d.columns)}")
    sid = r[sample_col].strip()
    if sid in cols:
        sys.exit(f"STOP: duplicate Sample_ID {sid}. Do not silently drop it - report to coordinator.")
    cols[sid] = d.set_index("gene_id")["unstranded"]

if missing:
    print(f"\nSTOP: {len(missing)} of {len(inv)} count files were not found in {counts_dir}.")
    print("First missing UUIDs:", missing[:5])
    sys.exit(1)

# ---------- 4. Assemble and check ----------
mat = pd.concat(cols, axis=1)
mat.index.name = "gene_id"
num = mat.apply(pd.to_numeric, errors="coerce")

qc = [f"Genes (rows): {mat.shape[0]}",
      f"Samples (columns): {mat.shape[1]}",
      f"Any missing values: {bool(num.isna().any().any())}",
      f"Duplicate gene IDs: {int(mat.index.duplicated().sum())}",
      f"Non-integer values: {int((num % 1 != 0).sum().sum())}",
      f"Negative values: {int((num < 0).sum().sum())}"]
mat = num.astype(int)
qc += [f"All-zero genes: {int((mat.sum(axis=1) == 0).sum())}",
       f"Library size (min / median / max): {int(mat.sum().min())} / "
       f"{int(mat.sum().median())} / {int(mat.sum().max())}"]

# ---------- 5. Metadata table ----------
code = inv[sample_col].str.strip().str[-3:-1]          # '01' from ...-01A
meta = pd.DataFrame({
    "Sample_ID": inv[sample_col].str.strip(),
    "Case_ID": inv[case_col].str.strip(),
    "Sample_Type": code.map(TYPE_NAMES).fillna("CHECK"),
    "Group": code.map(lambda c: "Tumor" if c.isdigit() and int(c) < 10
                      else ("Normal" if c.isdigit() and 10 <= int(c) < 20 else "CHECK")),
    "GDC_File_UUID": inv[uuid_col],
    "Student": "Srishti",
})
meta = meta.set_index("Sample_ID").loc[list(mat.columns)].rename_axis("Sample_ID").reset_index()  # same order as matrix

qc += [f"Metadata rows: {len(meta)}",
       f"Matrix columns match metadata Sample_ID exactly (same order): "
       f"{list(mat.columns) == list(meta['Sample_ID'])}",
       "Sample types:\n" + meta["Sample_Type"].value_counts().to_string(),
       "Group counts:\n" + meta["Group"].value_counts().to_string()]
if "sample_type_from_barcode" in inv.columns:
    qc.append("Inventory's own sample_type_from_barcode (for cross-check):\n"
              + inv["sample_type_from_barcode"].value_counts().to_string())

mat.to_csv("Srishti_count_matrix.csv")
meta.to_csv("Srishti_sample_metadata.csv", index=False)
Path("Srishti_count_matrix_QC.txt").write_text("\n".join(qc))
print("\n".join(qc))
print("\nSaved: Srishti_count_matrix.csv, Srishti_sample_metadata.csv, Srishti_count_matrix_QC.txt")