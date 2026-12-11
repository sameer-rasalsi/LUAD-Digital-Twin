"""
Sample selection for the combined primary DESeq2 analysis (Mandakini's email, 13 Oct 2026).

Rules applied (all written to Sample_Selection_Log.csv, nothing deleted silently):
  1. Primary comparison = Primary Tumor (01) vs Solid Tissue Normal (11).
  2. Recurrent Tumor (02) and any other sample type are EXCLUDED and logged.
  3. One representative file per patient per sample type. Where several files/aliquots exist,
     keep the one with the LARGEST library size (total raw counts); tie -> lowest sample barcode,
     then lowest file UUID. Counts are never summed; repeated aliquots are never kept as separate samples.

Run from the 'Luad phase II' folder:
    python3 select_samples.py --matrix "Juhi has done all the shit/TCGA_LUAD_Raw_Count_Matrix_All_601_Files.csv"

Outputs (current folder):
    FINAL_RNA_Count_Matrix.tsv        genes x selected samples, raw integer counts (columns = Sample_ID)
    FINAL_RNA_Sample_Metadata.tsv     Sample_ID | Case_ID | Sample_Type | Group | GDC_File_UUID | Student
    Sample_Selection_Log.csv          every one of the 601 files: kept / excluded + reason
    Sample_Selection_Summary.txt      counts for the email / report
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--matrix", required=True, help="Juhi's 601-file count matrix (genes x file UUIDs)")
ap.add_argument("--mapping", default="TCGA_LUAD_metadata_mapping_initial.csv",
                help="601-row file-to-sample mapping (default: TCGA_LUAD_metadata_mapping_initial.csv)")
ap.add_argument("--srishti_cases", default=None, help="optional: Srishti_case_list.csv (to fill the Student column)")
args = ap.parse_args()

BARCODE = re.compile(r"^TCGA-\w{2}-\w{4}-\d{2}[A-Z]")
TYPE = {"01": "Primary Tumor", "02": "Recurrent Tumor", "11": "Solid Tissue Normal"}
out = []


def say(s=""):
    print(s)
    out.append(s)


# ---------- load mapping ----------
mp = pd.read_csv(args.mapping, dtype=str)
say(f"Mapping file: {args.mapping} | rows: {len(mp)}")
if "file_id" not in mp.columns:
    sys.exit(f"STOP: no 'file_id' column in mapping. Columns: {list(mp.columns)}")
bc_col = next((c for c in ["sample_barcode", "sample_id", "entity_id"] if c in mp.columns
               and mp[c].fillna("").map(lambda v: bool(BARCODE.match(v))).all()), None)
if bc_col is None:
    sys.exit("STOP: no column with TCGA barcodes (TCGA-XX-XXXX-01A...). Columns: " + str(list(mp.columns)))
say(f"Using barcode column '{bc_col}' and file UUID column 'file_id'")
mp["Sample_ID"] = mp[bc_col].str[:16]          # TCGA-XX-XXXX-01A
mp["Case_ID"] = mp[bc_col].str[:12]            # TCGA-XX-XXXX
mp["code"] = mp[bc_col].str[13:15]             # 01 / 02 / 11
mp["Sample_Type"] = mp["code"].map(TYPE).fillna("Other (" + mp["code"] + ")")

# ---------- load matrix, library sizes ----------
mat = pd.read_csv(args.matrix, index_col=0)
say(f"Matrix: {mat.shape[0]} genes x {mat.shape[1]} file columns")
missing = set(mp["file_id"]) - set(mat.columns)
if missing:
    sys.exit(f"STOP: {len(missing)} mapping file_ids are not columns in the matrix, e.g. {sorted(missing)[:3]}")
mp["library_size"] = mp["file_id"].map(mat.sum(axis=0).astype("int64"))

# ---------- apply rules ----------
mp["decision"], mp["reason"] = "", ""
excl = ~mp["code"].isin(["01", "11"])
mp.loc[excl & (mp["code"] == "02"), ["decision", "reason"]] = ["EXCLUDED", "Recurrent Tumor (excluded from primary comparison)"]
mp.loc[excl & (mp["code"] != "02"), ["decision", "reason"]] = ["EXCLUDED", "Sample type not part of primary comparison"]

cand = mp[~excl].copy()
cand = cand.sort_values(["Case_ID", "code", "library_size", "Sample_ID", "file_id"],
                        ascending=[True, True, False, True, True])
cand["rank"] = cand.groupby(["Case_ID", "code"]).cumcount()
n_in_group = cand.groupby(["Case_ID", "code"])["file_id"].transform("size")
keep_idx = cand.index[cand["rank"] == 0]
drop_idx = cand.index[cand["rank"] > 0]
mp.loc[keep_idx, "decision"] = "KEPT"
mp.loc[keep_idx, "reason"] = ["Sole file for this patient/type" if n == 1 else
                              f"Largest library size among {n} files for this patient/type"
                              for n in n_in_group.loc[keep_idx]]
mp.loc[drop_idx, "decision"] = "EXCLUDED"
mp.loc[drop_idx, "reason"] = ["Repeated sample/aliquot for same patient & type; smaller library size than retained file"] * len(drop_idx)

# ---------- final tables ----------
sel = mp[mp["decision"] == "KEPT"].copy()
sel["Group"] = sel["code"].map({"01": "Tumor", "11": "Normal"})
student = "Unassigned"
if args.srishti_cases and Path(args.srishti_cases).exists():
    sc = pd.read_csv(args.srishti_cases, dtype=str)
    ccol = next((c for c in sc.columns if sc[c].fillna("").str.match(r"^TCGA-\w{2}-\w{4}$").all()), None)
    if ccol:
        mine = set(sc[ccol])
        sel["Student"] = sel["Case_ID"].map(lambda c: "Srishti" if c in mine else "Juhi")
    else:
        say("NOTE: could not find a TCGA case-ID column in the case list; Student left 'Unassigned'")
if "Student" not in sel:
    sel["Student"] = student

meta = sel[["Sample_ID", "Case_ID", "Sample_Type", "Group", "file_id", "Student", "library_size"]] \
    .rename(columns={"file_id": "GDC_File_UUID"}).sort_values(["Group", "Case_ID"], ascending=[False, True])
meta = meta.reset_index(drop=True)
final = mat[meta["GDC_File_UUID"]].copy()
final.columns = meta["Sample_ID"]
final.index.name = "gene_id"

assert list(final.columns) == list(meta["Sample_ID"])
assert not final.columns.duplicated().any(), "duplicate Sample_ID after selection"
assert not meta.duplicated(["Case_ID", "Group"]).any(), "more than one sample per patient per type"

final.to_csv("FINAL_RNA_Count_Matrix.tsv", sep="\t")
meta.drop(columns="library_size").to_csv("FINAL_RNA_Sample_Metadata.tsv", sep="\t", index=False)
mp.drop(columns=["rank"], errors="ignore").to_csv("Sample_Selection_Log.csv", index=False)

# ---------- summary ----------
tumor, normal = meta[meta.Group == "Tumor"], meta[meta.Group == "Normal"]
paired = set(tumor.Case_ID) & set(normal.Case_ID)
dup_groups = (cand.groupby(["Case_ID", "code"]).size() > 1).sum()
say("\n=== SELECTION SUMMARY ===")
say(f"Files in mapping/matrix                     : {len(mp)}")
say(f"Excluded - Recurrent Tumor                  : {int((mp.code == '02').sum())}")
say(f"Excluded - other sample types               : {int((excl & (mp.code != '02')).sum())}")
say(f"Patient/type groups with >1 file (resolved) : {int(dup_groups)}  -> {len(drop_idx)} extra files excluded")
say(f"FINAL samples                               : {len(meta)}  (Tumor {len(tumor)}, Normal {len(normal)})")
say(f"FINAL patients                              : {meta.Case_ID.nunique()}")
say(f"Patients with BOTH tumor and normal (pairs) : {len(paired)}")
say(f"Student split of final samples              : {meta.Student.value_counts().to_dict()}")
say(f"Library size of selected samples (min/median/max): "
    f"{int(meta.library_size.min()):,} / {int(meta.library_size.median()):,} / {int(meta.library_size.max()):,}")
say("Matrix columns match metadata Sample_ID exactly: True")
Path("Sample_Selection_Summary.txt").write_text("\n".join(out))
print("\nSaved: FINAL_RNA_Count_Matrix.tsv, FINAL_RNA_Sample_Metadata.tsv, Sample_Selection_Log.csv, Sample_Selection_Summary.txt")
