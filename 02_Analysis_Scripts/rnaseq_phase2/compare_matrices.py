"""
Compare Srishti's count matrix (301 samples) against Juhi's 601-file matrix.

Run from the 'Luad phase II' folder:
    python3 compare_matrices.py --juhi "PATH/TO/juhi_matrix_file"

Output: Srishti_vs_Juhi_comparison.txt (also printed on screen). Nothing is modified.
"""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--juhi", required=True, help="Juhi's count matrix file (.csv/.tsv/.txt, optionally .gz)")
ap.add_argument("--mine", default="Srishti_count_matrix.csv")
ap.add_argument("--meta", default="Srishti_sample_metadata.csv")
args = ap.parse_args()

log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.append(s)


# ---------- load mine ----------
mine = pd.read_csv(args.mine, index_col=0)
meta = pd.read_csv(args.meta, dtype=str)
say(f"MINE : {mine.shape[0]} genes x {mine.shape[1]} samples")

# ---------- load Juhi's ----------
jp = Path(args.juhi)
if jp.suffix.lower() in (".xlsx", ".xls"):
    raise SystemExit("Juhi's file is Excel. Ask her for a .csv/.tsv, or save it as CSV, then re-run.")
name = jp.name.lower().replace(".gz", "")
sep = "\t" if name.endswith((".tsv", ".txt")) else ","
j = pd.read_csv(jp, sep=sep, low_memory=False)
say(f"JUHI : file shape as read = {j.shape[0]} rows x {j.shape[1]} columns")
say("JUHI : first columns =", list(j.columns[:6]))

# orientation: genes should be rows (~60,660)
if abs(j.shape[1] - mine.shape[0]) < abs(j.shape[0] - mine.shape[0]) and j.shape[1] > 20000:
    say("JUHI : looks like samples are in ROWS - transposing")
    j = j.set_index(j.columns[0]).T.reset_index()

# gene id column
gcol = "gene_id" if "gene_id" in j.columns else j.columns[0]
j = j.set_index(gcol)
j.index = j.index.astype(str)
j = j.loc[:, [c for c in j.columns if pd.api.types.is_numeric_dtype(j[c])]]  # drop gene_name etc.
say(f"JUHI : {j.shape[0]} genes x {j.shape[1]} numeric columns (gene column = '{gcol}')")

# ---------- match genes ----------
def strip_ver(ix):
    return ix.str.replace(r"\.\d+$", "", regex=True)


common = mine.index.intersection(j.index)
if len(common) < 0.9 * len(mine):
    say("GENES: IDs don't match directly - trying without version suffix (.15 etc.)")
    mine2, j2 = mine.copy(), j.copy()
    mine2.index, j2.index = strip_ver(mine.index.to_series()), strip_ver(j.index.to_series())
    common = mine2.index.intersection(j2.index)
    mine, j = mine2, j2
say(f"GENES: {len(common)} in common | only in mine: {len(mine.index.difference(j.index))} "
    f"| only in Juhi's: {len(j.index.difference(mine.index))}")
say(f"GENES: same order in both files: {list(mine.index) == list(j.index)}")

# ---------- match samples ----------
cols = list(j.columns)
pairs, how = [], {}
for _, r in meta.iterrows():
    sid, uuid = r["Sample_ID"], r["GDC_File_UUID"]
    hit = [c for c in cols if uuid in str(c)]
    method = "file UUID"
    if not hit:
        hit = [c for c in cols if str(c).strip() == sid]
        method = "Sample_ID (exact)"
    if not hit:
        hit = [c for c in cols if sid in str(c)]
        method = "Sample_ID (contained)"
    if len(hit) == 1:
        pairs.append((sid, hit[0]))
        how[method] = how.get(method, 0) + 1
    elif len(hit) > 1:
        say(f"SAMPLES: {sid} matches {len(hit)} columns in Juhi's file: {hit[:3]} - skipped")
unmatched = len(meta) - len(pairs)
say(f"SAMPLES: matched {len(pairs)} of {len(meta)} of my samples | by: {how} | unmatched: {unmatched}")
if not pairs:
    raise SystemExit("No samples could be matched. Send Claude the output above (column names).")

# ---------- compare values ----------
a = mine.loc[common, [p[0] for p in pairs]].to_numpy(dtype="float64")
b = j.loc[common, [p[1] for p in pairs]].to_numpy(dtype="float64")
diff = a != b
n_bad_cells = int(diff.sum())
say(f"VALUES: compared {a.shape[0]} genes x {a.shape[1]} samples = {a.size:,} cells")
say(f"VALUES: identical cells: {a.size - n_bad_cells:,} | different cells: {n_bad_cells:,}")
if n_bad_cells:
    per_sample = diff.sum(axis=0)
    bad = np.argsort(-per_sample)[:10]
    say("VALUES: samples with most differences (my Sample_ID | Juhi's column | n genes differ):")
    for k in bad:
        if per_sample[k]:
            say(f"   {pairs[k][0]} | {pairs[k][1]} | {int(per_sample[k])}")
    say(f"VALUES: max absolute difference = {np.nanmax(np.abs(a - b)):.0f}")
say("RESULT:", "PASS - my matrix is identical to Juhi's for all matched samples"
    if n_bad_cells == 0 and unmatched == 0 and len(common) == mine.shape[0]
    else "CHECK - see lines above")
Path("Srishti_vs_Juhi_comparison.txt").write_text("\n".join(log))
print("\nSaved: Srishti_vs_Juhi_comparison.txt")
