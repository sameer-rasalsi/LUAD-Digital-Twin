"""
Assemble the RNA hand-off package (Master SOP section 14 / guidance doc section 14).

Run from the 'Luad phase II' folder AFTER the primary DESeq2 run:
    python3 make_handoff.py

Creates / fills TCGA_LUAD_PhaseII/06_final_handoff/ with:
    FINAL_RNA_Count_Matrix.tsv, FINAL_RNA_Normalized_or_VST_Matrix.tsv, FINAL_RNA_Sample_Metadata.tsv,
    FINAL_RNA_Case_Metadata.tsv (built here), DESeq2_All_Results.csv, DESeq2_Significant_DEGs.csv,
    PCA.png, Volcano_Plot.png, Top_DEG_Heatmap.png, sessionInfo.txt, README_RNA_DESeq2.txt (built here)
plus extras: up/down gene lists, distance heatmap, QC library sizes, selection log, exclusion record.
Files are COPIED; the originals are not touched. The paired (secondary) results are copied into a subfolder if present.
"""
import shutil
import sys
from pathlib import Path

import pandas as pd

root = Path(".")
out = root / "TCGA_LUAD_PhaseII" / "06_final_handoff"
out.mkdir(parents=True, exist_ok=True)
prim = root / "DESeq2_Primary"
pair = root / "DESeq2_Paired_Secondary"
missing = []


def cp(src, dst_name=None, folder=out):
    src = Path(src)
    if src.exists():
        shutil.copy(src, folder / (dst_name or src.name))
    else:
        missing.append(str(src))


# ---- core hand-off files ----
cp(root / "FINAL_RNA_Count_Matrix.tsv")
cp(prim / "FINAL_RNA_Normalized_or_VST_Matrix.tsv")
cp(root / "FINAL_RNA_Sample_Metadata.tsv")
for f in ["DESeq2_All_Results.csv", "DESeq2_Significant_DEGs.csv", "PCA.png", "Volcano_Plot.png",
          "Top_DEG_Heatmap.png", "sessionInfo.txt", "UPregulated_Genes.csv", "DOWNregulated_Genes.csv",
          "Sample_Distance_Heatmap.png", "QC_Library_Sizes.csv", "QC_Library_Size_Boxplot.png", "RNA_Run_Log.txt"]:
    cp(prim / f)
cp(root / "Sample_Selection_Log.csv")
cp(root / "Sample_Selection_Summary.txt")
cp(root / "Sample_Exclusion_Record_Srishti.docx")

# ---- case-level metadata ----
sm = pd.read_csv(root / "FINAL_RNA_Sample_Metadata.tsv", sep="\t", dtype=str)
g = sm.groupby("Case_ID")
cm = pd.DataFrame({
    "Case_ID": list(g.groups.keys()),
    "N_Samples": g.size().values,
    "Has_Tumor": g["Group"].apply(lambda s: "Tumor" in set(s)).values,
    "Has_Normal": g["Group"].apply(lambda s: "Normal" in set(s)).values,
    "Tumor_Sample_ID": g.apply(lambda d: ";".join(d.loc[d.Group == "Tumor", "Sample_ID"])).values,
    "Normal_Sample_ID": g.apply(lambda d: ";".join(d.loc[d.Group == "Normal", "Sample_ID"])).values,
    "Student": g["Student"].first().values,
})
cm["Paired_Tumor_Normal"] = cm.Has_Tumor & cm.Has_Normal
cm.to_csv(out / "FINAL_RNA_Case_Metadata.tsv", sep="\t", index=False)

# ---- paired (secondary) results, if present ----
if pair.exists():
    sub = out / "secondary_paired_analysis"
    sub.mkdir(exist_ok=True)
    for f in pair.iterdir():
        if f.name in ("dds.rds", "Filtered_Count_Matrix.tsv", "Normalized_Counts.csv"):
            continue
        shutil.copy(f, sub / f.name)

# ---- README ----
def rd(p):
    p = Path(p)
    return p.read_text().strip() if p.exists() else "(file not found: %s)" % p

n_t, n_n = int((sm.Group == "Tumor").sum()), int((sm.Group == "Normal").sum())
readme = f"""README_RNA_DESeq2.txt  -  TCGA-LUAD RNA-seq -> DESeq2 hand-off
Prepared by: Srishti Dhiman (RNA processing, with Juhi Pragna Manepalli)

1. SOURCE
- Project: TCGA-LUAD (GDC). Data category: Transcriptome Profiling; type: Gene Expression Quantification;
  strategy: RNA-Seq; workflow: STAR - Counts (601 file records, 518 cases).
- Gene IDs: Ensembl IDs WITH version suffix (e.g. ENSG00000000003.15).
- Count field used: 'unstranded' (raw integer counts). TPM/FPKM columns were NOT used.
- Raw files were not modified. Identifiers kept separate: GDC File UUID / TCGA Sample ID / TCGA Case ID.

2. SAMPLE SELECTION (per coordinator instructions, 13 Oct 2026)
- Primary comparison: Primary Tumor vs Solid Tissue Normal. Recurrent Tumor excluded (documented).
- One representative file per patient per sample type; repeats resolved by largest library size
  (tie-break: lowest sample barcode, then lowest file UUID). Counts never summed.
- Final: {len(sm)} samples ({n_t} Tumor, {n_n} Normal) from {sm.Case_ID.nunique()} patients;
  {int(cm.Paired_Tumor_Normal.sum())} patients have both a tumor and a normal sample.
- Every file and decision is in Sample_Selection_Log.csv; excluded files are listed in Sample_Exclusion_Record_Srishti.docx.

3. DESeq2 ANALYSIS (primary)
- Design ~ Group; contrast Tumor vs Normal; log2FC = log2(Tumor/Normal) (positive = higher in Tumor).
- Low-count filter: rowSums(counts >= 10) >= 10.  Significance: FDR (padj) < 0.05 and |log2FC| >= 1.
- No clinical covariates in the primary model.
- Script: TCGA_LUAD_RNA_MASTER_DESeq2.R (run as 'primary'); package versions in sessionInfo.txt.
- Normalized/VST matrix: variance-stabilizing transformation (vst, blind = TRUE) for exploratory QC and integration.

4. FILES IN THIS FOLDER
- FINAL_RNA_Count_Matrix.tsv            genes x samples raw integer counts (columns = TCGA Sample ID)
- FINAL_RNA_Normalized_or_VST_Matrix.tsv genes (after low-count filter) x samples, VST values
- FINAL_RNA_Sample_Metadata.tsv         one row per sample (Sample_ID, Case_ID, Sample_Type, Group, GDC_File_UUID, Student)
- FINAL_RNA_Case_Metadata.tsv           one row per patient (sample counts, tumor/normal availability, pairing)
- DESeq2_All_Results.csv / DESeq2_Significant_DEGs.csv / UPregulated_Genes.csv / DOWNregulated_Genes.csv
- PCA.png, Sample_Distance_Heatmap.png, Volcano_Plot.png, Top_DEG_Heatmap.png, QC_Library_Size* files
- sessionInfo.txt, RNA_Run_Log.txt, Sample_Selection_Log.csv, Sample_Selection_Summary.txt
- secondary_paired_analysis/ (if present): paired model ~ Case_ID + Group on patients with both samples

5. KNOWN LIMITATIONS
- Unequal groups ({n_t} tumor vs {n_n} normal) in the primary unpaired model; the paired analysis is a secondary check.
- Repeats were resolved by library size, a QC-based rule; alternative rules could change which file represents a patient.
- No clinical covariates were modelled; final design remains subject to coordinator approval.
- The handoff to Harsh should follow review of the cohort/sample mapping by the coordinator.

6. RUN LOG (primary)
{rd(prim / 'RNA_Run_Log.txt')}

7. SELECTION SUMMARY
{rd(root / 'Sample_Selection_Summary.txt')}
"""
(out / "README_RNA_DESeq2.txt").write_text(readme)
print("Hand-off folder:", out)
print("Files:", len(list(out.iterdir())))
if missing:
    print("Not found (skipped):")
    for m in missing:
        print("  ", m)
