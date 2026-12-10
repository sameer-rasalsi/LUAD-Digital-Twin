from pathlib import Path
import pandas as pd

BASE_DIR = Path(r"D:\DigitalTwin_LUAD_Project\01_TCGA_LUAD")
RNA_HANDOFF_DIR = (
    BASE_DIR / "RNAseq" / "06_final_handoff-20261125T090552Z-1-001"
)
CLIN_DIR = BASE_DIR / "Clinical"
CNV_FILE = BASE_DIR / "CNV" / "CNV_features.tsv"
MUT_FILE = BASE_DIR / "Mutation" / "MUTATION_features.tsv"

CASE_META_FILE = RNA_HANDOFF_DIR / "FINAL_RNA_Case_Metadata.tsv"
SAMPLE_META_FILE = RNA_HANDOFF_DIR / "FINAL_RNA_Sample_Metadata.tsv"
VST_MATRIX_FILE = RNA_HANDOFF_DIR / "FINAL_RNA_Normalized_or_VST_Matrix.tsv"

CLIN_CANDIDATES = [
    CLIN_DIR / "clinical_analysis.csv",
    CLIN_DIR / "clinical_maste.csv",
    CLIN_DIR / "clinical_master.csv",
]
CLIN_INPUT = next((p for p in CLIN_CANDIDATES if p.exists()), None)

OUT_CLIN = CLIN_DIR / "CLINICAL_features.tsv"
OUT_RNA_TUMOR = BASE_DIR / "RNAseq" / "RNA_VST_tumor_517.tsv"
OUT_MASTER = BASE_DIR / "master_patient_index_final.tsv"
OUT_HARMONIZED = BASE_DIR / "HARMONIZED_multiomics_complete.tsv"
OUT_QC = BASE_DIR / "modality_overlap_qc.txt"

TOP_N_RNA_GENES = 1000


def clean_case_id(val):
  if pd.isna(val):
    return None
  s = str(val).strip().split(",")[0].strip()
  if s.startswith("TCGA-"):
    parts = s.split("-")
    return "-".join(parts[:3]) if len(parts) >= 3 else s
  return None


# 1. Load RNA metadata & filter strictly to Tumor samples (517 patients, 1 per patient)
df_case_meta = pd.read_csv(CASE_META_FILE, sep="\t", low_memory=False)
df_samp_meta = pd.read_csv(SAMPLE_META_FILE, sep="\t", low_memory=False)
df_case_meta.columns = [str(c).strip() for c in df_case_meta.columns]
df_samp_meta.columns = [str(c).strip() for c in df_samp_meta.columns]

df_case_meta["Case_ID"] = df_case_meta["Case_ID"].apply(clean_case_id)
df_samp_meta["Case_ID"] = df_samp_meta["Case_ID"].apply(clean_case_id)
df_samp_meta["Sample_ID"] = df_samp_meta["Sample_ID"].astype(str).str.strip()
df_samp_meta["Group"] = df_samp_meta["Group"].astype(str).str.strip()

tumor_meta = df_samp_meta[
    df_samp_meta["Group"]
    .str.lower()
    .isin({"tumor", "primary_tumor", "primary tumor"})
].copy()
tumor_meta = tumor_meta.drop_duplicates(subset=["Case_ID"])

# 2. Load VST matrix (Sample_ID columns) -> Case_ID rows
df_vst = pd.read_csv(VST_MATRIX_FILE, sep="\t", index_col=0, low_memory=False)
df_vst.columns = [str(c).strip() for c in df_vst.columns]

valid_samples = [s for s in tumor_meta["Sample_ID"] if s in df_vst.columns]
sample_to_case = dict(zip(tumor_meta["Sample_ID"], tumor_meta["Case_ID"]))

df_rna_patient = df_vst[valid_samples].copy()
df_rna_patient.columns = [sample_to_case[s] for s in valid_samples]
df_rna_patient = df_rna_patient.T
df_rna_patient.index.name = "Case_ID"
df_rna_patient = df_rna_patient[~df_rna_patient.index.duplicated(keep="first")]

gene_vars = df_rna_patient.var(axis=0).sort_values(ascending=False)
df_rna_top = df_rna_patient[gene_vars.head(TOP_N_RNA_GENES).index.tolist()].copy()
df_rna_top.to_csv(OUT_RNA_TUMOR, sep="\t")
print(f"Saved {OUT_RNA_TUMOR} -> shape {df_rna_top.shape}")

# 3. Build clean CLINICAL_features.tsv
df_clin_clean = None
if CLIN_INPUT is not None:
  df_clin_raw = pd.read_csv(CLIN_INPUT, low_memory=False)
  df_clin_raw.columns = [str(c).strip() for c in df_clin_raw.columns]
  c_col = next(
      (
          c
          for c in ["cases.submitter_id", "Case_ID", "case_id"]
          if c in df_clin_raw.columns
      ),
      df_clin_raw.columns[0],
  )
  df_clin_raw["Case_ID"] = df_clin_raw[c_col].apply(clean_case_id)
  df_clin_clean = (
      df_clin_raw.dropna(subset=["Case_ID"])
      .drop_duplicates(subset=["Case_ID"])
      .set_index("Case_ID")
  )
  if c_col in df_clin_clean.columns:
    df_clin_clean = df_clin_clean.drop(columns=[c_col])
  df_clin_clean.index.name = "Case_ID"
  df_clin_clean.to_csv(OUT_CLIN, sep="\t")
  print(f"Saved {OUT_CLIN} -> shape {df_clin_clean.shape}")

# 4. Load CNV & Mutation matrices and build Master Patient Index
df_cnv = pd.read_csv(CNV_FILE, sep="\t", low_memory=False)
df_cnv["Case_ID"] = df_cnv["Case_ID"].apply(clean_case_id)
df_cnv = (
    df_cnv.dropna(subset=["Case_ID"])
    .drop_duplicates(subset=["Case_ID"])
    .set_index("Case_ID")
)

df_mut = pd.read_csv(MUT_FILE, sep="\t", low_memory=False)
df_mut["Case_ID"] = df_mut["Case_ID"].apply(clean_case_id)
df_mut = (
    df_mut.dropna(subset=["Case_ID"])
    .drop_duplicates(subset=["Case_ID"])
    .set_index("Case_ID")
)

cnv_c = set(df_cnv.index)
mut_c = set(df_mut.index)
rna_any_c = set(df_case_meta["Case_ID"].dropna())
rna_tumor_c = set(df_rna_top.index)
clin_c = set(df_clin_clean.index) if df_clin_clean is not None else set()

all_c = sorted(cnv_c | mut_c | rna_any_c | clin_c)
master = pd.DataFrame({
    "Case_ID": all_c,
    "has_CNV": [int(c in cnv_c) for c in all_c],
    "has_Mutation": [int(c in mut_c) for c in all_c],
    "has_RNA_any": [int(c in rna_any_c) for c in all_c],
    "has_RNA_Tumor": [int(c in rna_tumor_c) for c in all_c],
    "has_Clinical": [int(c in clin_c) for c in all_c],
})
master["num_modalities_tumor_4"] = master[
    ["has_CNV", "has_Mutation", "has_RNA_Tumor", "has_Clinical"]
].sum(axis=1)
master["complete_4_omics_tumor"] = (master["num_modalities_tumor_4"] == 4).astype(
    int
)
master.to_csv(OUT_MASTER, sep="\t", index=False)

# 5. Merge complete 4-omics cohort (Tumor RNA-seq)
complete_cases = master.loc[
    master["complete_4_omics_tumor"] == 1, "Case_ID"
].tolist()
parts = []
if df_clin_clean is not None:
  parts.append(df_clin_clean.reindex(complete_cases).add_prefix("CLIN__"))
parts.append(df_cnv.reindex(complete_cases).add_prefix("CNV__"))
parts.append(df_mut.reindex(complete_cases).add_prefix("MUT__"))
parts.append(df_rna_top.reindex(complete_cases).add_prefix("RNA_VST__"))

harmonized = pd.concat(parts, axis=1)
harmonized.index.name = "Case_ID"
harmonized.to_csv(OUT_HARMONIZED, sep="\t")
print(f"Saved {OUT_HARMONIZED} -> shape {harmonized.shape}")

qc_report = "\n".join([
    "TCGA-LUAD Final 4-Modality QC & Tumor-Only Integration Summary",
    "=" * 62,
    f"Total union Case_IDs:              {len(all_c)}",
    f"CNV cases:                         {len(cnv_c)}",
    f"Mutation cases:                    {len(mut_c)}",
    f"RNA-seq cases (all):               {len(rna_any_c)}",
    f"RNA-seq cases (Group=Tumor):       {len(rna_tumor_c)}",
    f"Clinical cases:                    {len(clin_c)}",
    f"Complete all 4 modalities (Tumor): {len(complete_cases)}",
    f"Harmonized matrix shape:           {harmonized.shape}",
])
OUT_QC.write_text(qc_report, encoding="utf-8")
print("\n" + qc_report)