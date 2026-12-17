import os
import re
import pandas as pd
import numpy as np

RAW_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\01_raw_depmap"
OUT_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
QC_OUT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage2_DepMap_LUAD_QC.txt"

os.makedirs(OUT_DIR, exist_ok=True)
qc_lines = ["=== STAGE 2: DEPMAP / CCLE LUAD CELL-LINE EXTRACTION QC ==="]

# 1. Filter Model.csv to Lung Adenocarcinoma (LUAD)
model_df = pd.read_csv(os.path.join(RAW_DIR, "Model.csv"), low_memory=False)
oncotree_code = model_df["OncotreeCode"].fillna("").str.upper()
oncotree_sub = model_df["OncotreeSubtype"].fillna("").str.lower()
oncotree_prim = model_df["OncotreePrimaryDisease"].fillna("").str.lower()

luad_models = model_df[
    (oncotree_code == "LUAD")
    | (oncotree_sub.str.contains("lung adenocarcinoma"))
    | (oncotree_prim.str.contains("lung adenocarcinoma"))
].copy()

luad_ids = set(luad_models["ModelID"].dropna().unique())
qc_lines.append(f"Total DepMap models: {len(model_df)} | Filtered LUAD cell lines: {len(luad_ids)}")

keep_meta_cols = [
    c for c in [
        "ModelID", "PatientID", "CellLineName", "StrippedCellLineName",
        "CCLEName", "DepmapModelType", "OncotreeLineage",
        "OncotreePrimaryDisease", "OncotreeSubtype", "OncotreeCode",
        "Sex", "Age", "PrimaryOrMetastasis", "SampleCollectionSite",
        "COSMICID", "SangerModelID", "WTSIMasterCellID", "RRID"
    ] if c in luad_models.columns
]
luad_meta = luad_models[keep_meta_cols].sort_values("ModelID")
luad_meta.to_csv(os.path.join(OUT_DIR, "DepMap_LUAD_cell_metadata.tsv"), sep="\t", index=False)

def clean_gene_col(col_name):
    return re.sub(r"\s*\(\d+\)$", "", str(col_name)).strip()

def load_matrix_indexed_by_model(filepath, target_ids):
    df = pd.read_csv(filepath, low_memory=False)
    if "ModelID" in df.columns:
        df = df[df["ModelID"].isin(target_ids)].copy()
        non_gene_cols = [c for c in ["SequencingID", "IsDefaultEntryForModel", "ModelConditionID"] if c in df.columns]
        if "IsDefaultEntryForModel" in df.columns:
            default_sub = df[df["IsDefaultEntryForModel"].astype(str).str.lower().isin(["yes", "true", "1"])]
            if not default_sub.empty:
                df = default_sub
        df = df.drop(columns=non_gene_cols, errors="ignore")
        df = df.groupby("ModelID").mean(numeric_only=True)
    else:
        first_col = df.columns[0]
        df = df[df[first_col].isin(target_ids)].set_index(first_col)
        df = df.select_dtypes(include=[np.number])

    df.columns = [clean_gene_col(c) for c in df.columns]
    # Deduplicate duplicate gene column names safely for pandas 3.x
    if df.columns.duplicated().any():
        df = df.T.groupby(level=0).mean().T
    df.index.name = "ModelID"
    return df.sort_index()

# 2. Extract RNA-seq Expression (OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv)
expr_path = os.path.join(RAW_DIR, "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv")
expr_luad = load_matrix_indexed_by_model(expr_path, luad_ids)
expr_luad.to_csv(os.path.join(OUT_DIR, "DepMap_LUAD_RNA_log2TPM.tsv"), sep="\t")
qc_lines.append(f"RNA Expression LUAD Matrix: {expr_luad.shape[0]} cell lines x {expr_luad.shape[1]} genes")

# 3. Extract Gene-Level WGS CNV (OmicsCNGeneWGS.csv)
cnv_path = os.path.join(RAW_DIR, "OmicsCNGeneWGS.csv")
cnv_luad = load_matrix_indexed_by_model(cnv_path, luad_ids)
cnv_luad.to_csv(os.path.join(OUT_DIR, "DepMap_LUAD_CNV_WGS_gene.tsv"), sep="\t")
qc_lines.append(f"WGS Gene-Level CNV Matrix:  {cnv_luad.shape[0]} cell lines x {cnv_luad.shape[1]} genes")

# 4. Extract Somatic Mutations (OmicsSomaticMutations.csv - chunked for low RAM)
mut_path = os.path.join(RAW_DIR, "OmicsSomaticMutations.csv")
mut_pairs = []
models_seen_in_mut = set()
silent_classes = {"Silent", "Intron", "IGR", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA"}

for chunk in pd.read_csv(mut_path, chunksize=100000, low_memory=False):
    id_col = "ModelID" if "ModelID" in chunk.columns else "DepMap_ID"
    gene_col = "HugoSymbol" if "HugoSymbol" in chunk.columns else "Hugo_Symbol"
    var_col = "VariantInfo" if "VariantInfo" in chunk.columns else "Variant_Classification"

    sub = chunk[chunk[id_col].isin(luad_ids)].copy()
    models_seen_in_mut.update(sub[id_col].dropna().unique())
    if var_col in sub.columns:
        sub = sub[~sub[var_col].isin(silent_classes)]
    sub = sub[[id_col, gene_col]].dropna().drop_duplicates()
    sub.columns = ["ModelID", "Gene"]
    mut_pairs.append(sub)

mut_all = pd.concat(mut_pairs, ignore_index=True).drop_duplicates()
mut_all["val"] = 1
mut_mat = mut_all.pivot(index="ModelID", columns="Gene", values="val").fillna(0).astype(int)
mut_mat = mut_mat.reindex(sorted(models_seen_in_mut), fill_value=0)
mut_mat.insert(0, "total_nonsilent_mutations", mut_mat.sum(axis=1))
mut_mat.index.name = "ModelID"
mut_mat.to_csv(os.path.join(OUT_DIR, "DepMap_LUAD_MUT_binary.tsv"), sep="\t")
qc_lines.append(f"Somatic Mutation Matrix:    {mut_mat.shape[0]} cell lines x {mut_mat.shape[1]} features")

# 5. Overlap across all 3 DepMap omics modalities
overlap_3 = sorted(set(expr_luad.index) & set(cnv_luad.index) & set(mut_mat.index))
qc_lines.append(f"LUAD Cell Lines with ALL 3 Omics (RNA + WGS CNV + MUT): {len(overlap_3)}")

report = "\n".join(qc_lines)
print(report)
with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write(report + "\n")
print(f"\nSaved Stage 2 QC report to: {QC_OUT}")