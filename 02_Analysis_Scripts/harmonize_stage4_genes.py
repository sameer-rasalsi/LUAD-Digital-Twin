import os
import re
import glob
import json
import urllib.request
import pandas as pd
import numpy as np

PROJECT_ROOT = r"D:\DigitalTwin_LUAD_Project"
TCGA_PATH = r"D:\DigitalTwin_LUAD_Project\LUAD-Digital-Twin_Upload\01_Data_Processed\HARMONIZED_multiomics_complete.tsv"
PROC_DIR = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\03_processed_matrices"
QC_OUT = r"D:\DigitalTwin_LUAD_Project\07_Phase3_Pharmacogenomics\05_qc_and_docs\Stage4_Gene_Harmonization_QC.txt"

HGNC_ALIAS_MAP = {
    "MLL": "KMT2A", "MLL2": "KMT2D", "MLL3": "KMT2C", "MLL4": "KMT2B",
    "PARK2": "PRKN", "FAM123B": "AMER1", "FAM46C": "TENT5C", "HIST1H3B": "H3C2",
    "HIST1H3C": "H3C3", "HIST1H1E": "H1-4", "HIST1H2BC": "H2BC4",
    "WHSC1": "NSD2", "WHSC1L1": "NSD3", "SETD8": "KMT5A", "SUV420H1": "KMT5B",
    "C10orf54": "VSIR", "KIAA1429": "VIRMA", "H3F3A": "H3-3A", "H3F3B": "H3-3B",
    "SEPT1": "SEPTIN1", "SEPT2": "SEPTIN2", "SEPT4": "SEPTIN4", "SEPT7": "SEPTIN7",
    "SEPT9": "SEPTIN9", "MARCH1": "MARCHF1", "MARCH7": "MARCHF7", "DEC1": "BHLHE40",
    "LPHN1": "ADGRL1", "LPHN2": "ADGRL2", "LPHN3": "ADGRL3", "BAI3": "ADGRB3",
    "GPR124": "ADGRA2", "GPR56": "ADGRG1", "CD97": "ADGRE5", "EMR2": "ADGRE2",
    "KIAA1109": "BLTP1", "FAM175A": "ABRAXAS1", "BRE": "BABAM2", "C19orf40": "FAAP24",
    "ADC": "AZIN2", "AGXT2L1": "ETNPPL", "C1orf112": "FIRRM", "TCEB1": "ELOC",
}

def normalize_symbol(sym):
    s = str(sym).strip()
    return HGNC_ALIAS_MAP.get(s, s)

def collapse_duplicate_cols(df, agg="mean"):
    if not df.columns.duplicated().any():
        return df
    if agg == "max":
        return df.T.groupby(level=0).max().T
    return df.T.groupby(level=0).mean().T

def build_ensembl_to_hgnc_map(ensg_ids):
    mapping = {}
    clean_targets = {e.split(".")[0]: e for e in ensg_ids}

    # 1. Scan local Phase I/II TSV files (e.g. CNV or RNA raw files with gene_id + gene_name)
    for pattern in ["**/*.tsv", "**/*.csv"]:
        for fpath in glob.glob(os.path.join(PROJECT_ROOT, pattern), recursive=True):
            if "07_Phase3_Pharmacogenomics" in fpath:
                continue
            try:
                head = pd.read_csv(fpath, sep=None, engine="python", nrows=5)
                if "gene_id" in head.columns and "gene_name" in head.columns:
                    sub = pd.read_csv(fpath, sep=None, engine="python", usecols=["gene_id", "gene_name"]).dropna()
                    for gid, gname in zip(sub["gene_id"], sub["gene_name"]):
                        base = str(gid).split(".")[0].strip()
                        if base in clean_targets and base not in mapping:
                            mapping[base] = normalize_symbol(gname)
            except Exception:
                continue
            if len(mapping) == len(clean_targets):
                break

    # 2. Query MyGene.info batch API for any remaining unmapped Ensembl IDs
    missing = [b for b in clean_targets if b not in mapping]
    if missing:
        try:
            url = "https://mygene.info/v3/gene"
            payload = json.dumps({"ids": missing, "fields": "symbol"}).encode("utf-8")
            req = urllib.request.Request(url, data=payload, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                results = json.loads(resp.read().decode("utf-8"))
            for item in results:
                q = item.get("query")
                sym = item.get("symbol")
                if q and sym and q not in mapping:
                    mapping[q] = normalize_symbol(sym)
        except Exception as e:
            print(f"Warning: MyGene.info lookup fallback issue: {e}")

    return mapping

# 1. Load TCGA-LUAD Harmonized Matrix
tcga_df = pd.read_csv(TCGA_PATH, sep="\t").set_index("Case_ID")

tcga_rna_cols = [c for c in tcga_df.columns if c.startswith("RNA_VST__")]
raw_rna_ids = [c.replace("RNA_VST__", "", 1) for c in tcga_rna_cols]

# Check if TCGA RNA IDs are Ensembl IDs (ENSG...) and map to HGNC symbols
is_ensembl = sum(str(x).startswith("ENSG") for x in raw_rna_ids) > 0
ensg_map = build_ensembl_to_hgnc_map(raw_rna_ids) if is_ensembl else {}

mapped_symbols = []
unmapped_count = 0
for rid in raw_rna_ids:
    base = str(rid).split(".")[0].strip()
    if is_ensembl and base in ensg_map:
        mapped_symbols.append(ensg_map[base])
    elif not is_ensembl:
        mapped_symbols.append(normalize_symbol(rid))
    else:
        mapped_symbols.append(f"UNMAPPED_{base}")
        unmapped_count += 1

tcga_rna = tcga_df[tcga_rna_cols].copy()
tcga_rna.columns = mapped_symbols
tcga_rna = tcga_rna[[c for c in tcga_rna.columns if not c.startswith("UNMAPPED_")]]
tcga_rna = collapse_duplicate_cols(tcga_rna, agg="mean")

tcga_mut_cols = [c for c in tcga_df.columns if c.startswith("MUT__") and c != "MUT__total_nonsilent_mutations"]
tcga_mut = tcga_df[tcga_mut_cols].copy()
tcga_mut.columns = [normalize_symbol(c.replace("MUT__", "", 1)) for c in tcga_mut.columns]
tcga_mut = collapse_duplicate_cols(tcga_mut, agg="max").astype(int)

# 2. Load DepMap LUAD Matrices
dep_rna = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_RNA_log2TPM.tsv"), sep="\t", index_col=0)
dep_rna.columns = [normalize_symbol(c) for c in dep_rna.columns]
dep_rna = collapse_duplicate_cols(dep_rna, agg="mean")

dep_cnv = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_CNV_WGS_gene.tsv"), sep="\t", index_col=0)
dep_cnv.columns = [normalize_symbol(c) for c in dep_cnv.columns]
dep_cnv = collapse_duplicate_cols(dep_cnv, agg="mean")

dep_mut = pd.read_csv(os.path.join(PROC_DIR, "DepMap_LUAD_MUT_binary.tsv"), sep="\t", index_col=0)
dep_mut_genes = [c for c in dep_mut.columns if c != "total_nonsilent_mutations"]
dep_mut = dep_mut[dep_mut_genes].copy()
dep_mut.columns = [normalize_symbol(c) for c in dep_mut.columns]
dep_mut = collapse_duplicate_cols(dep_mut, agg="max").astype(int)

# 3. Compute Cross-Domain Gene Intersections
common_rna_genes = sorted(set(tcga_rna.columns) & set(dep_rna.columns))
common_mut_genes = sorted(set(tcga_mut.columns) & set(dep_mut.columns))
common_all_depmap_genes = sorted(set(common_rna_genes) & set(dep_cnv.columns))

# Save gene mapping dictionary (including Ensembl -> HGNC lookup)
ensg_lookup_df = pd.DataFrame([
    {"TCGA_Raw_ID": rid, "Ensembl_Base": rid.split(".")[0], "HGNC_Symbol": ensg_map.get(rid.split(".")[0], "")}
    for rid in raw_rna_ids
])
ensg_lookup_df.to_csv(os.path.join(PROC_DIR, "tcga_ensembl_to_hgnc_map.tsv"), sep="\t", index=False)

all_unique_genes = sorted(set(tcga_rna.columns) | set(tcga_mut.columns) | set(dep_rna.columns) | set(dep_mut.columns))
mapping_df = pd.DataFrame({
    "HGNC_Symbol": all_unique_genes,
    "In_TCGA_RNA": [g in tcga_rna.columns for g in all_unique_genes],
    "In_DepMap_RNA": [g in dep_rna.columns for g in all_unique_genes],
    "Common_RNA_Space": [g in common_rna_genes for g in all_unique_genes],
    "In_TCGA_MUT": [g in tcga_mut.columns for g in all_unique_genes],
    "In_DepMap_MUT": [g in dep_mut.columns for g in all_unique_genes],
    "Common_MUT_Space": [g in common_mut_genes for g in all_unique_genes],
    "In_DepMap_CNV": [g in dep_cnv.columns for g in all_unique_genes],
})
mapping_df.to_csv(os.path.join(PROC_DIR, "common_gene_mapping.tsv"), sep="\t", index=False)

# 4. Align Matrices to Common Gene Space & Apply Gene-Wise Z-Score Standardization
tcga_rna_aligned = tcga_rna[common_rna_genes].add_prefix("RNA__")
dep_rna_aligned = dep_rna[common_rna_genes].add_prefix("RNA__")

def zscore_cols(df):
    std = df.std(axis=0, ddof=0).replace(0, np.nan)
    return ((df - df.mean(axis=0)) / std).fillna(0.0)

tcga_rna_z = zscore_cols(tcga_rna_aligned)
dep_rna_z = zscore_cols(dep_rna_aligned)

tcga_mut_aligned = tcga_mut[common_mut_genes].add_prefix("MUT__")
dep_mut_aligned = dep_mut[common_mut_genes].add_prefix("MUT__")
dep_cnv_aligned = dep_cnv[common_all_depmap_genes].add_prefix("CNV__")

tcga_rna_aligned.to_csv(os.path.join(PROC_DIR, "TCGA_LUAD_RNA_common_native.tsv"), sep="\t")
dep_rna_aligned.to_csv(os.path.join(PROC_DIR, "DepMap_LUAD_RNA_common_native.tsv"), sep="\t")
tcga_rna_z.to_csv(os.path.join(PROC_DIR, "TCGA_LUAD_RNA_common_zscore.tsv"), sep="\t")
dep_rna_z.to_csv(os.path.join(PROC_DIR, "DepMap_LUAD_RNA_common_zscore.tsv"), sep="\t")
tcga_mut_aligned.to_csv(os.path.join(PROC_DIR, "TCGA_LUAD_MUT_common.tsv"), sep="\t")
dep_mut_aligned.to_csv(os.path.join(PROC_DIR, "DepMap_LUAD_MUT_common.tsv"), sep="\t")
dep_cnv_aligned.to_csv(os.path.join(PROC_DIR, "DepMap_LUAD_CNV_common_RNAgenes.tsv"), sep="\t")

# 5. Write Stage 4 QC Report
qc_lines = [
    "=== STAGE 4: GENE IDENTIFIER HARMONIZATION & CROSS-DOMAIN ALIGNMENT QC ===",
    f"TCGA Ensembl IDs Mapped to HGNC:   {len(raw_rna_ids) - unmapped_count} / {len(raw_rna_ids)} (Unmapped: {unmapped_count})",
    f"TCGA-LUAD RNA genes (post-HGNC):   {tcga_rna.shape[1]}",
    f"DepMap-LUAD RNA genes (post-HGNC): {dep_rna.shape[1]}",
    f"Common RNA Gene Intersection:      {len(common_rna_genes)} / {tcga_rna.shape[1]} TCGA genes ({100*len(common_rna_genes)/max(1, tcga_rna.shape[1]):.1f}%)",
    "",
    f"TCGA-LUAD MUT genes (post-HGNC):   {tcga_mut.shape[1]}",
    f"DepMap-LUAD MUT genes (post-HGNC): {dep_mut.shape[1]}",
    f"Common MUT Gene Intersection:      {len(common_mut_genes)} / {tcga_mut.shape[1]} TCGA genes ({100*len(common_mut_genes)/max(1, tcga_mut.shape[1]):.1f}%)",
    "",
    f"DepMap CNV genes overlapping Common RNA Space: {len(common_all_depmap_genes)}",
    f"Z-Score Verification (TCGA mean={tcga_rna_z.values.mean():.4f}, std={tcga_rna_z.values.std():.4f})",
    f"Z-Score Verification (DepMap mean={dep_rna_z.values.mean():.4f}, std={dep_rna_z.values.std():.4f})",
]

report = "\n".join(qc_lines)
print(report)
with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write(report + "\n")
print(f"\nSaved Stage 4 QC report to: {QC_OUT}")