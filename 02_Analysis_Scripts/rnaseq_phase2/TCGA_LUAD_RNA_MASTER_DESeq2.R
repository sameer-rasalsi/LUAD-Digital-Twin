# =====================================================================
# TCGA-LUAD RNA-seq -> DESeq2  (standardized script)
# Decisions follow Mandakini's email of 13 Oct 2026:
#   primary comparison : Primary Tumor vs Solid Tissue Normal  (Tumor vs Normal)
#   primary design     : ~ Group
#   secondary (paired) : ~ Case_ID + Group  (matched tumor-normal patients only)
#   low-count filter   : rowSums(counts >= 10) >= 10
#   significance       : FDR (padj) < 0.05 and |log2FC| >= 1
#   log2FC direction   : log2(Tumor / Normal)  -> positive = higher in Tumor
#
# Run from the 'Luad phase II' folder:
#   Rscript TCGA_LUAD_RNA_MASTER_DESeq2.R primary
#   Rscript TCGA_LUAD_RNA_MASTER_DESeq2.R paired
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "primary"
stopifnot(mode %in% c("primary", "paired"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

# ---------------- PARAMETERS (change only with coordinator approval) ----------------
count_file <- "FINAL_RNA_Count_Matrix.tsv"
meta_file  <- "FINAL_RNA_Sample_Metadata.tsv"
annot_file <- "extracted_STAR_gene_counts.tsv"   # only used to add gene_name / gene_type
min_count  <- 10
min_samples <- 10
padj_cut   <- 0.05
lfc_cut    <- 1
n_top_heat <- 50
out_dir    <- if (mode == "primary") "DESeq2_Primary" else "DESeq2_Paired_Secondary"
design_txt <- if (mode == "primary") "~ Group" else "~ Case_ID + Group"
# -----------------------------------------------------------------------------------

dir.create(out_dir, showWarnings = FALSE)
log_lines <- character(0)
logf <- function(...) {
  s <- paste0(...)
  cat(s, "\n")
  log_lines <<- c(log_lines, s)
}
op <- function(f) file.path(out_dir, f)

logf("RNA_Run_Log | mode = ", mode, " | date = ", format(Sys.time(), "%Y-%m-%d %H:%M"))
logf("Design: ", design_txt, " | contrast: Group, Tumor vs Normal (log2FC = log2(Tumor/Normal))")
logf("Filter: rowSums(counts >= ", min_count, ") >= ", min_samples,
     " | significance: padj < ", padj_cut, " & |log2FC| >= ", lfc_cut)

# ---------------- read inputs ----------------
cts  <- read.delim(count_file, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(meta_file,  row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(colnames(cts), rownames(meta)))          # critical validation (SOP)
meta$Group   <- factor(meta$Group, levels = c("Normal", "Tumor"))   # Normal = reference
meta$Case_ID <- factor(meta$Case_ID)
stopifnot(!any(is.na(meta$Group)))
logf("Input: ", nrow(cts), " genes x ", ncol(cts), " samples (",
     sum(meta$Group == "Tumor"), " Tumor, ", sum(meta$Group == "Normal"), " Normal)")

# ---------------- paired subset ----------------
if (mode == "paired") {
  tab  <- table(meta$Case_ID, meta$Group)
  both <- rownames(tab)[tab[, "Normal"] > 0 & tab[, "Tumor"] > 0]
  keep_s <- as.character(meta$Case_ID) %in% both
  meta <- meta[keep_s, , drop = FALSE]
  cts  <- cts[, rownames(meta), drop = FALSE]
  meta$Case_ID <- droplevels(meta$Case_ID)
  logf("Paired subset: ", length(both), " patients with both Tumor and Normal -> ", ncol(cts), " samples")
  stopifnot(length(both) >= 3)
}

# ---------------- QC: library sizes ----------------
lib <- data.frame(Sample_ID = colnames(cts), Group = meta$Group, library_size = colSums(cts))
write.csv(lib, op("QC_Library_Sizes.csv"), row.names = FALSE)
logf("Library size min / median / max: ", format(min(lib$library_size), big.mark = ","), " / ",
     format(median(lib$library_size), big.mark = ","), " / ", format(max(lib$library_size), big.mark = ","))
png(op("QC_Library_Size_Boxplot.png"), width = 1400, height = 1100, res = 200)
boxplot(library_size / 1e6 ~ Group, data = lib, col = c("#4575b4", "#d73027"),
        ylab = "Library size (million raw counts)", xlab = "", main = "Library size by group")
dev.off()

# ---------------- filtering ----------------
m <- as.matrix(cts)
storage.mode(m) <- "numeric"
m <- round(m)
keep <- rowSums(m >= min_count) >= min_samples
logf("Genes before filter: ", nrow(m), " | retained: ", sum(keep), " | removed: ", sum(!keep))
write.table(data.frame(gene_id = rownames(m)[keep], m[keep, , drop = FALSE], check.names = FALSE),
            op("Filtered_Count_Matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------- DESeq2 ----------------
dds <- DESeqDataSetFromMatrix(countData = m[keep, , drop = FALSE], colData = meta,
                              design = as.formula(design_txt))
dds <- DESeq(dds)
res <- results(dds, contrast = c("Group", "Tumor", "Normal"), alpha = padj_cut)
saveRDS(dds, op("dds.rds"))

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

# gene names (annotation only; counts untouched)
res_df$gene_name <- NA_character_
res_df$gene_type <- NA_character_
if (file.exists(annot_file)) {
  an <- read.delim(annot_file, stringsAsFactors = FALSE)[, c("gene_id", "gene_name", "gene_type")]
  an <- an[!duplicated(an$gene_id), ]
  idx <- match(res_df$gene_id, an$gene_id)
  res_df$gene_name <- an$gene_name[idx]
  res_df$gene_type <- an$gene_type[idx]
}
res_df <- res_df[, c("gene_id", "gene_name", "gene_type", "baseMean", "log2FoldChange",
                     "lfcSE", "stat", "pvalue", "padj")]
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]

is_sig <- !is.na(res_df$padj) & res_df$padj < padj_cut & abs(res_df$log2FoldChange) >= lfc_cut
sig  <- res_df[is_sig, ]
up   <- sig[sig$log2FoldChange > 0, ]
down <- sig[sig$log2FoldChange < 0, ]

write.csv(res_df, op("DESeq2_All_Results.csv"),         row.names = FALSE)
write.csv(sig,    op("DESeq2_Significant_DEGs.csv"),    row.names = FALSE)
write.csv(up,     op("UPregulated_Genes.csv"),          row.names = FALSE)
write.csv(down,   op("DOWNregulated_Genes.csv"),        row.names = FALSE)

norm <- counts(dds, normalized = TRUE)
write.csv(norm, op("Normalized_Counts.csv"))

logf("Genes tested: ", sum(!is.na(res_df$padj)), " | significant (FDR<", padj_cut, ", |log2FC|>=", lfc_cut, "): ",
     nrow(sig), " | up in Tumor: ", nrow(up), " | down in Tumor: ", nrow(down))

# ---------------- VST + QC plots ----------------
vsd <- vst(dds, blind = TRUE)
vmat <- assay(vsd)
write.table(data.frame(gene_id = rownames(vmat), vmat, check.names = FALSE),
            op("FINAL_RNA_Normalized_or_VST_Matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# PCA
pca <- plotPCA(vsd, intgroup = "Group", returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"), 1)
p <- ggplot(pca, aes(PC1, PC2, color = Group)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_color_manual(values = c(Normal = "#4575b4", Tumor = "#d73027")) +
  xlab(paste0("PC1: ", pv[1], "% variance")) + ylab(paste0("PC2: ", pv[2], "% variance")) +
  ggtitle(paste0("PCA of VST counts (", mode, ")")) + theme_bw()
ggsave(op("PCA.png"), p, width = 7, height = 6, dpi = 300)

# sample-distance heatmap
sd_obj <- dist(t(vmat))
sd_mat <- as.matrix(sd_obj)
ann <- data.frame(Group = meta$Group, row.names = rownames(meta))
pheatmap(sd_mat, clustering_distance_rows = sd_obj, clustering_distance_cols = sd_obj,
         annotation_col = ann, show_rownames = FALSE, show_colnames = FALSE,
         col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         filename = op("Sample_Distance_Heatmap.png"), width = 9, height = 8)

# volcano
v <- res_df[!is.na(res_df$padj), ]
v$cls <- ifelse(v$padj < padj_cut & v$log2FoldChange >= lfc_cut, "Up in Tumor",
         ifelse(v$padj < padj_cut & v$log2FoldChange <= -lfc_cut, "Down in Tumor", "Not significant"))
cols <- c("Up in Tumor" = "#d73027", "Down in Tumor" = "#4575b4", "Not significant" = "grey70")
png(op("Volcano_Plot.png"), width = 2000, height = 1800, res = 250)
plot(v$log2FoldChange, -log10(pmax(v$padj, 1e-300)), pch = 16, cex = 0.5, col = cols[v$cls],
     xlab = "log2 fold change (Tumor / Normal)", ylab = "-log10 adjusted p-value (FDR)",
     main = paste0("Volcano plot (", mode, ")"))
abline(v = c(-lfc_cut, lfc_cut), h = -log10(padj_cut), lty = 2, col = "grey40")
top_lab <- head(v[v$cls != "Not significant", ], 10)
if (nrow(top_lab) > 0) {
  lab <- ifelse(is.na(top_lab$gene_name), top_lab$gene_id, top_lab$gene_name)
  text(top_lab$log2FoldChange, -log10(pmax(top_lab$padj, 1e-300)), labels = lab, pos = 3, cex = 0.6)
}
legend("topright", legend = names(cols), col = cols, pch = 16, bty = "n", cex = 0.8)
dev.off()

# top DEG heatmap
if (nrow(sig) >= 2) {
  top_ids <- head(sig$gene_id, n_top_heat)
  hm <- vmat[top_ids, , drop = FALSE]
  nm <- res_df$gene_name[match(top_ids, res_df$gene_id)]
  lab_row <- ifelse(is.na(nm) | nm == "", top_ids, nm)
  pheatmap(hm, scale = "row", annotation_col = ann, show_colnames = FALSE, labels_row = lab_row,
           fontsize_row = 6, color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
           filename = op("Top_DEG_Heatmap.png"), width = 9, height = 9)
} else {
  logf("Top DEG heatmap skipped: fewer than 2 significant genes")
}

# ---------------- documentation ----------------
writeLines(capture.output(sessionInfo()), op("sessionInfo.txt"))
writeLines(log_lines, op("RNA_Run_Log.txt"))
cat("\nDone. Outputs are in: ", out_dir, "\n")
