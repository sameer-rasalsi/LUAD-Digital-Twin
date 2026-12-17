suppressPackageStartupMessages(library(ggplot2))
base <- "/Users/srishtidhiman/Downloads/luad project/Final phase"
pw <- file.path(base, "RNAseq_DEG_Pathway_Candidate_Results_for_Srishti", "Pathway results")
out <- file.path(base, "PPI_Figures")
hubs <- scan(file.path(base, "PPI_input", "hub_genes_19.txt"), what = "", quiet = TRUE)

read_set <- function(file, db) {
  d <- read.csv(file.path(pw, file), check.names = FALSE, stringsAsFactors = FALSE)
  data.frame(db = db, Description = d$Description, p.adjust = d$p.adjust, Count = d$Count,
             GeneRatioNum = as.numeric(sub("/.*", "", d$GeneRatio)) / as.numeric(sub(".*/", "", d$GeneRatio)),
             hubs_in_term = sapply(strsplit(d$geneID, "/"), function(g) length(intersect(g, hubs))),
             stringsAsFactors = FALSE)
}
all_terms <- rbind(read_set("Copy of Reactome_Upregulated_in_Tumor.csv", "Reactome"),
                   read_set("Copy of GO_BP_Upregulated_in_Tumor.csv", "GO BP"))

pick_top <- function(df, n = 10) {
  df <- df[order(df$db, df$p.adjust), ]
  do.call(rbind, lapply(split(df, df$db), head, n))
}
draw <- function(df, title, name) {
  df <- df[order(df$db, df$p.adjust), ]
  df$Description <- factor(df$Description, levels = rev(unique(df$Description)))
  p <- ggplot(df, aes(GeneRatioNum, Description, size = Count, colour = -log10(p.adjust))) +
    geom_point() + facet_grid(db ~ ., scales = "free_y", space = "free_y") +
    scale_colour_gradient(low = "#fdae6b", high = "#a63603", name = "-log10(adj. p)") +
    scale_size_continuous(name = "Gene count") +
    labs(x = "Gene ratio", y = NULL, title = title) + theme_bw(base_size = 11)
  h <- max(4, 0.3 * nrow(df) + 1.5)
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = 9, height = h)
  ggsave(file.path(out, paste0(name, ".png")), p, width = 9, height = h, dpi = 300)
}
draw(pick_top(all_terms[all_terms$hubs_in_term >= 5, ]), "Up-regulated terms containing >= 5 of the 19 hub genes", "dotplot_A_hub_terms")
draw(pick_top(all_terms), "Top up-regulated GO BP and Reactome terms", "dotplot_B_top_terms")
