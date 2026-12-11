# PPI network and hub-gene analysis (Srishti Dhiman)

Input: shortlist of 301 genes from the final DESeq2 DEG table (top 150 up and top 150 down by padj, |log2FC| >= 1.5, baseMean >= 100, plus 6 candidate genes) - STRING_input_genes.txt
STRING: Homo sapiens, minimum confidence 0.700; 286 proteins mapped, 1,043 interactions (string_interactions_short_286_nodes.tsv)
Hub genes: Cytoscape 3.10.5 + cytoHubba; top 20 by MCC, Degree and Betweenness (*_Rank.csv); hubs = genes in the top 20 of at least 2 of 3 methods (hub_genes_19.txt)
hub_gene_table_clean.csv: Degree, Betweenness, log2FC and padj for the 19 hubs (MCC scores are not shown because the cytoHubba export overflows; use MCC_Rank.csv)
Dot plots: GO BP and Reactome enrichment tables from the RNA-seq handover; make_dotplots.R (02_Analysis_Scripts/ppi_hub_analysis)
Figures: PPI_hub_network.pdf (19 hubs), PPI_full_network.pdf (hubs and candidate genes in the wider network), dotplot_A/B
Note: the shortlist favours strongly significant genes; hubs and enrichment come from the same DEG list.
