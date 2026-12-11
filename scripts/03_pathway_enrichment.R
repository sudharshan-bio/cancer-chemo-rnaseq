# 03_pathway_enrichment.R
# Gene Ontology (Biological Process) enrichment analysis of post-chemo upregulated genes

library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)

# --- 1. Map upregulated gene symbols to Entrez IDs ---
sig_genes <- read.csv("results/deg_significant.csv")

up_genes <- sig_genes %>%
  filter(log2FoldChange > 1) %>%
  pull(gene)

gene_ids <- bitr(up_genes,
                 fromType = "SYMBOL",
                 toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)

message("Mapped ",
        nrow(gene_ids),
        " of ",
        length(up_genes),
        " upregulated genes to Entrez IDs.")

# --- 2. Run GO Biological Process enrichment ---
ego_up <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

write.csv(as.data.frame(ego_up),
          "results/pathway_enrichment_up.csv",
          row.names = FALSE)

# --- 3. Visualize top 15 enriched pathways ---
pathway_plot <- dotplot(ego_up, showCategory = 15) +
  theme_minimal(base_size = 13) +
  labs(title = "Top Enriched Biological Pathways After Chemotherapy", subtitle = "Upregulated Genes in Post-Chemo Breast Tumors (GSE240671)")

ggsave(
  "figures/04_pathway_dotplot.png",
  plot = pathway_plot,
  width = 10,
  height = 7,
  dpi = 300
)
