# 02_deseq2_analysis.R
# Differential expression analysis (Post-Chemo vs. Pre-Chemo) and core visualizations

library(tidyverse)
library(DESeq2)
library(pheatmap)

# --- 1. Prepare and align clinical metadata ---
counts_filtered <- read.csv("results/counts_filtered.csv", row.names = 1, check.names = FALSE)
raw_metadata <- read.csv("results/raw_metadata.csv", row.names = 1, check.names = FALSE)

clean_meta <- data.frame(
  sample_id = as.character(raw_metadata$description),
  patient_id = gsub("patient id: ", "", raw_metadata$characteristics_ch1.2),
  treatment = ifelse(grepl("post-surgery", raw_metadata$characteristics_ch1.1), "Post_Chemo", "Pre_Chemo"),
  row.names = as.character(raw_metadata$description)
)

# Match metadata row order to count matrix columns and set Pre_Chemo as baseline
clean_meta <- clean_meta[colnames(counts_filtered), ]
clean_meta$treatment <- factor(clean_meta$treatment, levels = c("Pre_Chemo", "Post_Chemo"))

stopifnot(all(rownames(clean_meta) == colnames(counts_filtered)))
write.csv(clean_meta, "results/clean_metadata.csv", row.names = TRUE)

# --- 2. Run DESeq2 differential expression ---
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_filtered)),
  colData = clean_meta,
  design = ~ treatment
)

dds <- DESeq(dds)

res_df <- results(dds, contrast = c("treatment", "Post_Chemo", "Pre_Chemo")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "gene") %>%
  arrange(padj)

sig_genes <- res_df %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)

message(
  "DEGs identified (padj < 0.05, |log2FC| > 1): ", nrow(sig_genes),
  " (", sum(sig_genes$log2FoldChange > 1), " up, ",
  sum(sig_genes$log2FoldChange < -1), " down)"
)

write.csv(res_df, "results/deg_results_all.csv", row.names = FALSE)
write.csv(sig_genes, "results/deg_significant.csv", row.names = FALSE)

# --- 3. PCA plot ---
vsd <- vst(dds, blind = FALSE)

pca_plot <- plotPCA(vsd, intgroup = "treatment") +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("Pre_Chemo" = "#2b5c8f", "Post_Chemo" = "#d95f02")) +
  labs(
    title = "PCA of Breast Tumors: Pre- vs. Post-Chemotherapy",
    subtitle = "GSE240671 (n = 122 samples)",
    color = "Treatment Stage"
  )

ggsave("figures/01_pca_plot.png", plot = pca_plot, width = 8, height = 6, dpi = 300)

# --- 4. Volcano plot ---
volcano_data <- res_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    status = case_when(
      padj < 0.05 & log2FoldChange > 1 ~ "Upregulated (Post-Chemo)",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated (Post-Chemo)",
      TRUE ~ "Not Significant"
    )
  )

volcano_plot <- ggplot(volcano_data, aes(x = log2FoldChange, y = -log10(padj), color = status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Upregulated (Post-Chemo)" = "#d95f02",
    "Downregulated (Post-Chemo)" = "#2b5c8f",
    "Not Significant" = "grey75"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Differentially Expressed Genes After Chemotherapy",
    x = "Log2 Fold Change (Post-Chemo vs. Pre-Chemo)",
    y = "-Log10 Adjusted P-value",
    color = "Expression Status"
  )

ggsave("figures/02_volcano_plot.png", plot = volcano_plot, width = 9, height = 6, dpi = 300)

# --- 5. Heatmap of top 30 DEGs ---
top30_genes <- head(sig_genes$gene, 30)
heatmap_scaled <- t(scale(t(assay(vsd)[top30_genes, ])))

annotation_col <- data.frame(
  Treatment = clean_meta$treatment,
  row.names = rownames(clean_meta)
)

png("figures/03_top_genes_heatmap.png", width = 1000, height = 800, res = 150)
pheatmap(
  heatmap_scaled,
  annotation_col = annotation_col,
  show_colnames = FALSE,
  fontsize_row = 9,
  main = "Top 30 Differentially Expressed Genes (Pre vs. Post Chemotherapy)"
)
dev.off()
