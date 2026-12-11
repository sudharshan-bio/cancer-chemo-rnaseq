# 01_explore_and_clean.R
# Load raw GSE240671 count matrix, filter low-count genes, and fetch clinical metadata

library(GEOquery)

# --- 1. Load and separate count matrix ---
count_file <- list.files("data", pattern = "GSE240671", full.names = TRUE)[1]
raw_table <- read.delim(count_file, check.names = FALSE)

# Keep genomic coordinates/IDs separate from numeric expression counts
gene_annotations <- raw_table[, 1:4]
write.csv(gene_annotations, "results/gene_annotations.csv", row.names = FALSE)

counts_matrix <- raw_table[, 5:ncol(raw_table)]
rownames(counts_matrix) <- make.unique(as.character(raw_table$Name))

# Quick QC check on dimensions and library depth
dim(counts_matrix)
summary(colSums(counts_matrix))

# --- 2. Filter low-count noise ---
# Retain genes with at least 10 total counts across the cohort
counts_filtered <- counts_matrix[rowSums(counts_matrix) >= 10, ]
message("Retained ", nrow(counts_filtered), " of ", nrow(counts_matrix), " genes after filtering.")

write.csv(counts_filtered, "results/counts_filtered.csv", row.names = TRUE)

# --- 3. Retrieve clinical metadata from GEO ---
gse <- getGEO("GSE240671", GSEMatrix = TRUE)
raw_metadata <- pData(phenoData(gse[[1]]))

# Verify sample ID alignment between metadata ('description') and count columns
stopifnot(all(raw_metadata$description %in% colnames(counts_filtered)))
table(raw_metadata$characteristics_ch1.1)

write.csv(raw_metadata, "results/raw_metadata.csv", row.names = TRUE)

# --- 4. Log session environment ---
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
