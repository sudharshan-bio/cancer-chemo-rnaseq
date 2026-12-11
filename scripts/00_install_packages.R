library(tidyverse)
library(GEOquery)

# Download clinical information for GSE240671 from NCBI GEO
gse <- getGEO("GSE240671", GSEMatrix = TRUE)
raw_metadata <- pData(phenoData(gse[[1]]))

# Save a backup copy into your results folder
write.csv(raw_metadata, "results/raw_metadata.csv", row.names = TRUE)

# Look at the first few samples
head(raw_metadata[, c("title", "geo_accession", "source_name_ch1")])

# Automatically find the GSE240671 file inside your data/ folder
count_file <- list.files("data", pattern = "GSE240671", full.names = TRUE)[1]
print(count_file)

# Use read.delim() instead of read.csv() for tab-separated files
counts_raw <- read.delim(count_file, row.names = 1, check.names = FALSE)

# Verify that you now see ~20,000+ rows and ~122 columns!
dim(counts_raw)

# Preview the first 6 genes across the first 5 samples
head(counts_raw[, 1:5])

# Add up total reads per sample (library size) and view the summary
library_sizes <- colSums(counts_raw)
summary(library_sizes)