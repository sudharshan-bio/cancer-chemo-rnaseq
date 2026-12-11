library(GEOquery)
study <- getGEO("GSE240671", GSEMatrix = TRUE, destdir = "data")
samples <- Biobase::pData(study[[1]])
head(samples[c("geo_accession", "title")])
