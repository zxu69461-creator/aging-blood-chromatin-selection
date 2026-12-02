# CHARTER 6.10: dNdScv on the published coding mutations of single-HSC-derived colony genomes (Mitchell et al. 2022 Nature;
# github emily-mitchell/normal_haematopoiesis 5_dNdS/output/dnds_annotmuts_all.csv; one record per donor and mutation).
# Usage: Rscript 33_colony_dndscv.R <dnds_annotmuts_all.csv> <outdir>
suppressPackageStartupMessages({library(GenomicRanges); library(IRanges); library(dndscv)})
a <- commandArgs(trailingOnly = TRUE)
m <- read.csv(a[1], stringsAsFactors = FALSE)[, c("sampleID", "chr", "pos", "ref", "mut")]
m <- m[!duplicated(m), ]
out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
cat("mutations", nrow(m), "donors", length(unique(m$sampleID)), "\n")
res <- dndscv(m, max_muts_per_gene_per_sample = Inf, max_coding_muts_per_sample = Inf, outp = 3)
write.table(res$sel_cv, file.path(out, "sel_cv.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res$genemuts, file.path(out, "genemuts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res$globaldnds, file.path(out, "global.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(res$globaldnds)
writeLines(c(paste("dndscv", as.character(packageVersion("dndscv"))), R.version.string, paste("theta", res$nbreg$theta)), file.path(out, "versions.txt"))
