# dN/dS (dndscv, GRCh38 RefCDS GENCODE v18) on gnomAD exome singleton call sets from 18_extract_somatic_germline_calls.py.
# Usage: Rscript 19_gnomad_dndscv.R <calls dir> <RefCDS .rda> <outdir>
suppressPackageStartupMessages({library(GenomicRanges); library(IRanges); library(dndscv)})
a <- commandArgs(trailingOnly = TRUE)
dir.create(a[3], showWarnings = FALSE, recursive = TRUE)
for (tag in c("somatic", "somatic_sens", "germline")) {
  m <- read.delim(file.path(a[1], paste0("calls_", tag, ".tsv")), stringsAsFactors = FALSE)[, c("sampleID", "chr", "pos", "ref", "mut")]
  m$chr <- as.character(m$chr)
  res <- dndscv(m, refdb = a[2], max_muts_per_gene_per_sample = Inf, max_coding_muts_per_sample = Inf, outp = 3, cv = NULL)
  write.table(res$sel_cv, file.path(a[3], paste0("sel_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(res$globaldnds, file.path(a[3], paste0("global_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(tag, nrow(m), "\n"); print(res$globaldnds)
}
writeLines(c(paste("dndscv", as.character(packageVersion("dndscv"))), R.version.string), file.path(a[3], "versions.txt"))
