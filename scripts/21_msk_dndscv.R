# dN/dS on MSK-CH 2023 blood calls (dndscv, GRCh37 reference shipped with the package).
# Specified 2026-11-28 in CHARTER §4.2 before results were seen.
# Usage: Rscript 21_msk_dndscv.R <data_mutations.txt> <outdir>
suppressPackageStartupMessages({library(GenomicRanges); library(IRanges); library(dndscv)})
a <- commandArgs(trailingOnly = TRUE)
maf <- read.delim(a[1], stringsAsFactors = FALSE, quote = "", comment.char = "")
out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)

# blood = n_* columns (min VAF exactly 0.02 = the CH calling threshold); tumour = t_* columns
maf$vaf_blood <- maf$n_alt_count / (maf$n_alt_count + maf$n_ref_count)
maf$vaf_tumour <- maf$t_alt_count / (maf$t_alt_count + maf$t_ref_count)
maf$vaf_tumour[is.na(maf$vaf_tumour)] <- 0

# one record per patient and variant (some patients have several blood draws: N01, N02 ...)
maf$patient <- sub("-N[0-9]+-.*$", "", maf$Tumor_Sample_Barcode)
mk <- function(d) {
  m <- data.frame(sampleID = d$patient, chr = as.character(d$Chromosome), pos = d$Start_Position,
                  ref = d$Reference_Allele, mut = d$Tumor_Seq_Allele2, stringsAsFactors = FALSE)
  m[!duplicated(m), ]
}
maf$Hugo_Symbol[maf$Hugo_Symbol == "MYCL1"] <- "MYCL"
data("refcds_hg19", package = "dndscv")
ref_genes <- sapply(RefCDS, function(x) x$gene_name)
panel_genes <- sort(unique(maf$Hugo_Symbol))
dropped <- setdiff(panel_genes, ref_genes)
cat("panel genes not in RefCDS (dropped):", dropped, "\n")
panel_genes <- intersect(panel_genes, ref_genes)
maf <- maf[maf$Hugo_Symbol %in% panel_genes | !(maf$Hugo_Symbol %in% dropped), ]
cat("calls", nrow(maf), "genes", length(panel_genes), "\n")

run <- function(d, tag) {
  m <- mk(d)
  res <- dndscv(m, gene_list = panel_genes, max_muts_per_gene_per_sample = 3,
                max_coding_muts_per_sample = Inf, outp = 3)
  write.table(res$sel_cv, file.path(out, paste0("sel_cv_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(res$globaldnds, file.path(out, paste0("global_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  if (!is.null(res$sel_loc)) write.table(res$sel_loc, file.path(out, paste0("sel_loc_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(tag, "samples", length(unique(m$sampleID)), "muts", nrow(m), "\n")
  print(res$globaldnds)
}
# primary: blood-specific calls (blood VAF >= 2% and >= 3x tumour VAF)
bs <- maf[which(maf$vaf_blood >= 0.02 & maf$vaf_blood >= 3 * maf$vaf_tumour), ]
run(bs, "bloodspecific")
# sensitivity: all calls
run(maf[!is.na(maf$Start_Position) & !is.na(maf$Chromosome), ], "allcalls")
writeLines(c(paste("dndscv", as.character(packageVersion("dndscv"))), R.version.string), file.path(out, "versions.txt"))
