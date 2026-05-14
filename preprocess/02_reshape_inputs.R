# Reshape Labadorf's precomputed counts + DE into clean CSVs for the Shiny app.
# Base R — no tidyverse dependency needed here.
#
# Inputs  (data/raw/):
#   - GSE64810_mlhd_DESeq2_norm_counts_adjust.txt.gz
#   - GSE64810_mlhd_DESeq2_diffexp_DESeq2_outlier_trimmed_adjust.txt.gz
#
# Outputs (data/):
#   - norm_counts.csv   genes x samples, first column = gene (Ensembl ID)
#   - de_results.csv    gene, symbol, baseMean, HD.mean, Control.mean,
#                       log2FoldChange, lfcSE, stat, pvalue, padj

counts_in <- file.path("data", "raw", "GSE64810_mlhd_DESeq2_norm_counts_adjust.txt.gz")
de_in     <- file.path("data", "raw", "GSE64810_mlhd_DESeq2_diffexp_DESeq2_outlier_trimmed_adjust.txt.gz")
stopifnot(file.exists(counts_in), file.exists(de_in))

# ---- counts -------------------------------------------------------------
# Labadorf's file has a leading tab in the header (blank col name for the row
# labels) and a trailing tab on each line. read.delim handles both cleanly.
counts <- read.delim(gzfile(counts_in), check.names = FALSE, row.names = 1)
# Drop any all-NA trailing column from the trailing tab.
counts <- counts[, colSums(is.na(counts)) < nrow(counts), drop = FALSE]

counts_out <- data.frame(gene = rownames(counts), counts,
                         check.names = FALSE, stringsAsFactors = FALSE)
write.csv(counts_out, file.path("data", "norm_counts.csv"), row.names = FALSE)
message("wrote data/norm_counts.csv  (",
        nrow(counts_out), " genes x ", ncol(counts_out) - 1, " samples)")

# ---- DE -----------------------------------------------------------------
de <- read.delim(gzfile(de_in), check.names = FALSE, row.names = 1)
de <- data.frame(gene = rownames(de), de,
                 check.names = FALSE, stringsAsFactors = FALSE)

n_before <- nrow(de)
de <- de[!is.na(de$padj), , drop = FALSE]
message("dropped ", n_before - nrow(de), " rows with NA padj")

write.csv(de, file.path("data", "de_results.csv"), row.names = FALSE)
message("wrote data/de_results.csv  (", nrow(de), " genes)")

# ---- cross-check --------------------------------------------------------
common_genes <- intersect(counts_out$gene, de$gene)
message("genes present in both counts and DE: ", length(common_genes),
        " / counts=", nrow(counts_out), ", de=", nrow(de))
common_samples <- intersect(names(counts_out)[-1],
                            read.csv(file.path("data", "sample_info.csv"))$sample_title)
message("samples present in both counts and sample_info: ", length(common_samples),
        " / counts samples = ", ncol(counts_out) - 1)
