# Rank DE genes and run fgsea against MSigDB Hallmark gene sets.
# Base R + fgsea + msigdbr.
#
# Labadorf's DE columns: gene (Ensembl), symbol, baseMean, HD.mean, Control.mean,
# log2FoldChange, lfcSE, stat, pvalue, padj. We rank by log2FoldChange using the
# `symbol` column to match MSigDB Hallmark gene names.
#
# Output: data/fgsea_results.csv

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
})

de <- read.csv(file.path("data", "de_results.csv"), stringsAsFactors = FALSE)
stopifnot(all(c("gene", "symbol", "log2FoldChange") %in% names(de)))

# Filter to rows with a symbol + a log2FC, then collapse duplicate symbols to
# the single row with the largest |log2FC| (fgsea needs unique gene names).
de <- de[!is.na(de$log2FoldChange) & !is.na(de$symbol) & nzchar(de$symbol), ]
ord <- order(-abs(de$log2FoldChange))
de <- de[ord, ]
de <- de[!duplicated(de$symbol), ]

# Build the ranked named vector, sorted high -> low.
de <- de[order(-de$log2FoldChange), ]
ranks <- setNames(de$log2FoldChange, de$symbol)
message("ranked gene vector length: ", length(ranks))

# MSigDB Hallmark, human.
hallmark <- msigdbr(species = "Homo sapiens", category = "H")
pathways <- split(hallmark$gene_symbol, hallmark$gs_name)
message("hallmark pathways: ", length(pathways))

set.seed(42)
fgsea_res <- fgsea(pathways = pathways,
                   stats    = ranks,
                   minSize  = 15,
                   maxSize  = 500)

# leadingEdge is a list column — collapse to a ';'-separated string for CSV.
fgsea_out <- as.data.frame(fgsea_res)
fgsea_out$leadingEdge <- vapply(fgsea_out$leadingEdge,
                                function(x) paste(x, collapse = ";"),
                                character(1))
fgsea_out <- fgsea_out[order(fgsea_out$padj), ]

write.csv(fgsea_out, file.path("data", "fgsea_results.csv"), row.names = FALSE)
message("wrote data/fgsea_results.csv  (", nrow(fgsea_out), " pathways)")
message("top 5 by padj:")
print(head(fgsea_out[, c("pathway", "padj", "NES", "size")], 5))
