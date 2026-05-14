# Download GSE64810 supplementary files from GEO.
# Skips files that already exist on disk.
#
# Produces (in data/raw/):
#   - GSE64810_series_matrix.txt.gz
#   - GSE64810_mlhd_DESeq2_norm_counts_adjust.txt.gz
#   - GSE64810_mlhd_DESeq2_diffexp_DESeq2_outlier_trimmed_adjust.txt.gz

raw_dir <- file.path("data", "raw")
dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)

base_suppl <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE64nnn/GSE64810/suppl/"
base_matrix <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE64nnn/GSE64810/matrix/"

files <- list(
  list(url = paste0(base_matrix, "GSE64810_series_matrix.txt.gz"),
       dest = file.path(raw_dir, "GSE64810_series_matrix.txt.gz")),
  list(url = paste0(base_suppl,  "GSE64810_mlhd_DESeq2_norm_counts_adjust.txt.gz"),
       dest = file.path(raw_dir, "GSE64810_mlhd_DESeq2_norm_counts_adjust.txt.gz")),
  list(url = paste0(base_suppl,  "GSE64810_mlhd_DESeq2_diffexp_DESeq2_outlier_trimmed_adjust.txt.gz"),
       dest = file.path(raw_dir, "GSE64810_mlhd_DESeq2_diffexp_DESeq2_outlier_trimmed_adjust.txt.gz"))
)

for (f in files) {
  if (file.exists(f$dest)) {
    message("exists, skipping: ", f$dest)
    next
  }
  message("downloading: ", f$url)
  download.file(f$url, destfile = f$dest, mode = "wb")
}

message("done. files in ", normalizePath(raw_dir))
