# Parse the GEO series matrix into a tidy sample_info.csv (base R, no deps).
#
# Dataset-specific notes (GSE64810):
#   - 69 samples: 49 controls (C_0002...C_0087), 20 HD (H_0001...)
#   - Sample_title values (e.g. "C_0002", "H_0001") match the column headers of
#     the precomputed counts file, so we key on sample_title.
#   - 12 Sample_characteristics_ch1 lines. Fields 1-6 apply to every sample;
#     fields 7-12 are HD-only and are empty strings for controls.

series_matrix <- file.path("data", "raw", "GSE64810_series_matrix.txt.gz")
stopifnot(file.exists(series_matrix))

lines <- readLines(gzfile(series_matrix))
end_idx <- which(startsWith(lines, "!series_matrix_table_begin"))
meta <- lines[seq_len(end_idx - 1)]

split_sample_line <- function(line) {
  parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
  list(key  = sub("^!", "", parts[1]),
       vals = gsub('^"|"$', "", parts[-1]))
}

# Core: Sample_title + Sample_geo_accession (one value per sample).
title <- split_sample_line(meta[startsWith(meta, "!Sample_title")][1])$vals
geo   <- split_sample_line(meta[startsWith(meta, "!Sample_geo_accession")][1])$vals
n_samples <- length(title)

# Characteristics: each line is one "key: value" payload per sample. Build a
# map from char_key -> per-sample value vector.
char_lines <- meta[startsWith(meta, "!Sample_characteristics_ch1")]
chars <- list()
for (ln in char_lines) {
  vals <- split_sample_line(ln)$vals
  # For each non-empty entry, parse "key: value" and record by key.
  for (i in seq_along(vals)) {
    v <- vals[i]
    if (!nzchar(v)) next
    m <- regmatches(v, regexec("^([^:]+):\\s*(.*)$", v))[[1]]
    if (length(m) < 3) next
    k <- trimws(m[2]); val <- trimws(m[3])
    if (!k %in% names(chars)) chars[[k]] <- rep(NA_character_, n_samples)
    chars[[k]][i] <- val
  }
}

sample_info <- data.frame(
  sample_title  = title,
  geo_accession = geo,
  stringsAsFactors = FALSE
)
for (k in names(chars)) sample_info[[k]] <- chars[[k]]

# snake_case column names.
clean_name <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}
names(sample_info) <- clean_name(names(sample_info))

# Coerce numeric-looking columns.
for (col in names(sample_info)) {
  x <- sample_info[[col]]
  if (!is.character(x)) next
  x_clean <- ifelse(tolower(x) %in% c("", "na", "n/a"), NA, x)
  num <- suppressWarnings(as.numeric(x_clean))
  non_na <- !is.na(x_clean)
  if (sum(non_na) > 0 && mean(!is.na(num[non_na])) > 0.8) {
    sample_info[[col]] <- num
  }
}

# Standardized two-level Condition column from diagnosis.
if ("diagnosis" %in% names(sample_info)) {
  dx <- sample_info$diagnosis
  sample_info$condition <- ifelse(
    grepl("hunt", dx, ignore.case = TRUE), "HD",
    ifelse(grepl("neurologically normal|control", dx, ignore.case = TRUE),
           "Control", dx)
  )
}

# Order most useful columns first.
front <- intersect(c("sample_title", "geo_accession", "condition", "diagnosis",
                     "age_of_death", "age_of_onset", "pmi", "rin",
                     "mrna_seq_reads", "cag", "duration", "vonsattel_grade",
                     "h_v_striatal_score", "h_v_cortical_score", "tissue"),
                   names(sample_info))
sample_info <- sample_info[, c(front, setdiff(names(sample_info), front)), drop = FALSE]

dir.create("data", showWarnings = FALSE)
write.csv(sample_info, file.path("data", "sample_info.csv"), row.names = FALSE)
message("wrote data/sample_info.csv  (", nrow(sample_info), " samples, ",
        ncol(sample_info), " cols)")
message("condition counts:")
print(table(sample_info$condition, useNA = "ifany"))
message("preview:")
print(head(sample_info, 3))
