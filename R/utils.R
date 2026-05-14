# Shared helpers used across the four Shiny modules.

suppressPackageStartupMessages({
  library(shiny)
  library(readr)
  library(tools)
})

# Validate + read an uploaded CSV/TSV. Returns a data.frame or throws a
# Shiny-friendly validation error that surfaces in the UI.
# `required_cols` (optional) is a character vector of columns that must exist.
read_uploaded <- function(fileinfo, required_cols = NULL) {
  validate(need(!is.null(fileinfo), "Please upload a file."))
  ext <- tolower(tools::file_ext(fileinfo$name))
  validate(need(ext %in% c("csv", "tsv", "txt"),
                "File must be .csv, .tsv, or .txt."))
  df <- tryCatch(
    if (ext == "csv") {
      readr::read_csv(fileinfo$datapath, show_col_types = FALSE)
    } else {
      readr::read_tsv(fileinfo$datapath, show_col_types = FALSE)
    },
    error = function(e) NULL
  )
  validate(need(!is.null(df) && nrow(df) > 0,
                "File is empty or could not be parsed. Check the format."))
  if (!is.null(required_cols)) {
    missing <- setdiff(required_cols, names(df))
    validate(need(length(missing) == 0,
                  paste0("Missing required column(s): ",
                         paste(missing, collapse = ", "))))
  }
  as.data.frame(df)
}

# Load data with a bundled default: if the user uploaded a file use that,
# otherwise fall back to a CSV shipped with the app at `default_path`.
# Each module uses this so the GSE64810 example data loads on open but the
# user can still upload any conformant CSV to replace it.
load_with_default <- function(fileinfo, default_path, required_cols = NULL) {
  if (!is.null(fileinfo)) return(read_uploaded(fileinfo, required_cols))
  validate(need(file.exists(default_path),
                paste0("No file uploaded and default example not found at ",
                       default_path, ".")))
  df <- as.data.frame(readr::read_csv(default_path, show_col_types = FALSE))
  if (!is.null(required_cols)) {
    missing <- setdiff(required_cols, names(df))
    validate(need(length(missing) == 0,
                  paste0("Bundled example missing column(s): ",
                         paste(missing, collapse = ", "))))
  }
  df
}

# Classify a column's "type" for the Samples summary tab.
col_type_label <- function(x) {
  if (is.numeric(x)) {
    if (all(x[!is.na(x)] == as.integer(x[!is.na(x)]))) "integer" else "double"
  } else if (is.logical(x)) {
    "logical"
  } else if (is.factor(x)) {
    "factor"
  } else {
    "character"
  }
}

# Pretty summary: mean (+/- sd) for numerics, distinct values for categoricals.
col_summary <- function(x) {
  if (is.numeric(x)) {
    sprintf("%.2f (+/- %.2f)",
            mean(x, na.rm = TRUE),
            sd(x, na.rm = TRUE))
  } else {
    vals <- unique(x[!is.na(x)])
    if (length(vals) <= 6) {
      paste(vals, collapse = ", ")
    } else {
      paste0(length(vals), " distinct values")
    }
  }
}

# Common ggplot theme tweak.
app_theme <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position  = "right"
    )
}
