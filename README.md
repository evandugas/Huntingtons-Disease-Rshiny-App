# GSE64810 — Huntington's Disease RNA-Seq Shiny App

BF530 final project. A single Shiny app that explores bulk RNA-Seq data from
**GSE64810** (Labadorf et al., 2015) — post-mortem human dorsolateral
prefrontal cortex (Brodmann area 9) from Huntington's Disease patients versus
age- and sex-matched neurologically healthy controls.

## Tabs

- **Samples** — metadata summary, sortable table, and distribution plots of continuous variables (with optional group-by).
- **Counts** — variance-percentile + non-zero-sample filters; summary table, diagnostic scatter plots, clustered heatmap, and PCA scatter with user-picked PCs.
- **DE** — sortable DE results table with gene search, plus a volcano plot (padj + |log2FC| thresholds with user-chosen highlight colors).
- **GSEA** — fgsea pathway results: top-N NES barplot (click a bar to inspect the row), filtered/downloadable table, and NES vs -log10(padj) scatter.

## Run the app

From the project root in R:

```r
# One-time: install dependencies.
install.packages(c("shiny", "DT", "dplyr", "tidyr", "tibble", "ggplot2",
                   "readr", "matrixStats", "pheatmap", "colourpicker"))

shiny::runApp(".")
```

Each tab ships with bundled example data (`data/*.csv`) so the app is usable
on open. Upload a conformant CSV in any tab's sidebar to replace the example.

## Regenerating the data

Preprocessing is kept deliberately light since Labadorf et al. publish
normalized counts and DESeq2 results already. Run in order:

```r
source("preprocess/00_download.R")         # fetch 3 files into data/raw/
source("preprocess/01_build_sample_info.R") # series matrix -> data/sample_info.csv
source("preprocess/02_reshape_inputs.R")    # tidy counts + DE -> data/*.csv
source("preprocess/03_run_fgsea.R")         # fgsea vs MSigDB Hallmark -> data/fgsea_results.csv
```

`00`–`02` only need base R + `readr`. `03` additionally requires `fgsea` and
`msigdbr` (both on Bioconductor).

## Data files

| File | Shape | Notes |
|---|---|---|
| `data/sample_info.csv` | 69 × 15 | Keyed by `sample_title` (matches counts headers) |
| `data/norm_counts.csv` | 28,087 × 70 | First column = Ensembl ID; DESeq2-normalized |
| `data/de_results.csv` | 28,087 × 10 | HD vs Control, Labadorf-precomputed |
| `data/fgsea_results.csv` | ~50 × 8 | MSigDB Hallmark, ranked by log2FC |

## References

- Labadorf A, et al. (2015). *RNA Sequence Analysis of Human Huntington Disease Brain Reveals an Extensive Increase in Inflammatory and Developmental Gene Expression.* PLoS ONE.
- GEO accession: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64810
