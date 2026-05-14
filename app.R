# BF530 Final Project — Huntington's Disease RNA-Seq Explorer.
# Dataset: GSE64810 (Labadorf et al.), post-mortem BA9 cortex.
#
# Each of the four tabs is a self-contained Shiny module under R/.

suppressPackageStartupMessages({
  library(shiny)
})

# Shared helpers + modules.
source("R/utils.R",       local = FALSE)
source("R/mod_samples.R", local = FALSE)
source("R/mod_counts.R",  local = FALSE)
source("R/mod_de.R",      local = FALSE)
source("R/mod_gsea.R",    local = FALSE)

# Let users upload the full Labadorf counts file (~50 MB uncompressed).
options(shiny.maxRequestSize = 200 * 1024^2)

ui <- navbarPage(
  title = "GSE64810 — Huntington's Disease RNA-Seq Explorer",
  tabPanel("Samples", samplesUI("samples")),
  tabPanel("Counts",  countsUI("counts")),
  tabPanel("DE",      deUI("de")),
  tabPanel("GSEA",    gseaUI("gsea")),
  tabPanel("About",
    fluidRow(column(8, offset = 2,
      h3("About"),
      p("This Shiny app explores bulk RNA-Seq data from",
        tags$b("GSE64810"),
        "(Labadorf et al., 2015) — post-mortem human dorsolateral ",
        "prefrontal cortex (Brodmann area 9) from Huntington's Disease ",
        "patients versus age- and sex-matched neurologically healthy controls."),
      p("Each tab accepts a CSV upload; example files can be generated with ",
        "the scripts in ", tags$code("preprocess/"), "."),
      tags$ul(
        tags$li(tags$b("Samples"), " — metadata summary, table, and distribution plots."),
        tags$li(tags$b("Counts"),  " — filter by variance percentile + non-zero sample count, then explore with diagnostic plots, a heatmap, and PCA."),
        tags$li(tags$b("DE"),      " — DESeq2 results table + volcano."),
        tags$li(tags$b("GSEA"),    " — fgsea pathway enrichment barplot, table, and scatter.")
      )
    ))
  )
)

server <- function(input, output, session) {
  samplesServer("samples")
  countsServer("counts")
  deServer("de")
  gseaServer("gsea")
}

shinyApp(ui, server)
