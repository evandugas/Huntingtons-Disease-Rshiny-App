# Differential Expression tab module.
#
# Expects a CSV with columns: gene, log2FoldChange, pvalue, padj
# (extra columns like baseMean, lfcSE, stat are kept and shown in the table).
#
# Sub-tabs:
#   1. Table   — sortable DT with gene search + padj filter
#   2. Volcano — log2FC vs -log10(padj) with highlight thresholds

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(DT)
})

deUI <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Differential expression"),
      helpText("GSE64810 precomputed DE (HD vs Control) is loaded by default. ",
               "Upload a CSV (columns: gene, log2FoldChange, pvalue, padj) to replace."),
      fileInput(ns("file"), "DE CSV (optional)", accept = c(".csv", ".tsv", ".txt")),
      tags$hr(),
      sliderInput(ns("padj"),
                  "padj threshold (highlight)",
                  min = 0, max = 0.5, value = 0.05, step = 0.01),
      sliderInput(ns("lfc"),
                  "|log2FoldChange| threshold (highlight)",
                  min = 0, max = 5, value = 1, step = 0.1),
      textInput(ns("search"), "Gene search (table only)", value = ""),
      colourpicker_or_text(ns, "color_up",   "Up color",   "#c0392b"),
      colourpicker_or_text(ns, "color_down", "Down color", "#2980b9"),
      colourpicker_or_text(ns, "color_ns",   "NS color",   "#bdc3c7")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Table",
          br(),
          DT::dataTableOutput(ns("tbl"))
        ),
        tabPanel("Volcano",
          br(),
          plotOutput(ns("volcano"), height = "560px"),
          helpText("Dashed lines mark the current padj and |log2FC| thresholds.")
        )
      )
    )
  )
}

# Wrap colourInput if the package is available; otherwise fall back to a
# plain textInput so the app still runs without the extra dependency.
colourpicker_or_text <- function(ns, id, label, default) {
  if (requireNamespace("colourpicker", quietly = TRUE)) {
    colourpicker::colourInput(ns(id), label, value = default)
  } else {
    textInput(ns(id), paste0(label, " (hex)"), value = default)
  }
}

deServer <- function(id) {
  moduleServer(id, function(input, output, session) {

    data <- reactive({
      df <- load_with_default(input$file, "data/de_results.csv",
                              required_cols = c("gene", "log2FoldChange", "pvalue", "padj"))
      df$padj[is.na(df$padj)] <- 1  # treat missing padj as non-significant
      df
    })

    # Category label used by both the table and the volcano plot.
    labeled <- reactive({
      df <- data()
      sig <- df$padj <= input$padj & abs(df$log2FoldChange) >= input$lfc
      dir <- ifelse(df$log2FoldChange >= 0, "Up", "Down")
      df$category <- ifelse(sig, dir, "NS")
      df
    })

    # ---- Table ------------------------------------------------------------
    output$tbl <- DT::renderDataTable({
      df <- labeled()
      if (nzchar(input$search)) {
        df <- df %>% filter(grepl(input$search, gene, ignore.case = TRUE))
      }
      DT::datatable(df,
                    filter = "top",
                    options = list(pageLength = 15, scrollX = TRUE),
                    rownames = FALSE) %>%
        DT::formatSignif(columns = intersect(
          c("log2FoldChange", "pvalue", "padj", "baseMean", "lfcSE", "stat"),
          names(df)
        ), digits = 3)
    })

    # ---- Volcano ----------------------------------------------------------
    output$volcano <- renderPlot({
      df <- labeled()
      colors <- c("Up"   = input$color_up,
                  "Down" = input$color_down,
                  "NS"   = input$color_ns)
      p <- ggplot(df, aes(x = log2FoldChange, y = -log10(pvalue), color = category)) +
        geom_point(alpha = 0.55, size = 1.2) +
        scale_color_manual(values = colors, name = "") +
        geom_vline(xintercept = c(-input$lfc, input$lfc),
                   linetype = "dashed", color = "grey40")
      # Only draw the padj hline if at least one gene meets the threshold —
      # otherwise max() of an empty vector returns -Inf and the plot warns.
      passing_pvals <- df$pvalue[df$padj <= input$padj]
      if (length(passing_pvals) > 0 && any(!is.na(passing_pvals))) {
        p <- p + geom_hline(
          yintercept = -log10(max(passing_pvals, na.rm = TRUE)),
          linetype = "dashed", color = "grey40"
        )
      }
      p + labs(x = "log2 fold change",
               y = "-log10(pvalue)",
               title = sprintf("Volcano — padj <= %.2f, |log2FC| >= %.1f",
                               input$padj, input$lfc)) +
        app_theme()
    })
  })
}
