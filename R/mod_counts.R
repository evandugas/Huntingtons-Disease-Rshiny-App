# Counts tab module — counts matrix exploration.
#
# Expects a CSV with first column = gene ID, remaining columns = samples.
#
# Sub-tabs:
#   1. Summary       — samples, genes, n/% passing both filters
#   2. Diagnostics   — median vs variance + median vs #zeros (passing dark)
#   3. Heatmap       — clustered heatmap of passing genes (optional log)
#   4. PCA           — scatter of user-picked PCs with % variance explained

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
})

countsUI <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Normalized counts"),
      helpText("GSE64810 normalized counts are loaded by default. ",
               "Upload a CSV (first column = gene ID, remaining = samples) to replace."),
      fileInput(ns("file"), "Counts CSV (optional)", accept = c(".csv", ".tsv", ".txt")),
      tags$hr(),
      sliderInput(ns("var_pct"),
                  "Min variance percentile",
                  min = 0, max = 100, value = 50, step = 1,
                  post = "%"),
      sliderInput(ns("nz_samples"),
                  "Min non-zero samples",
                  min = 0, max = 100, value = 10, step = 1),
      tags$hr(),
      checkboxInput(ns("log_heatmap"), "log2-transform heatmap", TRUE),
      selectInput(ns("pc_x"), "PCA x-axis", choices = paste0("PC", 1:5), selected = "PC1"),
      selectInput(ns("pc_y"), "PCA y-axis", choices = paste0("PC", 1:5), selected = "PC2")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Summary", br(), tableOutput(ns("summary_tbl"))),
        tabPanel("Diagnostics",
          br(),
          fluidRow(
            column(6, plotOutput(ns("diag_var"),   height = "420px")),
            column(6, plotOutput(ns("diag_zeros"), height = "420px"))
          )
        ),
        tabPanel("Heatmap",
          br(),
          helpText("Heatmap of genes passing both filters. Limited to the top 500 ",
                   "most variable passing genes for legibility."),
          plotOutput(ns("heatmap"), height = "600px")
        ),
        tabPanel("PCA",
          br(),
          plotOutput(ns("pca"), height = "500px"),
          verbatimTextOutput(ns("pca_note"))
        )
      )
    )
  )
}

countsServer <- function(id) {
  moduleServer(id, function(input, output, session) {

    # ---- load + split into gene id / numeric matrix -----------------------
    data <- reactive({
      df <- load_with_default(input$file, "data/norm_counts.csv")
      validate(need(ncol(df) >= 3, "Counts file needs a gene column and at least two sample columns."))
      gene_col <- names(df)[1]
      mat <- as.matrix(df[, -1, drop = FALSE])
      rownames(mat) <- df[[gene_col]]
      storage.mode(mat) <- "numeric"
      list(mat = mat, gene_col = gene_col)
    })

    # When a new counts file loads, clamp the non-zero slider to the new
    # sample count. isolate() so we react only to data changes, not to the
    # slider itself (avoids a self-triggering observer).
    observe({
      d <- data()
      n <- ncol(d$mat)
      updateSliderInput(session, "nz_samples",
                        max = n,
                        value = min(isolate(input$nz_samples), n))
    })

    # ---- per-gene stats ---------------------------------------------------
    stats <- reactive({
      mat <- data()$mat
      tibble(
        gene    = rownames(mat),
        median  = matrixStats::rowMedians(mat),
        var     = matrixStats::rowVars(mat),
        nz      = rowSums(mat > 0),
        zeros   = rowSums(mat == 0)
      )
    })

    # ---- passing filter ---------------------------------------------------
    # A gene passes iff its variance is above the user's percentile AND it has
    # >= the threshold number of non-zero samples.
    passing <- reactive({
      s <- stats()
      var_threshold <- quantile(s$var, probs = input$var_pct / 100, na.rm = TRUE)
      s$pass <- s$var >= var_threshold & s$nz >= input$nz_samples
      s
    })

    # ---- Summary tab ------------------------------------------------------
    output$summary_tbl <- renderTable({
      mat <- data()$mat
      s   <- passing()
      n_pass <- sum(s$pass)
      n_tot  <- nrow(s)
      data.frame(
        Metric = c("Samples", "Total genes",
                   "Genes passing filter", "Genes filtered out"),
        Value  = c(
          as.character(ncol(mat)),
          as.character(n_tot),
          sprintf("%d (%.1f%%)", n_pass, 100 * n_pass / n_tot),
          sprintf("%d (%.1f%%)", n_tot - n_pass, 100 * (n_tot - n_pass) / n_tot)
        )
      )
    })

    # ---- Diagnostic plots -------------------------------------------------
    # Low-expression genes (median/variance == 0) are exactly the ones the
    # filter excludes, so we keep them on the plot using a small pseudocount
    # rather than dropping them before log10. That way the "filtered out"
    # cloud is actually visible.
    diag_base <- function(df, x, y, xlab, ylab, log_y = FALSE) {
      p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]], color = pass)) +
        geom_point(alpha = 0.6, size = 0.9) +
        scale_color_manual(values = c(`TRUE` = "#1f3a93", `FALSE` = "#cfd6e6"),
                           name = "Passes filter",
                           labels = c(`TRUE` = "Yes", `FALSE` = "No")) +
        scale_x_log10() +
        labs(x = xlab, y = ylab) +
        app_theme()
      if (log_y) p <- p + scale_y_log10()
      p
    }

    output$diag_var <- renderPlot({
      df <- passing()
      df$median <- df$median + 0.5
      df$var    <- df$var    + 0.5
      diag_base(df, "median", "var",
                "Median count (+0.5, log10)", "Variance (+0.5, log10)",
                log_y = TRUE) +
        ggtitle("Median vs Variance")
    })

    output$diag_zeros <- renderPlot({
      df <- passing()
      df$median <- df$median + 0.5
      diag_base(df, "median", "zeros",
                "Median count (+0.5, log10)", "Number of zero-count samples") +
        ggtitle("Median vs Number of zeros")
    })

    # ---- Heatmap ----------------------------------------------------------
    output$heatmap <- renderPlot({
      mat <- data()$mat
      s   <- passing()
      keep <- s$gene[s$pass]
      validate(need(length(keep) >= 2,
                    "Fewer than 2 genes pass the current filter — relax the sliders."))
      sub <- mat[keep, , drop = FALSE]
      # Keep the heatmap legible: top 500 most variable passing genes.
      if (nrow(sub) > 500) {
        top_idx <- order(matrixStats::rowVars(sub), decreasing = TRUE)[1:500]
        sub <- sub[top_idx, , drop = FALSE]
      }
      if (isTRUE(input$log_heatmap)) sub <- log2(sub + 1)
      pheatmap::pheatmap(sub,
                         show_rownames = FALSE,
                         scale = "row",
                         color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
                         main = sprintf("%d genes x %d samples", nrow(sub), ncol(sub)))
    })

    # ---- PCA --------------------------------------------------------------
    pca_fit <- reactive({
      mat <- data()$mat
      s   <- passing()
      sub <- mat[s$gene[s$pass], , drop = FALSE]
      validate(need(ncol(sub) >= 2 && nrow(sub) >= 2,
                    "Need at least 2 samples and 2 genes passing to run PCA."))
      # prcomp expects samples in rows.
      sub <- sub[matrixStats::rowVars(sub) > 0, , drop = FALSE]
      prcomp(t(sub), scale. = TRUE)
    })

    output$pca <- renderPlot({
      pr <- pca_fit()
      var_exp <- (pr$sdev^2) / sum(pr$sdev^2) * 100
      scores <- as.data.frame(pr$x)
      scores$sample <- rownames(scores)

      # Infer HD/Control from the GSE64810 sample-title prefix (C_xxxx / H_xxxx)
      # so the PCA shows group structure. Falls back to uniform color when the
      # uploaded data doesn't follow this convention.
      prefix <- substr(scores$sample, 1, 2)
      if (all(prefix %in% c("C_", "H_"))) {
        scores$condition <- ifelse(prefix == "H_", "HD", "Control")
      } else {
        scores$condition <- NA_character_
      }

      req(input$pc_x, input$pc_y)
      validate(need(input$pc_x %in% colnames(scores) &&
                     input$pc_y %in% colnames(scores),
                    "Selected PCs not available for this dataset."))

      xi <- as.integer(sub("PC", "", input$pc_x))
      yi <- as.integer(sub("PC", "", input$pc_y))

      p <- if (any(!is.na(scores$condition))) {
        ggplot(scores, aes(x = .data[[input$pc_x]], y = .data[[input$pc_y]],
                           color = condition, label = sample)) +
          geom_point(size = 2.5, alpha = 0.85) +
          scale_color_manual(values = c(Control = "#1f3a93", HD = "#c0392b"),
                             name = "Condition")
      } else {
        ggplot(scores, aes(x = .data[[input$pc_x]], y = .data[[input$pc_y]],
                           label = sample)) +
          geom_point(size = 2.5, color = "#1f3a93", alpha = 0.8)
      }

      p +
        labs(
          x = sprintf("%s (%.1f%%)", input$pc_x, var_exp[xi]),
          y = sprintf("%s (%.1f%%)", input$pc_y, var_exp[yi]),
          title = "PCA of filtered counts"
        ) +
        app_theme()
    })

    output$pca_note <- renderText({
      pr <- pca_fit()
      var_exp <- (pr$sdev^2) / sum(pr$sdev^2) * 100
      paste0("Variance explained by first 5 PCs: ",
             paste0(sprintf("PC%d=%.1f%%", 1:min(5, length(var_exp)),
                            var_exp[1:min(5, length(var_exp))]), collapse = ", "))
    })
  })
}
