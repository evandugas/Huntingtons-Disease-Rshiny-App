# GSEA tab module — fgsea results exploration.
#
# Expects a CSV with fgsea columns: pathway, pval, padj, NES, size, leadingEdge.
#
# Sub-tabs:
#   1. Top Results — slider to pick top N by padj, NES barplot
#   2. Table       — padj slider + NES radio (all/pos/neg) + download
#   3. Scatter     — NES vs -log10(padj), below-threshold sets greyed out

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(DT)
})

gseaUI <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Gene Set Enrichment"),
      helpText("fgsea results (MSigDB Hallmark, HD vs Control log2FC ranking) ",
               "are loaded by default. Upload a CSV (columns: pathway, padj, NES) to replace."),
      fileInput(ns("file"), "fgsea CSV (optional)", accept = c(".csv", ".tsv", ".txt"))
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Top Results",
          br(),
          sliderInput(ns("top_n"),
                      "Top N pathways (by adjusted p-value)",
                      min = 5, max = 50, value = 15, step = 1),
          plotOutput(ns("bar"), height = "600px",
                     click = ns("bar_click")),
          helpText("Click a bar to show that pathway's full row below."),
          tags$strong("Selected pathway:"),
          verbatimTextOutput(ns("bar_click_info"))
        ),
        tabPanel("Table",
          br(),
          fluidRow(
            column(4, sliderInput(ns("tbl_padj"), "padj threshold",
                                  min = 0, max = 1, value = 0.25, step = 0.01)),
            column(4, radioButtons(ns("nes_dir"), "NES direction",
                                   choices = c("All" = "all",
                                               "Positive" = "pos",
                                               "Negative" = "neg"),
                                   selected = "all", inline = TRUE)),
            column(4, downloadButton(ns("dl"), "Download filtered table"))
          ),
          DT::dataTableOutput(ns("tbl"))
        ),
        tabPanel("Scatter",
          br(),
          sliderInput(ns("scat_padj"), "padj threshold for color",
                      min = 0, max = 1, value = 0.25, step = 0.01),
          plotOutput(ns("scatter"), height = "560px")
        )
      )
    )
  )
}

gseaServer <- function(id) {
  moduleServer(id, function(input, output, session) {

    data <- reactive({
      load_with_default(input$file, "data/fgsea_results.csv",
                        required_cols = c("pathway", "padj", "NES"))
    })

    # ---- Top Results barplot ---------------------------------------------
    # Shared reactive so the click handler below can map a click's y-coordinate
    # back to the pathway row displayed in the bar.
    top_df <- reactive({
      data() %>%
        arrange(padj) %>%
        slice_head(n = input$top_n) %>%
        mutate(pathway = factor(pathway, levels = rev(pathway)),
               direction = ifelse(NES >= 0, "Positive", "Negative"))
    })

    output$bar <- renderPlot({
      df <- top_df()
      ggplot(df, aes(x = NES, y = pathway, fill = direction)) +
        geom_col() +
        scale_fill_manual(values = c(Positive = "#c0392b", Negative = "#2980b9"),
                          name = "NES sign") +
        labs(x = "Normalized Enrichment Score", y = NULL,
             title = paste("Top", input$top_n, "pathways by adjusted p-value")) +
        app_theme()
    })

    # Map a click's y-coord (continuous in ggplot discrete axis: 1..N, bottom
    # to top) back to the factor level at that position.
    output$bar_click_info <- renderPrint({
      click <- input$bar_click
      if (is.null(click)) {
        cat("(none)")
        return(invisible())
      }
      df <- top_df()
      lvls <- levels(df$pathway)
      idx <- round(click$y)
      if (is.na(idx) || idx < 1 || idx > length(lvls)) {
        cat("(click on a bar)")
        return(invisible())
      }
      pw <- lvls[idx]
      row <- df[df$pathway == pw, , drop = FALSE]
      row$pathway <- as.character(row$pathway)
      # Drop the list-column leadingEdge if present (print long and ugly).
      row <- row[, !vapply(row, is.list, logical(1)), drop = FALSE]
      print(t(row))
    })

    # ---- Table ------------------------------------------------------------
    filtered_tbl <- reactive({
      df <- data() %>% filter(padj <= input$tbl_padj)
      if (input$nes_dir == "pos") df <- df %>% filter(NES > 0)
      if (input$nes_dir == "neg") df <- df %>% filter(NES < 0)
      df
    })

    output$tbl <- DT::renderDataTable({
      DT::datatable(filtered_tbl(),
                    filter = "top",
                    options = list(pageLength = 15, scrollX = TRUE),
                    rownames = FALSE) %>%
        DT::formatSignif(columns = intersect(
          c("pval", "padj", "NES", "ES"), names(filtered_tbl())
        ), digits = 3)
    })

    output$dl <- downloadHandler(
      filename = function() paste0("fgsea_filtered_", Sys.Date(), ".csv"),
      content  = function(file) readr::write_csv(filtered_tbl(), file)
    )

    # ---- Scatter ----------------------------------------------------------
    output$scatter <- renderPlot({
      # Floor padj away from zero so -log10 stays finite — fgsea can return
      # exactly 0 for the most significant pathways depending on permutation count.
      df <- data() %>%
        mutate(sig = padj <= input$scat_padj,
               padj_plot = pmax(padj, .Machine$double.eps))
      ggplot(df, aes(x = NES, y = -log10(padj_plot), color = sig)) +
        geom_point(alpha = 0.75, size = 1.8) +
        scale_color_manual(values = c(`TRUE` = "#c0392b", `FALSE` = "#bdc3c7"),
                          name = paste0("padj <= ", input$scat_padj),
                          labels = c(`TRUE` = "Yes", `FALSE` = "No")) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
        labs(x = "NES", y = "-log10(padj)") +
        app_theme()
    })
  })
}
