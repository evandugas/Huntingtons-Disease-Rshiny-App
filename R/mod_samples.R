# Samples tab module — sample information exploration.
#
# Sub-tabs:
#   1. Summary  — per-column type + mean(sd) or distinct values
#   2. Table    — sortable DT of the full matrix
#   3. Plots    — histogram / density / violin with column + group pickers

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(DT)
  library(dplyr)
  library(tibble)
})

samplesUI <- function(id) {
  ns <- NS(id)
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Sample information"),
      helpText("GSE64810 sample metadata is loaded by default. ",
               "Upload a CSV to replace it."),
      fileInput(ns("file"), "Sample info CSV (optional)", accept = c(".csv", ".tsv", ".txt")),
      tags$hr(),
      conditionalPanel(
        condition = sprintf("output['%s'] == true", ns("loaded")),
        uiOutput(ns("plot_controls"))
      )
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Summary",
          br(),
          uiOutput(ns("summary_header")),
          DT::dataTableOutput(ns("summary_tbl"))
        ),
        tabPanel("Table",
          br(),
          DT::dataTableOutput(ns("data_tbl"))
        ),
        tabPanel("Plots",
          br(),
          plotOutput(ns("plot"), height = "500px")
        )
      )
    )
  )
}

samplesServer <- function(id) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    data <- reactive({
      load_with_default(input$file, "data/sample_info.csv")
    })

    # Flag used by the UI conditionalPanel. Always TRUE because the bundled
    # default guarantees data exists on startup.
    output$loaded <- reactive({ TRUE })
    outputOptions(output, "loaded", suspendWhenHidden = FALSE)

    # ---- Summary tab ------------------------------------------------------
    output$summary_header <- renderUI({
      df <- data()
      tagList(
        tags$p(strong("Rows: "), nrow(df), "  |  ",
               strong("Columns: "), ncol(df))
      )
    })

    output$summary_tbl <- DT::renderDataTable({
      df <- data()
      tibble(
        `Column Name`                 = names(df),
        Type                          = vapply(df, col_type_label, character(1)),
        `Mean (sd) or Distinct Values`= vapply(df, col_summary,    character(1))
      ) %>%
        DT::datatable(options = list(pageLength = 25, dom = "t"),
                      rownames = FALSE)
    })

    # ---- Table tab --------------------------------------------------------
    output$data_tbl <- DT::renderDataTable({
      DT::datatable(data(),
                    filter = "top",
                    options = list(pageLength = 15, scrollX = TRUE),
                    rownames = FALSE)
    })

    # ---- Plots tab --------------------------------------------------------
    # Build the column pickers once the data is loaded.
    output$plot_controls <- renderUI({
      df <- data()
      num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
      cat_cols <- setdiff(names(df), num_cols)
      tagList(
        selectInput(ns("var"), "Variable to plot (numeric)",
                    choices = num_cols,
                    selected = if (length(num_cols)) num_cols[1]),
          selectInput(ns("group"), "Group by (categorical)",
                      choices = c("(none)", cat_cols),
                      selected = "(none)"),
          radioButtons(ns("plot_type"), "Plot type",
                       choices = c("Histogram" = "hist",
                                   "Density"   = "density",
                                   "Violin"    = "violin"),
                       selected = "hist", inline = TRUE),
          sliderInput(ns("bins"), "Histogram bins", min = 5, max = 80, value = 30)
      )
    })

    output$plot <- renderPlot({
      df <- data()
      req(input$var)
      validate(need(input$var %in% names(df), "Pick a variable."))
      grp <- if (isTruthy(input$group) && input$group != "(none)") input$group else NULL

      p <- ggplot(df, aes(x = .data[[input$var]]))
      if (!is.null(grp)) {
        p <- ggplot(df, aes(x = .data[[input$var]], fill = .data[[grp]],
                             color = .data[[grp]]))
      }

      p <- switch(input$plot_type,
        hist    = p + geom_histogram(bins = input$bins, alpha = 0.6,
                                     position = "identity"),
        density = p + geom_density(alpha = 0.4),
        violin  = {
          if (is.null(grp)) {
            ggplot(df, aes(x = "", y = .data[[input$var]])) +
              geom_violin(fill = "steelblue", alpha = 0.6) +
              geom_jitter(width = 0.1, alpha = 0.5) +
              xlab("")
          } else {
            ggplot(df, aes(x = .data[[grp]], y = .data[[input$var]],
                           fill = .data[[grp]])) +
              geom_violin(alpha = 0.6) +
              geom_jitter(width = 0.1, alpha = 0.5)
          }
        }
      )

      p + app_theme() + labs(title = paste(input$var))
    })
  })
}
