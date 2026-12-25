#' Shared iSNV frequency module UI
#'
#' @param id Module ID
#'
#' @export
mod_shared_isnv_frequency_ui <- function(id) {
  ns <- shiny::NS(id)

  shiny::sidebarLayout(
    sidebarPanel(
      shiny::sliderInput(
        ns("min_samples"),
        "Minimum samples sharing mutation",
        min = 2, max = 56, value = 7
      ),
      shiny::sliderInput(
        ns("max_samples"),
        "Maximum samples sharing mutation",
        min = 2, max = 56, value = 20
      ),
      shiny::sliderInput(
        ns("min_frequency"),
        "Minimum minor allele frequency (%)",
        min = 0, max = 50, value = 0
      ),
      shiny::sliderInput(
        ns("max_frequency"),
        "Maximum minor allele frequency (%)",
        min = 0, max = 50, value = 20
      ),
      shiny::checkboxInput(
        ns("show_synonymous"), "Synonymous", TRUE
      ),
      shiny::checkboxInput(
        ns("show_nonsynonymous"), "Non-synonymous", TRUE
      ),
      width = 3
    ),
    mainPanel(
      shiny::plotOutput(ns("plot"), height = "850px"),
      width = 8
    )
  )
}

#' Shared iSNV frequency module server
#'
#' @param id Module ID
#' @param data Reactive variant data
#' @param mode Frequency plot type
#' @param shared_threshold Sharing threshold
#'
#' @export
mod_shared_isnv_frequency_server <- function(
  id,
  data
) {
  shiny::moduleServer(id, function(input, output, session) {
    output$plot <- shiny::renderPlot(
      {
        df <- shiny::req(data())

        p <- plot_shared_isnv_frequency(
          df = df,
          min_samples = input$min_samples,
          max_samples = input$max_samples,
          min_frequency = input$min_frequency / 100,
          max_frequency = input$max_frequency / 100,
          show_synonymous = input$show_synonymous,
          show_nonsynonymous = input$show_nonsynonymous
        )

        p
      },
      height = 850
    )
  })
}
