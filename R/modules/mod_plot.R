#' Generic plot module UI
#'
#' @param id Module ID
#' @param height Plot height
#'
#' @export
mod_plot_ui <- function(id, height = "650px") {
  ns <- shiny::NS(id)

  plotly::plotlyOutput(
    ns("plot"),
    height = height
  )
}


#' Generic plot module server
#'
#' @param id Module ID
#' @param data Reactive data frame
#' @param plot_fn Plotting function
#' @param plot_args Additional arguments passed to plot_fn
#' @param tooltip Plotly tooltip configuration
#'
#' @export
mod_plot_server <- function(
    id,
    data,
    plot_fn,
    plot_args = list(),
    tooltip = "all"
) {

  shiny::moduleServer(id, function(input, output, session) {

    output$plot <- plotly::renderPlotly({

      df <- shiny::req(data())

      p <- do.call(
        plot_fn,
        c(list(df = df), plot_args)
      )

      plotly::ggplotly(
        p,
        tooltip = tooltip
      )
    })
  })
}