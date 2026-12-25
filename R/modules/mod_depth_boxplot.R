#' UI for plotting iSNV and depth along the genome
#'
#' Plot iSNV along the genome where height = percentage
#'
#' @param id Character string containing ID
#'
#' @return A depth_boxplot_plot object
#'
#' @examples
#' mod_depth_by_sample_ui("depth")
mod_depth_boxplot_ui <- function(id) {
  ns <- NS(id)

  tagList(
    plotlyOutput(ns("depth_boxplot_plot"))
  )
}

#' Server for plotting iSNV and depth along the genome
#'
#' Plot iSNV along the genome where height = percentage
#'
#' @param id Character string of id.
#' @param selected_dataset
#' @param
#' @param mindepth Minimum depth threshold to display as a horizontal line.
#'
#' @return A ggplot object showing sequencing depth and minor variants. Can be passed to ggplotly
#'
#' @examples
#' mod_depth_by_sample_server(...)
mod_depth_boxplot_server <- function(
  id,
  selected_dataset
) {
  moduleServer(id, function(input, output, session) {
    output$depth_boxplot_plot <- renderPlotly({
      depth_window <- 100
      dataset <- selected_dataset()
      filtered_depth_data <- dataset$filtered_depth_data

      # Group by depth window, calculate average depth in that window
      cdata <- filtered_depth_data %>%
        unique(.) %>%
        mutate(
          group = floor(POS / depth_window) * depth_window
        ) %>%
        group_by(Sample, CHROM_GENE, group) %>%
        summarize(
          average_depth = mean(Depth, na.rm = TRUE)
        ) %>%
        ungroup(.)


      # Plot
      p <- plot_depth_boxplot(df = cdata, mindepth = dataset$mindepth, depth_window = depth_window) +
        # Then append plotly specific annotations
        aes(text = paste0(
          "Sample: ", Sample,
          "<br>CHROM: ", CHROM_GENE,
          "<br>Average Depth: ", average_depth
        ))

      ggplotly(p, tooltip = "text", height = 600)
    })
  })
}
