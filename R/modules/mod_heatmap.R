#' UI for plotting iSNV and depth along the genome
#'
#' Plot iSNV along the genome where height = percentage
#'
#' @param id Character string containing ID
#'
#' @return A depth_boxplot_plot object
#'
#' @examples
#' mod_depth_by_sample_ui('depth')
mod_heatmap_ui <- function(id) {

  ns <- NS(id)

  tagList(
    plotlyOutput(ns("heatmap_plot"))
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
mod_heatmap_server <- function(
    id,
    selected_dataset
) {

  moduleServer(id, function(input, output, session) {

    output$heatmap_plot <- renderPlotly({
      minimum_frequency = 0.005
      dataset <- selected_dataset()
      variants <- dataset$snp_data

      isnv_normalized <- variants %>%
        # Count iSNVs
        dplyr::filter(
          minor_percentage > minimum_frequency
        ) %>%
        dplyr::distinct(Sample, CHROM_GENE, name = "n_isnv") %>%
        dplyr::count(Sample, CHROM_GENE, name = "n_isnv") %>%
        tidyr::complete(
          Sample,
          CHROM_GENE,
          fill=list(n_isnv=0)
        ) %>%
        dplyr::mutate(
          isnv_per_kb = case_when(
          grepl("PB2", CHROM_GENE) ~ n_isnv/2.3,
          grepl("PB1", CHROM_GENE) ~ n_isnv/2.3,
          grepl("PA", CHROM_GENE) ~ n_isnv/2.1,
          grepl("HA", CHROM_GENE) ~ n_isnv/1.7,
          grepl("NP", CHROM_GENE) ~ n_isnv/1.4,
          grepl("NA", CHROM_GENE) ~ n_isnv/1.4,
          grepl("MP", CHROM_GENE) ~ n_isnv/0.9,
          grepl("NS", CHROM_GENE) ~ n_isnv/0.7
          )
        )

    heatmap_data <- isnv_normalized %>%
      dplyr::select(CHROM_GENE, Sample, isnv_per_kb) %>%
      tidyr::pivot_wider(
        names_from = Sample,
        values_from = isnv_per_kb,
        values_fill = 0
      )

    heatmap_df <- heatmap_data %>%
      column_to_rownames("CHROM_GENE")

    heatmap_matrix <- heatmap_df %>%
    as.matrix()


    heatmap_colors <- colorRampPalette(c("#FFFF99", "#FDBB45", "#C45A91", "#5E3C80", "#333333"))(100)

    # Redo using ggplot
    sample_clustering <- hclust(
      dist(t(heatmap_matrix), method = "euclidean"),
      method = "complete"
    )

    sample_order <- colnames(heatmap_matrix)[sample_clustering$order]

    heatmap_long <- heatmap_data %>%
      pivot_longer(.,cols=c(-CHROM_GENE), names_to="Sample", values_to = "isnv_per_kb") %>%
      mutate(
        Sample = factor(Sample, levels = sample_order),
        CHROM_GENE = factor(
          CHROM_GENE,
          levels = rev(rownames(heatmap_matrix))
        )
      )

    p <- ggplot(heatmap_long, aes(x = Sample,y = CHROM_GENE,fill = isnv_per_kb)) +
      geom_tile(color = "grey90",linewidth = 0.3) +
      scale_fill_gradientn(colors = heatmap_colors,breaks = c(0, 1, 2, 3),name = "iSNVs per kb") +
      labs(title = "iSNV counts per kb by sample and segment", x = NULL, y = NULL) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
        axis.text.y = element_text(size = 10),
        panel.grid = element_blank()
      )

      ggplotly(p)
    })
  })

}
