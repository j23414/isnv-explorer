#' Plot heatmap for all samples
#'
#' Creates a ggplot heatmap showing iSNV counts per kb
#' across samples and influenza genome segments.
#'
#' @param df Data frame in long format containing the following columns:
#'   - `Sample`: Sample identifier.
#'   - `CHROM_GENE`: Genome segment/gene identifier.
#'   - `isnv_per_kb`: Numeric iSNV count per kb.
#'
#'   Each row represents one sample and genome segment combination.
#'
#' @return A ggplot object showing the heatmap. Can be converted
#'   to an interactive plot using `ggplotly()`.
#'
#' @examples
#' \dontrun{
#' p <- plot_heatmap(df)
#' plotly::ggplotly(p)
#' }
plot_heatmap <- function(df, heatmap_colors) {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = Sample, y = CHROM_GENE, fill = isnv_per_kb)) +
    ggplot2::geom_tile(color = "grey90", linewidth = 0.3) +
    ggplot2::scale_fill_gradientn(colors = heatmap_colors, breaks = c(0, 1, 2, 3), name = "iSNVs per kb") +
    ggplot2::labs(title = "iSNV counts per kb by sample and segment", x = NULL, y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
      axis.text.y = ggplot2::element_text(size = 10),
      panel.grid = ggplot2::element_blank()
    )
  p
}
