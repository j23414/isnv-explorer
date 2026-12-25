#' Plot variants and sequencing depth for a sample
#'
#' Creates a ggplot showing total sequencing depth, filtered sequencing
#' depth, and minor variants across one or more genome segments.
#'
#' @param samplename Character string containing the sample name.
#' @param depth_total Data frame containing sequencing depth before filtering.
#'   Must contain `POS` and `Depth` columns.
#' @param depth_filtered Data frame containing sequencing depth after filtering
#'   (e.g., primer trimming, duplicate removal, and base-quality filtering).
#'   Must contain `POS` and `Depth` columns.
#' @param sample_variants Data frame containing major and minor variants for the sample.
#'   Must contain the columns `POS`, `minor_percentage`, `IsSynonymous`,
#'   `mutation`, `Gene`, `minorCodon`, and `minorAminoAcid`.
#' @param mindepth Minimum depth threshold to display as a horizontal line.
#'
#' @return A ggplot object showing sequencing depth and minor variants. Can be passed to ggplotly
#'
#' @examples
#' plot_boxplot_depth(
#'   samplename = "sample_001",
#'   depth_total = depth_total,
#'   depth_filtered = depth_filtered,
#'   sample_variants = sample_variants, # for sample_001
#'   mindepth = 1000
#' )
plot_depth_boxplot <- function(df, mindepth = 100, depth_window = 100) {
  sample_num <- length(unique(df$Sample))

  p <- df %>%
    ggplot2::ggplot(., aes(x = factor(group), y = average_depth)) +
    geom_boxplot() +
    scale_y_log10() +
    geom_hline(yintercept = mindepth, linetype = "dashed", color = "red") +
    facet_wrap(~CHROM_GENE, scales = "free_x", nrow = 2) +
    labs(
      y = paste0("Mean depth per ", depth_window, "bp window"), x = "Genomic position",
      title = paste0("Read depth across genome (", sample_num, " samples)")
    ) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

  p
}
