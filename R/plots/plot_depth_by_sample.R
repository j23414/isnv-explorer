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
#' plot_variants_and_depth(
#'   samplename = "sample_001",
#'   depth_total = depth_total,
#'   depth_filtered = depth_filtered,
#'   sample_variants = sample_variants, # for sample_001
#'   mindepth = 1000
#' )

plot_variants_and_depth <- function(samplename, depth_total, depth_filtered, sample_variants, mindepth = 1000){
  labels <- setNames(depth_total$CHROM, depth_total$CHROM_GENE)
  p <- ggplot2::ggplot() +
    # Depth
    ggplot2::geom_line(data = depth_filtered,
                       ggplot2::aes(x = POS, y = Depth),
                       color = "#D5DDE0") +
    ggplot2::geom_line(data = depth_total,
                       aes(x = POS, y = Depth),
                       color = "#71838C") +
    # iSNVs
    ggplot2::geom_point(
      data = sample_variants,
      ggplot2::aes(
        x = POS,
        # Put iSNVs in the lower portion of the depth plot
        y = (
          max(log10(depth_total$Depth), na.rm = TRUE) / 4 +
            minor_percentage *
            max(log10(depth_total$Depth), na.rm = TRUE) / 2
        )^8,
        color = IsSynonymous,
        text = paste0(
          "CHROM: ", CHROM,
          "<br>Position: ", POS,
          "<br>Mutation: ", mutation,
          "<br>Frequency: ", scales::percent(minor_percentage),
          "<br>Gene: ", Gene,
          "<br>Codon Position: ", CodonPosition,
          "<br>Codon: ", minorCodon,
          "<br>Amino acid: ", minorAminoAcid
        )
      ),
      size = 2
    ) +
    ggplot2::facet_wrap(~ CHROM_GENE, scales = "free", ncol = 2, labeller = labeller(CHROM_GENE = labels)) +
    ggplot2::geom_hline(yintercept = mindepth,
                        linetype = "dashed",
                        color = "red") +
    ggplot2::scale_y_log10() +
    ggplot2::labs(
      title = paste("Sample:", samplename),
      x = "Position",
      y = "Depth",
      color = "Mutation type"
    ) +
    ggplot2::theme_bw()

  p
}