#' Plot shared iSNV counts
#'
#' Shows the number of samples sharing each iSNV across genome segments.
#'
#' @param df Variant data in long format.
#' @param shared_threshold Minimum number of samples required
#'   for a mutation to receive a text label.
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_shared_isnv_count(
#'   df = minor_variants_data,
#'   shared_threshold = 7
#' )
#' }

plot_shared_isnv_count <- function(
    df,
    shared_threshold = 7
) {

  shared_data <- prepare_shared_isnv_data(df)$counts

  p <- ggplot2::ggplot(
    shared_data,
    ggplot2::aes(
      x = POS,
      y = n,
      color = IsSynonymous
    )
  ) +
    ggplot2::geom_point() +
    ggrepel::geom_text_repel(
      data = dplyr::filter(
        shared_data,
        n > shared_threshold
      ),
      ggplot2::aes(label = label_mut),
      show.legend = FALSE
    ) +
    ggplot2::theme_bw() +
    ggplot2::expand_limits(y = 0) +
    ggplot2::facet_wrap(~CHROM) +
    ggplot2::labs(
      x = "Genomic position",
      y = "Shared",
      color = "Mutation type",
      title = "iSNV shared across how many samples"
    )

  p
}
