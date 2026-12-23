#' Plot frequencies of shared iSNVs
#'
#' Shows the minor variant frequencies of mutations shared
#' across samples.
#'
#' @param df Variant data in long format.
#' @param shared_threshold Minimum number of samples defining
#'   highly shared mutations.
#' @param mode Plot type:
#'   - "all": All mutations shared by more than the threshold.
#'   - "nonsynonymous": Non-synonymous mutations shared by
#'     more than the threshold.
#'   - "low_shared_nonsynonymous": Non-synonymous mutations
#'     shared by more than one and at most the threshold.
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' plot_shared_isnv_frequency(
#'   df = minor_variants_data,
#'   shared_threshold = 7,
#'   mode = "nonsynonymous"
#' )
#' }

plot_shared_isnv_frequency <- function(
    df,
    min_samples = 2,
    max_samples = Inf,
    min_frequency = 0,
    max_frequency = 0.5,
    show_synonymous = TRUE,
    show_nonsynonymous = TRUE
) {

  mutation_cols <- c(
    "CHROM",
    "POS",
    "mutation",
    "IsSynonymous",
    "consensus",
    "variant",
    "majorAminoAcid",
    "minorAminoAcid",
    "CodonPosition"
  )

  # Calculate shared mutation counts
  shared_counts <- prepare_shared_isnv_data(df)$counts

  # Select mutations based on sharing threshold
  shared_mutations <- shared_counts %>%
    dplyr::filter(
      n >= min_samples,
      n <= max_samples
    )

  # Select mutation types
  selected_types <- character()

  if (show_synonymous) {
    selected_types <- c(selected_types, "Synonymous")
  }

  if (show_nonsynonymous) {
    selected_types <- c(selected_types, "Non-Synonymous")
  }

  shared_mutations <- shared_mutations %>%
    dplyr::filter(IsSynonymous %in% selected_types)

  # Retrieve original variant frequencies
  frequency_data <- df %>%
    dplyr::semi_join(
      shared_mutations,
      by = mutation_cols
    ) %>%
    dplyr::filter(
      minor_percentage >= min_frequency,
      minor_percentage <= max_frequency
    )

  # Choose x-axis based on selected mutation types
  if (show_synonymous && show_nonsynonymous) {

    frequency_data <- frequency_data %>%
      dplyr::mutate(
        label_mut = paste0(consensus, POS, variant)
      )

    x_col <- "label_mut"
    x_label <- "iSNV"

  } else {

    frequency_data <- frequency_data %>%
      dplyr::mutate(
        label_aa_mut = paste0(
          majorAminoAcid,
          CodonPosition,
          minorAminoAcid
        )
      )

    x_col <- "label_aa_mut"
    x_label <- "Amino acid change"
  }

  # Plot
  p <- ggplot2::ggplot(
    frequency_data,
    ggplot2::aes(
      x = .data[[x_col]],
      y = minor_percentage
    )
  ) +
    ggplot2::geom_boxplot() +
    ggplot2::facet_wrap(
      ~CHROM,
      scales = "free",
      ncol = 3
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5
      )
    ) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(
      x = x_label,
      y = "Minor allele frequency",
      title = "Frequency of shared iSNVs"
    )

  p
}
