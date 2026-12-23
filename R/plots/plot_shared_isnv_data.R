#' Prepare shared iSNV data
#'
#' Calculates the number of samples sharing each iSNV.
#'
#' @param df Variant data containing Sample, CHROM, POS, mutation,
#'   IsSynonymous, consensus, variant, majorAminoAcid,
#'   minorAminoAcid, CodonPosition, and VariantType.
#'
#' @return A list containing:
#'   - counts: Shared mutation counts.
#'   - variants: Original variant data.
#'
#' @keywords internal

prepare_shared_isnv_data <- function(df) {

  # Columns identifying a mutation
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

  # Count the number of unique samples sharing each mutation
  shared_counts <- df %>%
    dplyr::filter(VariantType == "SNP") %>%
    dplyr::distinct(
      Sample,
      dplyr::across(dplyr::all_of(mutation_cols))
    ) %>%
    dplyr::group_by(
      dplyr::across(dplyr::all_of(mutation_cols))
    ) %>%
    dplyr::summarise(
      n = dplyr::n_distinct(Sample),
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(n)) %>%
    dplyr::filter(n > 1) %>%
    dplyr::mutate(
      label_mut = paste0(consensus, POS, variant)
    )

  list(
    counts = shared_counts,
    variants = df
  )
}
