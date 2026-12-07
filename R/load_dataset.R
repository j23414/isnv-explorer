#' Load iSNV dataset
#'
#' Load 3 files
#'  snp_data = variants in long format
#'  depth_data = alignment depth before filtering
#'  filtered_depth_data = alignment depth after filtering
#'
#' @param config List
#'   Must contain `snpfile`, `depthfile1`, and `depthfile1` entries.
#'
#' @return A list of data frames: snp_data, depth_data, and filtered_depth_data
#'
#' @examples
#' config <- DATASETS[[input$dataset]]
#' load_dataset(config)
#' )

load_dataset <- function(config) {

  # Load SNP data
  snp_data <- read_delim(config$snpfile, delim = "\t", na = character()) %>%
    mutate(
      CHROM_GENE = factor(CHROM_GENE,levels = CHROM_GENE_ORDER)
    ) %>%
    filter(minor_percentage <= 0.5)

  # Load total depth
  depth_data <- read_delim(config$depthfile1, delim = "\t", na = character()) %>%
    mutate(
      CHROM_GENE = factor(
        gsub(".*\\|", "", CHROM),
        levels = CHROM_GENE_ORDER
      ),
      Depth = case_when(Depth < 1 ~ 1, TRUE ~ Depth)
    )

  # Load filtered depth
  filtered_depth_data <- read_delim(
    config$depthfile2,
    delim = "\t",
    na = character()
  ) %>%
    mutate(
      CHROM_GENE = factor(
        gsub(".*\\|", "", CHROM),
        levels = CHROM_GENE_ORDER
      ),
      Depth = case_when(Depth < 1 ~ 1, TRUE ~ Depth)
    )

  list(
    snp_data = snp_data,
    depth_data = depth_data,
    filtered_depth_data = filtered_depth_data,
    mindepth=config$mindepth
  )
}
