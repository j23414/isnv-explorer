
# ============================================================
# Global configurations
# ============================================================

CHROM_GENE_ORDER <- c("PB2", "PB1", "PA", "HA", "MP", "NA", "NP", "NS")

DATASETS <- list(
  "Malin (100 threshhold)" = list(
    snpfile = "data/malin/sample_variants_results_100000_0100.tsv",
    depthfile1 = "data/malin/combined_depth.tsv",
    depthfile2 = "data/malin/combined_depth2.tsv",
    documentation = "57 influenza samples",
    mindepth = 100,
    metadata = "data/malin/metadata.tsv",
    annotations = "age,onset"
  ),
  "Malin (1000 threshhold)" = list(
    snpfile = "data/malin/sample_variants_results_100000_1000.tsv",
    depthfile1 = "data/malin/combined_depth.tsv",
    depthfile2 = "data/malin/combined_depth2.tsv",
    mindepth = 1000,
    metadata = "data/malin/metadata.tsv",
    annotations = "age,onset"
  ),
  "McCrone 2016 Known SNVs" = list(
    snpfile = "data/mccrone2016/mccrone2016-variants.tsv",
    depthfile1 = "data/mccrone2016/mccrone2016-results-depth.tsv",
    depthfile2 = "data/mccrone2016/mccrone2016-results-depth-2.tsv",
    mindepth = 1000
  ),
  "McCrone 2018 Household Study" = list(
    snpfile = "data/mccrone/processed_variants.tsv",
    depthfile1 = "data/mccrone/results-depth.tsv",
    depthfile2 = "data/mccrone/results-depth.tsv",
    mindepth = 1000
  )
)

mindepth=100