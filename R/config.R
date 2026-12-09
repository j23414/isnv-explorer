
# ============================================================
# Global configurations
#
# Each iSNV dataset can be a collection a files and documentation
#   1) SNP file - required! Necessary to view any SNPs (SNVs)
#   2) Depth file - optional, from samtools depth, can provide two from pre and post filtering
#   3) Metadata file - optional, can help group the samples by metadata (e.g. age, vaccination status, geolocation)
#   4) mindepth - will draw the mindepth threshold line on the depth panel, for calling a SNV
#   5) documentation - optional text description of the dataset that will be appended to the header card, could be a separate MD file
# ============================================================

CHROM_GENE_ORDER <- c("PB2", "PB1", "PA", "HA", "MP", "NA", "NP", "NS")

DATASETS <- list(
  "Malin (100 threshhold)" = list(
    snpfile = "data/malin/sample_variants_results_100000_0100.tsv", # <- Required
    depthfile1 = "data/malin/combined_depth.tsv", # optional
    depthfile2 = "data/malin/combined_depth2.tsv", # optional
    documentation = "57 influenza samples",
    mindepth = 100,
    metadata = "data/malin/metadata.tsv", # Optional
    annotations = "age,onset"
  ),
  "Malin (1000 threshhold)" = list(
    snpfile = "data/malin/sample_variants_results_100000_1000.tsv",
    depthfile1 = "data/malin/combined_depth.tsv",
    depthfile2 = "data/malin/combined_depth2.tsv",
    mindepth = 1000,
    metadata = "data/malin/metadata.tsv", # First column is always Sample ID, regardless of the column name
    annotations = "age,onset" # (_sample, accession, sample id, -> 1st column) # Auto populate metadata columns in drop down for heatmap
  ),
  "McCrone 2016 Known SNVs" = list(
    snpfile = "data/mccrone2016/mccrone2016-variants.tsv",
    depthfile1 = "data/mccrone2016/mccrone2016-results-depth.tsv",
    depthfile2 = "data/mccrone2016/mccrone2016-results-depth-2.tsv",
    mindepth = 1000,
    documentation = "https://doi.org/10.1128/jvi.00667-16"
  ),
  "McCrone 2018 Household Study" = list(
    snpfile = "data/mccrone/processed_variants.tsv",
    depthfile1 = "data/mccrone/results-depth.tsv",
    depthfile2 = "data/mccrone/results-depth.tsv",
    mindepth = 1000,
    documentation = "https://doi.org/10.7554/eLife.35962"
  )
)

mindepth=100