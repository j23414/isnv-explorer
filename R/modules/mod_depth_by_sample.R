#' UI for plotting iSNV and depth along the genome
#'
#' Plot iSNV along the genome where height = percentage
#'
#' @param id Character string containing ID
#'
#' @return A depth_plot object
#'
#' @examples
#' mod_depth_by_sample_ui('depth')
mod_depth_by_sample_ui <- function(id) {

  ns <- NS(id)

  tagList(
    plotlyOutput(ns("depth_plot"))
  )

}

#' Server for plotting iSNV and depth along the genome
#'
#' Plot iSNV along the genome where height = percentage
#'
#' @param id Character string of id.
#' @param selected_dataset
#' @param sample_data
#' @param single_sample
#' @param mindepth Minimum depth threshold to display as a horizontal line.
#'
#' @return A ggplot object showing sequencing depth and minor variants. Can be passed to ggplotly
#'
#' @examples
#' mod_depth_by_sample_server(...)
mod_depth_by_sample_server <- function(
    id,
    selected_dataset,
    sample_data,
    single_sample,
    mindepth
) {

  moduleServer(id, function(input, output, session) {

    output$depth_plot <- renderPlotly({
      variants <- sample_data()

      if (is.null(single_sample())) {

        p <- variants %>%
          ggplot(aes(
            x = POS,
            y = minor_percentage,
            color = IsSynonymous,
            text = paste0(
              "Sample: ", Sample,
              "<br>CHROM: ", CHROM,
              "<br>Position: ", POS,
              "<br>Mutation: ", mutation,
              "<br>Frequency: ",
              scales::percent(minor_percentage),
              "<br>Gene: ", Gene,
              "<br>Codon Position: ", CodonPosition,
              "<br>Codon: ", minorCodon,
              "<br>Amino acid: ", minorAminoAcid
            )
          )) +
          geom_point(size = 1) +
          facet_wrap(~ CHROM_GENE, ncol = 1, scale="free_x") +
          theme_bw() +
          labs(x = "Genomic position", y = "iSNV frequency", color = "Mutation type")

        return(ggplotly(p, tooltip = "text", width=800, height=800))
      }

      # ----------------------------------------------------------
      # SINGLE SAMPLE
      # ----------------------------------------------------------

      sample_name <- single_sample()
      dataset <- selected_dataset()

      sample_depth <- dataset$depth_data %>%
        filter(Sample == sample_name)

      filtered_sample_depth <- dataset$filtered_depth_data %>%
        filter(Sample == sample_name)

      # Use only variants from this sample
      sample_variants <- variants %>%
        filter(Sample == sample_name)

      p <- plot_variants_and_depth(
        sample_name,
        sample_depth,
        filtered_sample_depth,
        sample_variants,
        mindepth = mindepth
      )

      ggplotly(p, tooltip = "text", width=800, height=600)
    })
  })

}
