
# R/modules/mod_genome.R

mod_genome_ui <- function(id) {
  ns <- NS(id)

  tagList(
    plotlyOutput(
      ns("genome_plot"),
      width = "100%",
      height = "calc(100vh - 180px)"
    )
  )
}


mod_genome_server <- function(id, sample_data, single_sample) {

  moduleServer(id, function(input, output, session) {

    output$genome_plot <- renderPlotly({

      variants <- sample_data()

      # Your existing genome plotting code goes here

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
