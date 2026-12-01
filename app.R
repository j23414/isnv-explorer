library(shiny)
library(dplyr)
library(readr)
library(ggplot2)
library(plotly)
library(DT)
library(bslib)

source("R/plots/plot_depth_by_sample.R")

# ============================================================
# UI
# ============================================================

ui <- fluidPage(
  title="iSNV Explorer",
  titlePanel("iSNV Explorer"),
  #includeMarkdown("intro.md"),
  p("Explore intrahost single nucleotide variants across samples. Use the tabs below to visualize sequencing depth, genome-wide variation, and codon usage."),
  p("Host Microbe Interaction Dept. at St Jude Children's Research Hospital."),
  selectInput(
    inputId = "dataset",
    label = "Select iSNV Dataset:",
    choices = names(DATASETS),
    selected = "Malin (100 threshhold)"
  ),

  navset_tab(
    selected="iSNVs",
    nav_panel(
      "Data",
      downloadButton("download_variants", "Download TSV"),
      DTOutput("variant_table")
    ),
    nav_panel("Depth", "Depth plot here"),
    nav_panel("iSNVs",

  sidebarLayout(
    sidebarPanel(
      width = 3,

      selectInput(
        "sample",
        "Sample",
        choices = "All",
        selected = "All"
      ),

      selectInput(
        "segment",
        "Segment",
        choices = c("All", CHROM_GENE_ORDER),
        selected = "All",
        multiple = TRUE
      ),

      checkboxGroupInput(
        "mutation_type",
        "Mutation type",
        choices = c("Synonymous", "Non-Synonymous", "Intergenic"),
        selected = c("Synonymous", "Non-Synonymous", "Intergenic")
      )#,

      # sliderInput(
      #   "min_freq",
      #   "Minimum iSNV frequency",
      #   min = 0,
      #   max = 1.0,
      #   value = 0,
      #   step = 0.01
      # )
    ),

    mainPanel(
      width=9,
      plotlyOutput(
        "genome_plot",
        width = "100%",
        height = "calc(100vh - 180px)"
        )
    )
  )),
  nav_panel("Codons", plotlyOutput("spectrum_plot", height = "410px"))
  ))


# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  # ----------------------------------------------------------
  # LOAD DATA
  # ----------------------------------------------------------
  selected_dataset <- reactive({

    config <- DATASETS[[input$dataset]]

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
      filtered_depth_data = filtered_depth_data
    )

  })

  observeEvent(selected_dataset(), {

    snp_data <- selected_dataset()$snp_data

    updateSelectInput(
      session,
      "sample",
      choices = c("All", sort(unique(snp_data$Sample))),
      selected = "All"
    )



  }, ignoreInit = FALSE)
  # ----------------------------------------------------------
  # FILTER DATA
  # ----------------------------------------------------------
  sample_data <- reactive({
    selected_samples <- input$sample
    selected_segments <- input$segment

    # Remove "All" if other samples are selected
    if (length(selected_samples) > 1 &&
        "All" %in% selected_samples) {
      selected_samples <- selected_samples[selected_samples != "All"]
      updateSelectInput(session, "sample", selected = selected_samples)
    }

    # Remove "All" if other segments are selected
    if (length(selected_segments) > 1 &&
        "All" %in% selected_segments) {
      selected_segments <- selected_segments[selected_segments != "All"]
      updateSelectInput(session, "segment", selected = selected_segments)
    }

    x <- selected_dataset()$snp_data %>%
      filter(IsSynonymous %in% input$mutation_type#,
             #minor_percentage >= input$min_freq
             )

    if (!"All" %in% c(input$sample)) {
      x <- x %>%
        filter(Sample %in% c(input$sample))
    }

    if (!"All" %in% c(input$segment)) {
      x <- x %>%
        filter(CHROM_GENE == input$segment)
    }

    x
  })

  single_sample <- reactive({
    selected <- input$sample

    if ("All" %in% selected) {
      return(NULL)
    }

    if (length(selected) == 1) {
      return(selected)
    }

    NULL
  })


  # ----------------------------------------------------------
  # GENOME PLOT
  # ----------------------------------------------------------

  output$genome_plot <- renderPlotly({
    variants <- sample_data()

    # ----------------------------------------------------------
    # MULTIPLE SAMPLES
    # ----------------------------------------------------------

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
        labs(x = "Genomic position", y = "iSNV frequency", color = "Mutation type", title="iSNV along genome")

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
  }
  )

  # ----------------------------------------------------------
  # MUTATIONAL SPECTRUM
  # ----------------------------------------------------------

  output$spectrum_plot <- renderPlotly({
    sdata <- sample_data() %>%
      subset(consensus != variant) %>%
      count(CHROM_GENE, mutation, IsSynonymous)

    p <- ggplot(sdata, aes(x = mutation, y = n, fill = IsSynonymous)) +
      geom_col() +
      facet_wrap(~ CHROM_GENE, ncol = 4,
                 scales = "free_y"
                 ) +
      theme_bw() +
      theme(axis.text.x = element_text(
        angle = 90,
        vjust = 0.5,
        hjust = 1,
        size = 7
      )) +
      labs(
        x = "Mutation",
        y = "Number of iSNVs",
        fill = "Mutation type")

    ggplotly(p, width=800, height=400)
  })


  # ----------------------------------------------------------
  # VARIANT TABLE
  # ----------------------------------------------------------

  output$variant_table <- renderDT({
    sample_data() %>%
      select(
        Sample,
        CHROM,
        POS,
        consensus,
        variant,
        mutation,
        minor_percentage,
        Gene,
        SNPCodonPosition,
        majorCodon,
        minorCodon,
        majorAminoAcid,
        minorAminoAcid,
        IsSynonymous
      ) %>%
      arrange(CHROM, POS)
  })

  output$download_variants <- downloadHandler(

    filename = function() {
      paste0("iSNV_variants_", Sys.Date(), ".tsv")
    },

    content = function(file) {
      write.table(
        sample_data(),
        file,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )
    },

    contentType = "text/tab-separated-values"
  )
}



# ============================================================
# RUN APP
# ============================================================

shinyApp(ui = ui, server = server)
