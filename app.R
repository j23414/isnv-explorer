library(shiny)
library(dplyr)
library(readr)
library(ggplot2)
library(plotly)
library(DT)
library(tidyr)
library(tibble)

# ============================================================
# Modularize code and roughly organize them into two camps:
#   1) plot_* = Plotting code, geared toward generating static plots for pdf reports
#   2) mod_* = Calls static plots but appends interactive features for plotly
# ============================================================
source("R/plots/plot_depth_by_sample.R")
source("R/modules/mod_depth_by_sample.R")
source("R/plots/plot_depth_boxplot.R")
source("R/modules/mod_depth_boxplot.R")
source("R/modules/mod_heatmap.R")

# ============================================================
# User Interface
# Broadly organized into
#   1) Shared title card describing app and where the user can select a particular iSNV dataset
#   2) Bunch of tabs with dataset, subplots, and results to navigate from left to right
# ============================================================

ui <- shiny::fluidPage(
  # Shared description and allow the user to select a particular iSNV dataset
  shiny::titlePanel("iSNV Explorer"),
  #shiny::includeMarkdown("intro.md"),
  shiny::p("Explore intrahost single nucleotide variants across samples. Use the tabs below to visualize sequencing depth, genome-wide variation, and codon usage."),
  shiny::p("Host Microbe Interaction Department at St. Jude Children's Research Hospital. Last Update: 2026-12-09"),
  shiny::selectInput(
    inputId = "dataset",
    label = "Select iSNV Dataset:",
    choices = names(DATASETS),
    selected = "Malin (100 threshhold)"
  ),

  # Tab panels where we expect the user to navigate from left to right to interactively explore the dataset
  bslib::navset_tab(
    selected="iSNVs",

    # 1) Data -> download, explore, sort, ...
    bslib::nav_panel(
      "Data",
      shiny::downloadButton("download_variants", "Download TSV"),
      DT::DTOutput("variant_table")
    ),
    # 2) Depth -> drop samples with insufficient depth and coverage from subsequent plots
    bslib::nav_panel("Depth", mod_depth_boxplot_ui("depth_boxplot")),
    # 3) iSNVs -> iSNV plotted along the genome and by sample, allow user to pick minimum frequency threshold to count as a SNV for subsequent plots
    bslib::nav_panel("iSNVs",

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,

      shiny::selectInput(
        "sample",
        "Sample",
        choices = "All",
        selected = "All"
      ),

      shiny::selectInput(
        "segment",
        "Segment",
        choices = c("All", CHROM_GENE_ORDER),
        selected = "All",
        multiple = TRUE
      ),

      shiny::checkboxGroupInput("mutation_type","Mutation type",choices = c("Synonymous", "Non-Synonymous", "Intergenic"),selected = c("Synonymous", "Non-Synonymous", "Intergenic")),

      shiny::sliderInput("min_freq","Minimum iSNV frequency",min = 0,max = 0.5,value = 0,step = 0.01)
    ),

    shiny::mainPanel(
      width=9,
      mod_depth_by_sample_ui("depth")
    )
  )),
  bslib::nav_panel("Heatmap", mod_heatmap_ui("heatmap_plot")),
  bslib::nav_panel("Codons", plotly::plotlyOutput("spectrum_plot", height = "410px"))
  # Shared iSNV -> Table of iSNV sorted by most shared to least shared
  #bslib::nav_panel("Shared iSNVs", mod_shared_ui("shared_plot"))
  ))

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  # ----------------------------------------------------------
  # LOAD DATA
  # ----------------------------------------------------------
  selected_dataset <- shiny::reactive({
    config <- DATASETS[[input$dataset]]
    load_dataset(config)
  })

  shiny::observeEvent(selected_dataset(), {

    snp_data <- selected_dataset()$snp_data

    shiny::updateSelectInput(
      session,
      "sample",
      choices = c("All", sort(unique(snp_data$Sample))),
      selected = "All"
    )
  }, ignoreInit = FALSE)
  # ----------------------------------------------------------
  # FILTER DATA
  # ----------------------------------------------------------
  sample_data <- shiny::reactive({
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
      shiny::updateSelectInput(session, "segment", selected = selected_segments)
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
        filter(CHROM_GENE %in% input$segment)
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
  # iSNV PLOTTED ALONG GENOME
  # ----------------------------------------------------------
  mod_depth_by_sample_server(
    "depth",
    selected_dataset,
    sample_data,
    single_sample
  )

  mod_depth_boxplot_server(
    "depth_boxplot",
    selected_dataset
  )

  mod_heatmap_server(
    "heatmap_plot",
    selected_dataset
  )

  # ----------------------------------------------------------
  # MUTATIONAL SPECTRUM
  # ----------------------------------------------------------

  output$spectrum_plot <- plotly::renderPlotly({
    sdata <- sample_data() %>%
      subset(consensus != variant) %>%
      count(CHROM_GENE, mutation, IsSynonymous)

    p <- ggplot2::ggplot(sdata, ggplot2::aes(x = mutation, y = n, fill = IsSynonymous)) +
      ggplot2::geom_col() +
      ggplot2::facet_wrap(~ CHROM_GENE, ncol = 4,
                 scales = "free_y"
                 ) +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = element_text(
        angle = 90,
        vjust = 0.5,
        hjust = 1,
        size = 7
      )) +
      ggplot2::labs(
        x = "Mutation",
        y = "Number of iSNVs",
        fill = "Mutation type")

    plotly::ggplotly(p, width=800, height=400)
  })


  # ----------------------------------------------------------
  # VARIANT TABLE
  # ----------------------------------------------------------

  output$variant_table <- DT::renderDT({
    sample_data() %>%
      dplyr::select(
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
      dplyr::arrange(CHROM, POS)
  })

  output$download_variants <- shiny::downloadHandler(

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

shiny::shinyApp(ui = ui, server = server)
