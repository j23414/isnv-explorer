#' Shared iSNV count module UI
#'
#' @param id Module ID
#'
#' @export
mod_shared_isnv_count_ui <- function(id) {

  mod_plot_ui(id, height = "650px")
}


#' Shared iSNV count module server
#'
#' @param id Module ID
#' @param data Reactive variant data
#' @param shared_threshold Labeling threshold
#'
#' @export
mod_shared_isnv_count_server <- function(
    id,
    data,
    shared_threshold = 7
) {

  mod_plot_server(
    id = id,
    data = data,
    plot_fn = plot_shared_isnv_count,
    plot_args = list(
      shared_threshold = shared_threshold
    )
  )
}
