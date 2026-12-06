#' @title Create directory
#'
#' @description Ensures the directory at `path` exists, creating it recursively
#'   if needed.
#'
#' @param path Path to the directory to create
#'
#' @return Path to the directory (invisibly)
#'
#' @source Adapted from tima::create_dir.
#' @keywords internal
#' @noRd
create_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
    message("Directory ", path, " created.")
  }

  invisible(path)
}
