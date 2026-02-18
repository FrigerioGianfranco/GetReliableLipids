# file zzz.R

#' @import dplyr
#' @import readr
#' @import forcats
#' @import stringr
#' @import ggplot2
#' @import tibble
#' @import lubridate
#' @import tidyr
#' @import purrr
#' @import readxl
#' @import writexl
#' @import progress
#' @import GetFeatistics


.onLoad <- function(libname, pkgname) {
  invisible()
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage("\nGetReliableLipids v", packageVersion("GetReliableLipids"), "\n")
}
