#' Import MS-DIAL output.
#'
#' Given a table exported from MSDIAL (exporting the Area), it imports feature INFO and feature intensities.
#'
#' @param file_name NULL or a character vector of length 1. The name of the .txt file of the MSDIAL exported table to import. It is preferred to use this argument instead of the previous, so the table will be also imported with the correct column types and information.
#' @param single_tab logical. If TRUE a single tibble with both featINfO and featTable will be created, if FALSE, a list with the the two tibble separated is created instead.
#' @param add_AnnoLevels logical. If TRUE, an additional column named "AnnoLevels" will be added, and the annotation levels will be calculated considering the cut-offs reported in https://doi.org/10.1007/s00216-022-04207-z.
#' @param n_last_coloums_to_delete or a numeric of length 1. Usually in the exported file from MSDIAL, the last columns are for descriptive statistics of the features. Pass here the number of the last columns that you need to remove. If NULL, these removal will be performed automatically. Also if 0, all the columns will be kept and the sample names modified accordingly.
#'
#'
#' @return A single tibble or a list with two tibbles (see single_tab argument).
#'
#' @export
GRL_importMSDIAL <- function(file_name, single_tab = TRUE, add_AnnoLevels = FALSE, n_last_coloums_to_delete = NULL) {

  if (length(file_name) != 1) {stop("file_name must be a character vector of length 1")}
  if (!is.character(file_name)) {stop("file_name must be a character vector of length 1")}
  if (is.na(file_name)) {stop("file_name must be a character vector of length 1, not NA")}

  if (length(single_tab)!=1) {stop("single_tab must be exclusively TRUE or FALSE")}
  if (!is.logical(single_tab)) {stop("single_tab must be exclusively TRUE or FALSE")}
  if (is.na(single_tab)) {stop("single_tab must be exclusively TRUE or FALSE")}

  if (length(add_AnnoLevels)!=1) {stop("add_AnnoLevels must be exclusively TRUE or FALSE")}
  if (!is.logical(add_AnnoLevels)) {stop("add_AnnoLevels must be exclusively TRUE or FALSE")}
  if (is.na(add_AnnoLevels)) {stop("add_AnnoLevels must be exclusively TRUE or FALSE")}

  check_integer <- function(x) {x == round(x)}
  if (!is.null(n_last_coloums_to_delete)) {
    if (length(n_last_coloums_to_delete)!=1) {stop("n_last_coloums_to_delete must be NULL or a whole number indicating the number of last column from the table to remove")}
    if (!check_integer(n_last_coloums_to_delete)) {stop("n_last_coloums_to_delete must be NULL or a whole number indicating the number of last column from the table to remove")}
    if (is.na(n_last_coloums_to_delete)) {stop("n_last_coloums_to_delete must be NULL or a whole number indicating the number of last column from the table to remove")}
    if (n_last_coloums_to_delete<0) {stop("n_last_coloums_to_delete must be NULL or a whole number, zero or greater, indicating the number of last column from the table to remove")}
  }

  the_featINFO <- GetFeatistics::get_feat_info_from_MSDial(MSDIAL_raw_table = NULL, MSDIAL_raw_table_file_name = file_name, add_AnnoLevels = add_AnnoLevels)
  the_featTable <- GetFeatistics::get_feat_table_from_MSDial(MSDIAL_raw_table = NULL, MSDIAL_raw_table_file_name = file_name, n_last_coloums_to_delete = n_last_coloums_to_delete)


  if (single_tab) {

    tibblemiddle <- tibble(Alignment_ID = the_featINFO$Alignment_ID,
                           imported = rep(TRUE, nrow(the_featINFO)),
                           kept = rep(TRUE, nrow(the_featINFO)))

    featINFO_tibblemiddle <- left_join(x = the_featINFO, y = tibblemiddle, by = "Alignment_ID", suffix = c("_featINFO", "_tibblemiddle"))

    featINFO_tibblemiddle_featTable <- left_join(x = featINFO_tibblemiddle, y = the_featTable, by = "Alignment_ID", suffix = c("_featINFO", "_featTable"))

    return(featINFO_tibblemiddle_featTable)

  } else {

    list_to_export <- list(featINFO = the_featINFO,
                           featTable = the_featTable)

    return(list_to_export)

  }
}


