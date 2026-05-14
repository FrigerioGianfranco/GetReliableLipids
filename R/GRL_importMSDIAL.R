#' Import MS-DIAL output.
#'
#' Given a table exported from MSDIAL (exporting the Area), it imports feature INFO and feature intensities.
#'
#' @param filenameNEG NULL or a character vector of length 1. The name of the .txt file of the MSDIAL exported table to import from the analyses performed in negative.
#' @param filenamePOS NULL or a character vector of length 1. The name of the .txt file of the MSDIAL exported table to import from the analyses performed in positive.
#' @param add_AnnoLevels logical. If TRUE, an additional column named "AnnoLevels" will be added, and the annotation levels will be calculated considering the cut-offs reported in https://doi.org/10.1007/s00216-022-04207-z.
#' @param add_neutral_mass_calc logical. If TRUE, an additional column named "neutral_mass_calc" will be added, containing the calculated neutral mass from the assigned adduct.
#' @param n_last_coloums_to_delete or a numeric of length 1. Usually in the exported file from MSDIAL, the last columns are for descriptive statistics of the features. Pass here the number of the last columns that you need to remove. If NULL, these removal will be performed automatically. Also if 0, all the columns will be kept and the sample names modified accordingly.
#'
#'
#' @return A list with two tibbles, one for the negative and one for the positive analyses.
#'
#' @export
GRL_importMSDIAL <- function(filenameNEG = NULL, filenamePOS = NULL, add_AnnoLevels = FALSE, add_neutral_mass_calc = TRUE, n_last_coloums_to_delete = NULL) {

  if (!is.null(filenameNEG)) {
    if (length(filenameNEG) != 1) {stop("filenameNEG must be a character vector of length 1")}
    if (!is.character(filenameNEG)) {stop("filenameNEG must be a character vector of length 1")}
    if (is.na(filenameNEG)) {stop("filenameNEG must be a character vector of length 1, not NA")}
  }
  if (!is.null(filenamePOS)) {
    if (length(filenamePOS) != 1) {stop("filenamePOS must be a character vector of length 1")}
    if (!is.character(filenamePOS)) {stop("filenamePOS must be a character vector of length 1")}
    if (is.na(filenamePOS)) {stop("filenamePOS must be a character vector of length 1, not NA")}
  }

  if (is.null(filenameNEG) & is.null(filenamePOS)) {stop("At least one between filenameNEG and filenamePOS must be valid!")}

  if (length(add_AnnoLevels)!=1) {stop("add_AnnoLevels must be exclusively TRUE or FALSE")}
  if (!is.logical(add_AnnoLevels)) {stop("add_AnnoLevels must be exclusively TRUE or FALSE")}
  if (is.na(add_AnnoLevels)) {stop("add_AnnoLevels must be exclusively TRUE or FALSE")}

  if (length(add_neutral_mass_calc)!=1) {stop("add_neutral_mass_calc must be exclusively TRUE or FALSE")}
  if (!is.logical(add_neutral_mass_calc)) {stop("add_neutral_mass_calc must be exclusively TRUE or FALSE")}
  if (is.na(add_neutral_mass_calc)) {stop("add_neutral_mass_calc must be exclusively TRUE or FALSE")}

  check_integer <- function(x) {x == round(x)}
  if (!is.null(n_last_coloums_to_delete)) {
    if (length(n_last_coloums_to_delete)!=1) {stop("n_last_coloums_to_delete must be NULL or a whole number indicating the number of last column from the table to remove")}
    if (!check_integer(n_last_coloums_to_delete)) {stop("n_last_coloums_to_delete must be NULL or a whole number indicating the number of last column from the table to remove")}
    if (is.na(n_last_coloums_to_delete)) {stop("n_last_coloums_to_delete must be NULL or a whole number indicating the number of last column from the table to remove")}
    if (n_last_coloums_to_delete<0) {stop("n_last_coloums_to_delete must be NULL or a whole number, zero or greater, indicating the number of last column from the table to remove")}
  }

  list_output <- list(NEG = NULL,
                      POS = NULL)

  cat("\n")

  if (!is.null(filenameNEG)) {
    the_featINFO_NEG <- GetFeatistics::get_feat_info_from_MSDial(MSDIAL_raw_table = NULL, MSDIAL_raw_table_file_name = filenameNEG, add_AnnoLevels = add_AnnoLevels, add_neutral_mass_calc = add_neutral_mass_calc)
    the_featTable_NEG <- GetFeatistics::get_feat_table_from_MSDial(MSDIAL_raw_table = NULL, MSDIAL_raw_table_file_name = filenameNEG, n_last_coloums_to_delete = n_last_coloums_to_delete)

    tibblemiddle_NEG <- tibble(Alignment_ID = the_featINFO_NEG$Alignment_ID,
                           imported = rep(TRUE, nrow(the_featINFO_NEG)),
                           kept = rep(TRUE, nrow(the_featINFO_NEG)))

    featINFO_tibblemiddle_NEG <- left_join(x = the_featINFO_NEG, y = tibblemiddle_NEG, by = "Alignment_ID", suffix = c("_featINFO", "_tibblemiddle"))

    featINFO_tibblemiddle_featTable_NEG <- left_join(x = featINFO_tibblemiddle_NEG, y = the_featTable_NEG, by = "Alignment_ID", suffix = c("_featINFO", "_featTable"))

    list_output$NEG <- featINFO_tibblemiddle_featTable_NEG

    cat(paste0(" NEG:\n  ", nrow(list_output$NEG), " features imported\n\n"))
  }
  if (!is.null(filenamePOS)) {
    the_featINFO_POS <- GetFeatistics::get_feat_info_from_MSDial(MSDIAL_raw_table = NULL, MSDIAL_raw_table_file_name = filenamePOS, add_AnnoLevels = add_AnnoLevels, add_neutral_mass_calc = add_neutral_mass_calc)
    the_featTable_POS <- GetFeatistics::get_feat_table_from_MSDial(MSDIAL_raw_table = NULL, MSDIAL_raw_table_file_name = filenamePOS, n_last_coloums_to_delete = n_last_coloums_to_delete)

    tibblemiddle_POS <- tibble(Alignment_ID = the_featINFO_POS$Alignment_ID,
                               imported = rep(TRUE, nrow(the_featINFO_POS)),
                               kept = rep(TRUE, nrow(the_featINFO_POS)))

    featINFO_tibblemiddle_POS <- left_join(x = the_featINFO_POS, y = tibblemiddle_POS, by = "Alignment_ID", suffix = c("_featINFO", "_tibblemiddle"))

    featINFO_tibblemiddle_featTable_POS <- left_join(x = featINFO_tibblemiddle_POS, y = the_featTable_POS, by = "Alignment_ID", suffix = c("_featINFO", "_featTable"))

    list_output$POS <- featINFO_tibblemiddle_featTable_POS

    cat(paste0(" POS:\n  ", nrow(list_output$POS), " features imported\n\n"))
  }

  return(list_output)
}


