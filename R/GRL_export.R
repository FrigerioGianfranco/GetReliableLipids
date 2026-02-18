#' Export a GRL list.
#'
#' Export a list initially created with GRL_importMSDIAL.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param exprtnames NULL or a character vector of length 1 or 2. It can be used to specify the name(s) of the NEG and POS tables, respectively. A named character vector (with the names "NEG" and "POS") can also be passed for this purpose. If NULL, the name of the object passed to the argument GRL will be used.
#' @param exprt_type one of the following: "txt", "csv", "xlsx". The desired type of file to create: a text file with the values tab_separated (txt), a text file with the values comma separated (csv), or an Excel file (xlsx).
#'
#' @return It creates file(s) in the current working director.
#'
#' @export
GRL_export <- function(GRL, exprtnames = NULL, exprt_type = "txt") {

  checkGRL(GRL)

  if (is.null(exprtnames)) {
    if (!is.null(GRL$NEG)) {
      exprtname_NEG <- deparse(substitute(GRL$NEG))
      exprtname_NEG <- str_replace_all(exprtname_NEG, fixed("$"), "_")
      }
    if (!is.null(GRL$POS)) {
      exprtname_POS <- deparse(substitute(GRL$POS))
      exprtname_POS <- str_replace_all(exprtname_POS, fixed("$"), "_")
      }
  } else {
    if (!is.character(exprtnames)) {stop('If not NULL, exprtnames must be a character, and with no missing values!')}
    if (any(is.na(exprtnames))) {stop('If not NULL, exprtnames must be a character, with no missing values!')}

    if (length(exprtnames) == 1) {
      if (!is.null(GRL$NEG) & !is.null(GRL$POS)) {
        exprtname_NEG <- paste0(exprtnames, "_NEG")
        exprtname_POS <- paste0(exprtnames, "_POS")
      } else {
        exprtname_NEG <- exprtnames
        exprtname_POS <- exprtnames
      }
    } else if (length(exprtnames) == 2) {
      if (!is.null(names(exprtnames))) {
        if (all(toupper(names(exprtnames))%in%c("NEG", "POS")) & !any(duplicated(toupper(names(exprtnames))))) {
          exprtname_NEG <- exprtnames[which(toupper(names(exprtnames))=="NEG")]
          exprtname_POS <- exprtnames[which(toupper(names(exprtnames))=="POS")]
        } else {
          exprtname_NEG <- exprtnames[1]
          exprtname_POS <- exprtnames[2]
        }
      } else {
        exprtname_NEG <- exprtnames[1]
        exprtname_POS <- exprtnames[2]
      }
    } else {
      stop ('If not NULL, exprtnames must be a character of length 1 or 2')
    }
  }

  if (!is.character(exprt_type)) {stop('exprt_type must be a character of length 1 containing one of the following: "txt", "csv", or "xlsx"')}
  if (length(exprt_type) != 1) {stop('exprt_type must be a character of length 1 containing one of the following: "txt", "csv", or "xlsx"')}
  if (!exprt_type%in%c("txt", "csv", "xlsx")) {stop('exprt_type must be a character of length 1 containing one of the following: "txt", "csv", or "xlsx"')}

  if (!is.null(GRL$NEG)) {
    GetFeatistics::export_the_table(tab = GRL$NEG, exprtname = exprtname_NEG, exprt_type = exprt_type)
    cat(paste0("\n NEG:\n  exported as '", exprtname_NEG, ".", exprt_type,  "'\n"))
  }
  if (!is.null(GRL$POS)) {
    GetFeatistics::export_the_table(tab = GRL$POS, exprtname = exprtname_POS, exprt_type = exprt_type)
    cat(paste0("\n POS:\n  exported as '", exprtname_POS, ".", exprt_type,  "'\n"))
  }
  cat("\n")
}


