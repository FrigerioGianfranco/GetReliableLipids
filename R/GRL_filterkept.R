#' Filter only kept features.
#'
#' Filter the tables by keeping only the actual features kept.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#'
#' @return The list with the tables with only rows TRUE in the column 'kept'.
#'
#' @export
GRL_filterkept <- function(GRL) {

  checkGRL(GRL)

  GRL_output <- GRL

  if (!is.null(GRL$NEG)) {
    GRL_output$NEG <- filter(GRL$NEG, kept)
    cat(paste0("\n NEG:\n  table reduced from ", nrow(GRL$NEG), " to ", nrow(GRL_output$NEG), " features\n"))

  }
  if (!is.null(GRL$POS)) {
    GRL_output$POS <- filter(GRL$POS, kept)
    cat(paste0("\n POS:\n  table reduced from ", nrow(GRL$POS), " to ", nrow(GRL_output$POS), " features\n"))
  }


  return(GRL_output)
}


