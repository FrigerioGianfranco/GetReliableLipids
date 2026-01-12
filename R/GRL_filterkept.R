#' Filter only kept features.
#'
#' Filter the table by keeping only the actual features kept.
#'
#' @param GRL a table imported with GRL_importMSDIAL.
#'
#' @return The filtered tibble with rows TRUE in the column 'kept'.
#'
#' @export
GRL_filterkept <- function(GRL) {

  if (!is.data.frame(GRL)) {stop("GRL must be a data frame")}
  if (!"kept"%in%colnames(GRL)) {stop("GRL should contain a column names 'kept'")}

  GRL_output <- filter(GRL, kept)

  return(GRL_output)
}


