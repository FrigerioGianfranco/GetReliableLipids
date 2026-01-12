#' Find internal standards.
#'
#' Given a table imported with GRL_importMSDIAL, it finds the internal standards by looking for deuterated compounds.
#'
#' @param GRL a table imported with GRL_importMSDIAL.
#'
#' @return The tibble with an additional 'IS' column indicating which features are internal standards.
#'
#' @export
GRL_findIS <- function(GRL) {

  if (!is.data.frame(GRL)) {stop("GRL must be a data frame")}
  if (!"kept"%in%colnames(GRL)) {stop("GRL should contain a column names 'kept'")}
  if (!"Metabolite_name"%in%colnames(GRL)) {stop("GRL should contain a column named 'Metabolite_name'")}
  if ("IS" %in% colnames(GRL)) {
    GRL <- select(GRL, -IS)
    warning("The 'IS' column was already present in the table, and now it will be replaced")
  }

  GRL_output <- add_column(GRL,
                           IS = rep(NA, nrow(GRL)),
                           .before = "kept")

  for (i in 1:nrow(GRL)) {
    if (grepl("(d", GRL$Metabolite_name[i], fixed = TRUE)) {
      GRL_output$IS[i] <- TRUE
      GRL_output$kept[i] <- TRUE
    } else {
      GRL_output$IS[i] <- FALSE
    }
  }

    cat(paste0("\n\n", sum(GRL_output$IS, na.rm = TRUE), "  IS found.\n\n"))

return(GRL_output)
}


