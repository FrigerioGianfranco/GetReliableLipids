#' Remove features Unknown and Without MS2.
#'
#' Given a table imported with GRL_importMSDIAL, it suggest which features to remove as Unknown and Without MS2.
#'
#' @param GRL a table imported with GRL_importMSDIAL.
#'
#' @return The tibble with more columns indicating which features to remove and why.
#'
#' @export
GRL_removeUknowonWithoutMS2 <- function(GRL) {

  if (!is.data.frame(GRL)) {stop("GRL must be a data frame")}
  if (!"kept"%in%colnames(GRL)) {stop("GRL should contain a column named 'kept'")}
  if (!"Metabolite_name"%in%colnames(GRL)) {stop("GRL should contain a column named 'Metabolite_name'")}
  if ("IS"%in%colnames(GRL)) {
    if (!is.logical(GRL$IS)) {stop("if the column 'IS' is present, it must be logical!")}
    if (any(is.na(GRL$IS))) {stop("if the column 'IS' is present, it must not contain mising values!")}
    consider_IS <- TRUE
  } else {
    consider_IS <- FALSE
  }

  GRL_output <- add_column(GRL,
                           kept_removeUknowonWithoutMS2 = rep(NA, nrow(GRL)),
                           reason_removeUknowonWithoutMS2 = rep(NA_character_, nrow(GRL)),
                           .before = "kept")

  for (i in which(GRL$kept)) {
    if (consider_IS) {
      if (GRL$IS[i]) {
        this_is_an_IS <- TRUE
      } else {
        this_is_an_IS <- FALSE
      }
    } else {
      this_is_an_IS <- FALSE
    }

    if (!this_is_an_IS) {
      if (tolower(GRL$Metabolite_name[i]) == "unknown") {
        GRL_output$kept_removeUknowonWithoutMS2[i] <- FALSE
        GRL_output$reason_removeUknowonWithoutMS2[i] <- "unknown"
        GRL_output$kept[i] <- FALSE
      } else if (grepl("w/o ms2", tolower(GRL$Metabolite_name[i]))) {
        GRL_output$kept_removeUknowonWithoutMS2[i] <- FALSE
        GRL_output$reason_removeUknowonWithoutMS2[i] <- "w/o MS2"
        GRL_output$kept[i] <- FALSE
      } else {
        GRL_output$kept_removeUknowonWithoutMS2[i] <- TRUE
        GRL_output$reason_removeUknowonWithoutMS2[i] <- "valid"
      }
    }
  }

  cat(paste0("\n\n ", sum(GRL$kept), " features initially considered.\n - "))

  cat(paste0(sum(GRL_output$reason_removeUknowonWithoutMS2=="unknown", na.rm = TRUE), " removed as 'unknown'.\n - ",
             sum(GRL_output$reason_removeUknowonWithoutMS2=="w/o MS2", na.rm = TRUE), " removed as 'w/o MS2'.\n ",
             sum(GRL_output$kept_removeUknowonWithoutMS2, na.rm = TRUE), " kept.\n "))
  if (consider_IS) {
    cat(paste0(sum(GRL_output$IS, na.rm = TRUE), " additionally kept as IS.\n\n"))
  }

return(GRL_output)
}


