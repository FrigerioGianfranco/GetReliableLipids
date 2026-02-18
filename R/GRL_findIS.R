#' Find internal standards.
#'
#' Given a list imported with GRL_importMSDIAL, it finds the internal standards by looking for deuterated compounds.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#'
#' @return The list in which the tables have an additional 'IS' column indicating which features are internal standards.
#'
#' @export
GRL_findIS <- function(GRL) {

  checkGRL(GRL)


  checking_GRL_findIS_ondf <- function(GRLdf, polarity) {
    if (!"Metabolite_name"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Metabolite_name'"))}
    if ("IS" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -IS)
      warning("The 'IS' column was already present in GRL$", polarity , ", and now it will be replaced")
    }
  }

  GRL_findIS_ondf <- function(GRLdf, polarity) {
    GRLdf_output <- add_column(GRLdf,
                               IS = rep(NA, nrow(GRLdf)),
                               .before = "kept")

    for (i in 1:nrow(GRLdf)) {
      if (grepl("(d", GRLdf$Metabolite_name[i], fixed = TRUE)) {
        GRLdf_output$IS[i] <- TRUE
        GRLdf_output$kept[i] <- TRUE
      } else {
        GRLdf_output$IS[i] <- FALSE
      }
    }

    cat(paste0("\n ", polarity, ":\n  ", sum(GRLdf_output$IS, na.rm = TRUE), " IS found\n"))

    return(GRLdf_output)
  }



  GRL_output <- GRL

  if (!is.null(GRL$NEG)) {checking_GRL_findIS_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {checking_GRL_findIS_ondf(GRLdf = GRL$POS, polarity = "POS")}
  if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_findIS_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_findIS_ondf(GRLdf = GRL$POS, polarity = "POS")}

  cat("\n")

  return(GRL_output)
}
