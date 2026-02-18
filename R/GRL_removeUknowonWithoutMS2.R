#' Remove features Unknown and Without MS2.
#'
#' Given a list imported with GRL_importMSDIAL, it suggests which features to remove as Unknown and Without MS2.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param only_on_kept logical. If TRUE (the default) it will run the check on features initially TRUE in the 'kept' column; if FALSE, on all features.
#'
#' @return The list in which the tables have two additional columns (kept_removeUknowonWithoutMS2, reason_removeUknowonWithoutMS2).
#'
#' @export
GRL_removeUknowonWithoutMS2 <- function(GRL, only_on_kept = TRUE) {

  checkGRL(GRL)

  if (length(only_on_kept)!=1) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (!is.logical(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (is.na(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}


  checking_GRL_removeUknowonWithoutMS2_ondf <- function(GRLdf, polarity) {
    if (!"Metabolite_name"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Metabolite_name'"))}
    if ("IS"%in%colnames(GRLdf)) {
      if (!is.logical(GRLdf$IS)) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must be logical!"))}
      if (any(is.na(GRLdf$IS))) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must not contain mising values!"))}
    }
    new_columns <- c("kept_removeUknowonWithoutMS2", "reason_removeUknowonWithoutMS2")
    if (any(new_columns%in%colnames(GRLdf))) {
      warning(paste0("The following columns were alread present in GRL$", polarity, ", and now they will be replaced",
                     paste0(new_columns[which(new_columns%in%colnames(GRLdf))], collapse = " ")))
    }
  }

  GRL_removeUknowonWithoutMS2_ondf <- function(GRLdf, polarity) {
    if ("kept_removeUknowonWithoutMS2" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -kept_removeUknowonWithoutMS2)
    }
    if ("reason_removeUknowonWithoutMS2" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -reason_removeUknowonWithoutMS2)
    }
    if ("IS"%in%colnames(GRLdf)) {
      consider_IS <- TRUE
    } else {
      consider_IS <- FALSE
    }

    GRLdf_output <- add_column(GRLdf,
                               kept_removeUknowonWithoutMS2 = rep(NA, nrow(GRLdf)),
                               reason_removeUknowonWithoutMS2 = rep(NA_character_, nrow(GRLdf)),
                               .before = "kept")

    if (only_on_kept) {
      for_loop_i_vector <- which(GRLdf$kept)
    } else {
      for_loop_i_vector <- 1:nrow(GRLdf)
    }

    for (i in for_loop_i_vector) {
      if (consider_IS) {
        if (GRLdf$IS[i]) {
          this_is_an_IS <- TRUE
        } else {
          this_is_an_IS <- FALSE
        }
      } else {
        this_is_an_IS <- FALSE
      }

      if (!this_is_an_IS) {
        if (tolower(GRLdf$Metabolite_name[i]) == "unknown") {
          GRLdf_output$kept_removeUknowonWithoutMS2[i] <- FALSE
          GRLdf_output$reason_removeUknowonWithoutMS2[i] <- "unknown"
          GRLdf_output$kept[i] <- FALSE
        } else if (grepl("w/o ms2", tolower(GRLdf$Metabolite_name[i]))) {
          GRLdf_output$kept_removeUknowonWithoutMS2[i] <- FALSE
          GRLdf_output$reason_removeUknowonWithoutMS2[i] <- "w/o MS2"
          GRLdf_output$kept[i] <- FALSE
        } else {
          GRLdf_output$kept_removeUknowonWithoutMS2[i] <- TRUE
          GRLdf_output$reason_removeUknowonWithoutMS2[i] <- "valid"
        }
      }
    }

    cat(paste0("\n ", polarity, ":\n  ", length(for_loop_i_vector), " features initially considered\n    "))

    cat(paste0(sum(GRLdf_output$reason_removeUknowonWithoutMS2=="unknown", na.rm = TRUE), " removed as 'unknown'\n    ",
               sum(GRLdf_output$reason_removeUknowonWithoutMS2=="w/o MS2", na.rm = TRUE), " removed as 'w/o MS2'\n  ",
               sum(GRLdf_output$kept_removeUknowonWithoutMS2, na.rm = TRUE), " kept"))
    if (consider_IS) {
      cat(paste0("\n        (", sum(GRLdf_output$IS, na.rm = TRUE), " additionally kept as IS), so total kept: ", sum(GRLdf_output$kept, na.rm = TRUE) ,"\n"))
    } else {
      cat("\n")
    }

    return(GRLdf_output)
  }



  GRL_output <- GRL

  if (!is.null(GRL$NEG)) {checking_GRL_removeUknowonWithoutMS2_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {checking_GRL_removeUknowonWithoutMS2_ondf(GRLdf = GRL$POS, polarity = "POS")}
  if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_removeUknowonWithoutMS2_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_removeUknowonWithoutMS2_ondf(GRLdf = GRL$POS, polarity = "POS")}

  cat("\n")

  return(GRL_output)

}


