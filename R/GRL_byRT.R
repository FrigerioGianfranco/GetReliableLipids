#' Get reliable lipids by retention times.
#'
#' Given a list imported with GRL_importMSDIAL, it suggests which features could be reliable lipids based on their retention time.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param cutoffs NULL, or a data frame, or a character vector of length 1 with a file name in the local working directory of a table. Such table must contain at least three columns: 'Ontology', 'RTmin', 'RTmax'.
#' @param only_on_kept logical. If TRUE (the default) it will run the check on features initially TRUE in the 'kept' column; if FALSE, on all features.
#' @param RTcolumn character of length 1. The name of the column containing the retention time data.
#'
#' @return The list in which the tables have two additional columns (kept_byRT, reason_byRT).
#'
#'
#' @export
GRL_byRT <- function(GRL, cutoffs = NULL, only_on_kept = TRUE, RTcolumn = "Average_Rt.min_") {

  checkGRL(GRL)

  if (is.null(cutoffs)) {
    cutoffs_tab_cheking <- read_tsv(system.file("extdata", filename = "GRL_ontologies.tsv", package = "GetReliableLipids", mustWork = TRUE), show_col_types = FALSE)
    cat("\n\n - The retention times cutoffs have been taken from the Ontologies reference table.\n")
  } else if (is.character(cutoffs)) {
    if (length(cutoffs)!=1) {stop("If a character, cutoffs must be of length 1")}
    if (is.na(cutoffs)) {stop("cutoffs must not be NA")}

    if (endsWith(tolower(cutoffs), ".txt") | endsWith(tolower(cutoffs), ".tsv")) {
      cutoffs_tab_cheking <- read_tsv(cutoffs, show_col_types = FALSE)
    } else if (endsWith(tolower(cutoffs), ".csv")) {
      cutoffs_tab_cheking <- read_csv(cutoffs, show_col_types = FALSE)
    } else if (endsWith(tolower(cutoffs), ".xlsx") | endsWith(tolower(cutoffs), ".xls")) {
      cutoffs_tab_cheking <- read_excel(cutoffs)
    } else {
      stop("If a character, cutoffs must ends in .txt, .tsv, .csv, .xlsx, or .xls")
    }
    cat(paste0("\n\n - The imported file '", cutoffs, "' is being used for the retention time cutoffs.\n"))
  } else if (is.data.frame(cutoffs)) {
    cutoffs_tab_cheking <- as_tibble(cutoffs)
    cat(paste0("\n\n - The dataframe passed to the argument cutoffs is being used for the retention time cutoffs.\n"))
  } else {
    stop("cutoffs must be NULL, a character with a file name, or a data frame")
  }

  colnames(cutoffs_tab_cheking) <- tolower(colnames(cutoffs_tab_cheking))
  if (any(duplicated(colnames(cutoffs_tab_cheking)))) {stop("There must not be duplicated names in the column names of the retention time cutoffs table")}
  if (!all(c("ontology", "rtmin", "rtmax")%in%colnames(cutoffs_tab_cheking))) {stop(paste0("the following columns are missing from the retention time cutoffs table:\n       ",
                                                                                           paste0(c("Ontology", "RTmin", "RTmax")[which(!c("ontology", "rtmin", "rtmax")%in%colnames(cutoffs_tab_cheking))], collapse = "    ")))}

  if ("to_consider"%in%colnames(cutoffs_tab_cheking)) {
    cutoffs_tab_cheking$to_consider <- as.logical(cutoffs_tab_cheking$to_consider)
    if (any(is.na(cutoffs_tab_cheking$to_consider))) {
      stop(paste0("In the retention time cutoffs table, if the 'to_consider' column is present, all of its content must be either TRUE or FALSE; the ontologies are not:\n",
                  paste0(cutoffs_tab_cheking$ontology[which(is.na(cutoffs_tab_cheking$to_consider))], collapse = "\n")))
    }
    cutoffs_tab_cheking <- filter(cutoffs_tab_cheking, to_consider)
  }

  cutoffs_tab <- tibble(ontology = as.character(cutoffs_tab_cheking$ontology),
                        rtmin = as.numeric(cutoffs_tab_cheking$rtmin),
                        rtmax = as.numeric(cutoffs_tab_cheking$rtmax))

  if (any(is.na(cutoffs_tab$ontology))) {
    stop("There are missing values in the ontology column of the retention time cutoffs table")
  }

  if (any(is.na(cutoffs_tab$rtmin))) {
    for (inartmin in which(is.na(cutoffs_tab$rtmin))) {
      cutoffs_tab$rtmin[inartmin] <- -Inf
    }
  }
  if (any(is.na(cutoffs_tab$rtmax))) {
    for (inartmax in which(is.na(cutoffs_tab$rtmax))) {
      cutoffs_tab$rtmax[inartmax] <- Inf
    }
  }
  if (any(duplicated(cutoffs_tab$ontology))) {
    ontologies_duplicated <- unique(cutoffs_tab$ontology[which(duplicated(cutoffs_tab$ontology))])
    for (ont_dupl in ontologies_duplicated) {
      cutoffs_tab_fil <- filter(cutoffs_tab, ontology == ont_dupl)
      if (!all(cutoffs_tab_fil$rtmin == cutoffs_tab_fil$rtmin[1])) {
        stop(paste0("In the retention time cutoffs table, the ontology ", ont_dupl, " is duplicated and there are inconsistencies in RTmin"))
      }
      if (!all(cutoffs_tab_fil$rtmax == cutoffs_tab_fil$rtmax[1])) {
        stop(paste0("In the retention time cutoffs table, the ontology ", ont_dupl, " is duplicated and there are inconsistencies in RTmax"))
      }
    }
  }
  cutoffs_tab <- filter(cutoffs_tab, !duplicated(ontology))
  cutoffs_tab <- cutoffs_tab[which(!(is.infinite(cutoffs_tab$rtmin)&is.infinite(cutoffs_tab$rtmax))),]
  if (any(cutoffs_tab$rtmin>cutoffs_tab$rtmax)) {
    stop(paste0("In the retention time cutoffs table there is a RTmin value higher than the RTmax value for the ontology:\n",
                paste0(cutoffs_tab$ontology[which(cutoffs_tab$rtmin>cutoffs_tab$rtmax)], collapse = "\n")))
  }

  if (length(only_on_kept)!=1) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (!is.logical(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (is.na(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}

  if (length(RTcolumn)!=1) {stop("RTcolumn must be a character of length 1")}
  if (is.na(RTcolumn)) {stop("RTcolumn must not be a missing value")}
  if (!is.character(RTcolumn)) {stop("RTcolumn must be a character")}


  checking_GRL_byRT_ondf <- function(GRLdf, polarity) {
    if (!RTcolumn%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named '", RTcolumn, "'. You could also check what to pass to the RTcolumn argument."))}
    if (!"Ontology"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Ontology'"))}
    if ("IS"%in%colnames(GRLdf)) {
      if (!is.logical(GRLdf$IS)) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must be logical!"))}
      if (any(is.na(GRLdf$IS))) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must not contain mising values!"))}
    }
    new_columns <- c("kept_byRT", "reason_byRT")
    if (any(new_columns%in%colnames(GRLdf))) {
      warning(paste0("The following columns were alread present in GRL$", polarity, ", and now they will be replaced",
                     paste0(new_columns[which(new_columns%in%colnames(GRLdf))], collapse = " ")))
    }
  }


  GRL_byRT_ondf <- function(GRLdf, polarity, cutoffs_tab, only_on_kept, RTcolumn) {
    if ("kept_byRT" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -kept_byRT)
    }
    if ("reason_byRT" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -reason_byRT)
    }

    if ("IS"%in%colnames(GRLdf)) {
      consider_IS <- TRUE
    } else {
      consider_IS <- FALSE
    }

    GRLdf_output <- add_column(GRLdf,
                               kept_byRT = rep(NA, nrow(GRLdf)),
                               reason_byRT = rep(NA_character_, nrow(GRLdf)),
                               .before = "kept")

    if (only_on_kept) {
      for_loop_i_vector <- which(GRLdf$kept)
    } else {
      for_loop_i_vector <- 1:nrow(GRLdf)
    }

    a_cool_progress_bar <- progress::progress_bar$new(format = paste0("  [:bar] :percent | :current/:total features in ", polarity),
                                                      total = length(for_loop_i_vector),
                                                      clear = FALSE,
                                                      width = 75,
                                                      show_after = 0)
    a_cool_progress_bar$tick(0)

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

        if (!GRLdf$Ontology[i]%in%cutoffs_tab$ontology) {

          GRLdf_output$kept_byRT[i] <- TRUE
          GRLdf_output$reason_byRT[i] <- "not evaluated"

        } else {

          this_RTmin <- cutoffs_tab$rtmin[which(cutoffs_tab$ontology==GRLdf$Ontology[i])]
          this_RTmax <- cutoffs_tab$rtmax[which(cutoffs_tab$ontology==GRLdf$Ontology[i])]
          this_RT <- pull(GRLdf, RTcolumn)[i]

          if (this_RT < this_RTmin) {
            GRLdf_output$kept_byRT[i] <- FALSE
            GRLdf_output$reason_byRT[i] <- paste0("RT < ", this_RTmin)
          } else if (this_RT > this_RTmax) {
            GRLdf_output$kept_byRT[i] <- FALSE
            GRLdf_output$reason_byRT[i] <- paste0("RT > ", this_RTmax)
          } else {
            GRLdf_output$kept_byRT[i] <- TRUE
            GRLdf_output$reason_byRT[i] <- "valid"
          }
        }

        if (!GRLdf_output$kept_byRT[i]) {
          GRLdf_output$kept[i] <- FALSE
        }
      }
      a_cool_progress_bar$tick()
    }



    cat(paste0(" ", polarity, ":\n  ", length(for_loop_i_vector), " features initially considered\n    "))

    cat(paste0(sum(GRLdf_output$kept_byRT==FALSE, na.rm = TRUE), " removed:\n      "))
    cat(paste0(sum(grepl("RT < ", GRLdf_output$reason_byRT), na.rm = TRUE), " RT < cutoff\n      "))
    cat(paste0(sum(grepl("RT > ", GRLdf_output$reason_byRT), na.rm = TRUE), " RT > cutoff\n    "))

    cat(paste0(sum(GRLdf_output$kept_byRT, na.rm = TRUE), " kept:\n      "))
    cat(paste0(sum(GRLdf_output$reason_byRT=="valid", na.rm = TRUE), " valid\n      "))
    cat(paste0(sum(GRLdf_output$reason_byRT=="not evaluated", na.rm = TRUE), " not evaluated\n"))

    if (consider_IS) {
      cat(paste0("          (", sum(GRLdf_output$IS, na.rm = TRUE), " additionally kept as IS), so total kept: ", sum(GRLdf_output$kept, na.rm = TRUE) ,"\n"))
    }

    cat("\n")

    return(GRLdf_output)
  }


  cat("\n")

  if (!is.null(GRL$NEG)) {checking_GRL_byRT_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {checking_GRL_byRT_ondf(GRLdf = GRL$POS, polarity = "POS")}

  GRL_output <- GRL

  if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_byRT_ondf(GRLdf = GRL$NEG, polarity = "NEG", cutoffs_tab = cutoffs_tab, only_on_kept = only_on_kept, RTcolumn = RTcolumn)}
  if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_byRT_ondf(GRLdf = GRL$POS, polarity = "POS", cutoffs_tab = cutoffs_tab, only_on_kept = only_on_kept, RTcolumn = RTcolumn)}

  return(GRL_output)
}
