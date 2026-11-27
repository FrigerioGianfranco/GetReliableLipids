#' Find internal standards.
#'
#' Given a list imported with GRL_importMSDIAL, it finds the internal standards by looking for deuterated compounds.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param IS_table NULL, or a data frame, or a character vector of length 1 with a file name in the local working directory of a table. The table in which each row is an internal standard to search.
#' @param check_d logical. Should deuterated compounds be automatically checked and classified as internal standards?
#' @param ppm_error numeric of length 1. Is is the ppm error tolerance for the search of m/z for matching the internal standards with features in the table.
#' @param rt_window numeric of length 1. If retention time references are provided in the list of Is, this is the window in minutes to match internal standards with features in the table.
#' @param ask logical. If TRUE, it will ask on the R-console confirmation of the matches.
#'
#' @return The list in which the tables have an additional 'IS' column indicating which features are internal standards.
#'
#' @export
GRL_findIS <- function(GRL, IS_table = NULL, check_d = TRUE, ppm_error = 20, rt_window = 0.5, ask = TRUE) {

  checkGRL(GRL)

  if (length(check_d)!=1) {stop("check_d must be exclusively TRUE or FALSE")}
  if (!is.logical(check_d)) {stop("check_d must be exclusively TRUE or FALSE")}
  if (is.na(check_d)) {stop("check_d must be exclusively TRUE or FALSE")}

  if (length(ppm_error)!=1) {stop("ppm_error must be a single positive number")}
  if (!is.numeric(ppm_error)) {stop("ppm_error must be a single positive number")}
  if (is.na(ppm_error)) {stop("ppm_error must be a single positive number")}
  if (ppm_error<0) {stop("ppm_error must be a single positive number")}

  if (length(rt_window)!=1) {stop("rt_window must be a single positive number")}
  if (!is.numeric(rt_window)) {stop("rt_window must be a single positive number")}
  if (is.na(rt_window)) {stop("rt_window must be a single positive number")}
  if (rt_window<0) {stop("rt_window must be a single positive number")}

  if (length(ask)!=1) {stop("ask must be exclusively TRUE or FALSE")}
  if (!is.logical(ask)) {stop("ask must be exclusively TRUE or FALSE")}
  if (is.na(ask)) {stop("ask must be exclusively TRUE or FALSE")}


  calculate_neutral_exact_mass <- function(frml) {
    if (length(frml) != 1L) {stop("Expected one neutral formula.")}
    if (is.na(frml)) {stop("Expected non-missing value neutral formula.")}

    frml <- trimws(as.character(frml))
    if (!nzchar(frml)) {stop("Empty neutral formula.")}

    fields <- strsplit(frml, "[[:space:]]+")[[1]]

    fields <- sub("^([1-9][0-9]*)([A-Z][a-z]?)", "[\\1]\\2", fields)
    fields <- gsub("\\[([1-9][0-9]*)([A-Z][a-z]?)\\]", "[\\1]\\2", fields)

    atom_pattern <- "(?:\\[[1-9][0-9]*\\])?[A-Z][a-z]*(?:[1-9][0-9]*)?"
    atoms_by_field <- regmatches(fields, gregexpr(atom_pattern, fields, perl = TRUE))

    reconstructed <- vapply(atoms_by_field, paste0, character(1), collapse = "")
    if (any(reconstructed != fields)) {stop("Unrecognised neutral formula: ", frml)}

    atoms <- unlist(atoms_by_field, use.names = FALSE)

    atoms <- sub("^D([0-9]*)$", "[2]H\\1", atoms)
    atoms <- sub("^T([0-9]*)$", "[3]H\\1", atoms)

    symbols <- sub("[0-9]+$", "", atoms)
    count_text <- substring(atoms, nchar(symbols) + 1L)
    counts <- as.numeric(ifelse(count_text == "", "1", count_text))

    elements <- sub("^\\[[0-9]+\\]", "", symbols)
    labelled <- startsWith(symbols, "[")

    make_formula <- function(keys, values) {
      keys <- factor(keys, levels = unique(keys))
      totals <- tapply(values, keys, sum)
      paste0(names(totals), format(totals, scientific = FALSE, trim = TRUE),
             collapse = "")
    }

    total_formula <- make_formula(elements, counts)

    if (any(labelled)) {
      isotope_formula <- make_formula(symbols[labelled], counts[labelled])
      return(as.numeric(MSbox::Iso_mass(F = total_formula, iso = isotope_formula)))
    }

    as.numeric(MSbox::mass(total_formula))
  }




  if (!is.null(IS_table)) {
    if (is.character(IS_table)) {
      if (length(IS_table)!=1) {stop("If a character, IS_table must be of length 1")}
      if (is.na(IS_table)) {stop("IS_table must not be NA")}

      if (endsWith(tolower(IS_table), ".txt") | endsWith(tolower(IS_table), ".tsv")) {
        IS_table_cheking <- read_tsv(IS_table, show_col_types = FALSE)
      } else if (endsWith(tolower(IS_table), ".csv")) {
        IS_table_cheking <- read_csv(IS_table, show_col_types = FALSE)
      } else if (endsWith(tolower(IS_table), ".xlsx") | endsWith(tolower(IS_table), ".xls")) {
        IS_table_cheking <- read_excel(IS_table)
      } else {
        stop("If a character, IS_table must ends in .txt, .tsv, .csv, .xlsx, or .xls")
      }
      cat(paste0("\n\n - The imported file '", IS_table, "' is being used as IS table.\n"))
    } else if (is.data.frame(IS_table)) {
      IS_table_cheking <- as_tibble(IS_table)
      cat(paste0("\n\n - The dataframe passed to the argument IS_table is being used as IS table table.\n"))
    } else {
      stop("IS_table must be NULL, a character with a file name, or a data frame")
    }

    columns_with_names <- colnames(IS_table_cheking)[which(grepl("name", colnames(IS_table_cheking), ignore.case = TRUE) |
                                                             grepl("lipid", colnames(IS_table_cheking), ignore.case = TRUE) |
                                                             grepl("compound", colnames(IS_table_cheking), ignore.case = TRUE))]

    if (length(columns_with_names)==1) {
      cat(paste0("\n   - '", columns_with_names, "' is the column considered for names."))
    } else if (length(columns_with_names)>1) {
      cat(paste0("\n   - '", paste0(columns_with_names, collapse = "', '"), "' are the columns considered for names."))
    } else if (length(columns_with_names)==0) {
      stop("No columns were identified as suitable as column names: please use something that contains 'name' or 'lipid' or 'compound'")
    }


    columns_with_neutral_formula <- colnames(IS_table_cheking)[which(grepl("formula", colnames(IS_table_cheking), ignore.case = TRUE))]

    if (length(columns_with_neutral_formula)>1) {
      if (any(grepl("neutral", columns_with_neutral_formula, ignore.case = TRUE))) {
        columns_with_neutral_formula <- columns_with_neutral_formula[which(grepl("neutral", columns_with_neutral_formula, ignore.case = TRUE))]
        columns_with_neutral_formula <- columns_with_neutral_formula[1]
      } else {
        columns_with_neutral_formula <- columns_with_neutral_formula[1]
      }
    }
    if (length(columns_with_neutral_formula)==1) {cat(paste0("\n   - '", columns_with_neutral_formula, "' is the column considered for the neutral formula"))}

    columns_with_neutral_mass <- colnames(IS_table_cheking)[which(grepl("exact", colnames(IS_table_cheking), ignore.case = TRUE) |
                                                                    grepl("monoisotopic", colnames(IS_table_cheking), ignore.case = TRUE) |
                                                                    grepl("mass", colnames(IS_table_cheking), ignore.case = TRUE))]

    if (length(columns_with_neutral_mass)>1) {
      if (any(grepl("neutral", columns_with_neutral_mass, ignore.case = TRUE))) {
        columns_with_neutral_mass <- columns_with_neutral_mass[which(grepl("neutral", columns_with_neutral_mass, ignore.case = TRUE))]
        columns_with_neutral_mass <- columns_with_neutral_mass[1]
      } else {
        columns_with_neutral_mass <- columns_with_neutral_mass[1]
      }
    }
    if (length(columns_with_neutral_mass)==1) {cat(paste0("\n   - '", columns_with_neutral_mass, "' is the column considered for the neutral mass"))}

    columns_with_rt <- colnames(IS_table_cheking)[which(grepl("rt", colnames(IS_table_cheking), ignore.case = TRUE) |
                                                          grepl("retention", colnames(IS_table_cheking), ignore.case = TRUE) |
                                                          grepl("time", colnames(IS_table_cheking), ignore.case = TRUE))]

    if (length(columns_with_rt)>1) {
      if (any(grepl("min", columns_with_rt, ignore.case = TRUE))) {
        columns_with_rt <- columns_with_rt[which(grepl("neutral", columns_with_rt, ignore.case = TRUE))]
        columns_with_rt <- columns_with_rt[1]
      } else {
        columns_with_rt <- columns_with_rt[1]
      }
    }
    if (length(columns_with_rt)==1) {cat(paste0("\n   - '", columns_with_rt, "' is the column considered for the retention time"))}


    IS_table_cheked <- bind_cols(tibble(IS_id = seq(nrow(IS_table_cheking))),
                                 IS_table_cheking[, c(columns_with_names, columns_with_neutral_formula, columns_with_neutral_mass, columns_with_rt)])

    columns_with_MASS_TO_ACTUALLY_USE <- "MASS_TO_ACTUALLY_USE"

    exactmass_calculated <- rep(NA_real_, nrow(IS_table_cheked))
    stop_vector <- character()
    if (length(columns_with_neutral_formula)==1 & length(columns_with_neutral_mass)==1) {
      for (i in seq(nrow(IS_table_cheked))) {
        exactmass_calculated[i] <- tryCatch(calculate_neutral_exact_mass(IS_table_cheked[[columns_with_neutral_formula]][i]), error = function(e) NA_real_)

        if (is.na(exactmass_calculated[i])) {
          stop_vector <- c(stop_vector, paste0("'", pull(IS_table_cheked, columns_with_names[1])[i], "' (row ", IS_table_cheked$IS_id[i], "), molecular formula '", pull(IS_table_cheked, columns_with_neutral_formula)[i], "' not recognised"))
        } else {
          min_mass <- exactmass_calculated[i] * (1 - ppm_error / 1e6)
          max_mass <- exactmass_calculated[i] * (1 + ppm_error / 1e6)
          if (is.na(as.numeric(pull(IS_table_cheked, columns_with_neutral_mass)[i]))) {
            stop_vector <- c(stop_vector, paste0("'", pull(IS_table_cheked, columns_with_names[1])[i], "' (row ", IS_table_cheked$IS_id[i], "), ", columns_with_neutral_mass, " is ", pull(IS_table_cheked, columns_with_neutral_mass)[i], " and that's not valid!"))
          } else if (as.numeric(pull(IS_table_cheked, columns_with_neutral_mass)[i])<min_mass | as.numeric(pull(IS_table_cheked, columns_with_neutral_mass)[i])>max_mass) {
            stop_vector <- c(stop_vector, paste0("'", pull(IS_table_cheked, columns_with_names[1])[i], "' (row ", IS_table_cheked$IS_id[i], "), molecular formula '", pull(IS_table_cheked, columns_with_neutral_formula)[i], "' has this exact mass: ", exactmass_calculated[i], ", but the ", columns_with_neutral_mass, " reported in the table is ", pull(IS_table_cheked, columns_with_neutral_mass)[i]))
          } else {
            exactmass_calculated[i] <- as.numeric(pull(IS_table_cheked, columns_with_neutral_mass)[i])
          }
        }
      }
    } else if (length(columns_with_neutral_formula)==1 & length(columns_with_neutral_mass)==0) {
      for (i in seq(nrow(IS_table_cheked))) {
        exactmass_calculated[i] <- tryCatch(calculate_neutral_exact_mass(IS_table_cheked[[columns_with_neutral_formula]][i]), error = function(e) NA_real_)

        if (is.na(exactmass_calculated[i])) {
          stop_vector <- c(stop_vector, paste0("'", pull(IS_table_cheked, columns_with_names[1])[i], "' (row ", IS_table_cheked$IS_id[i], "), molecular formula '", pull(IS_table_cheked, columns_with_neutral_formula)[i], "' not recognised"))
        }
      }
    } else if (length(columns_with_neutral_formula)==0 & length(columns_with_neutral_mass)==1) {
      for (i in seq(nrow(IS_table_cheked))) {
        exactmass_calculated[i] <- as.numeric(pull(IS_table_cheked, columns_with_neutral_mass)[i])

        if (is.na(exactmass_calculated[i])) {
          stop_vector <- c(stop_vector, paste0("'", pull(IS_table_cheked, columns_with_names[1])[i], "' (row ", IS_table_cheked$IS_id[i], "), ", columns_with_neutral_mass, " is ", pull(IS_table_cheked, columns_with_neutral_mass)[i], " and that's not valid!"))
        }
      }
    } else if (length(columns_with_neutral_formula)==0 & length(columns_with_neutral_mass)==0) {
      columns_with_MASS_TO_ACTUALLY_USE <- character()
    }
    if (length(stop_vector)>0) {
      stop(paste0(stop_vector, collapse = "\n"))
    } else {
      if (length(columns_with_MASS_TO_ACTUALLY_USE)==1) {
        repeat {
          if (!columns_with_MASS_TO_ACTUALLY_USE%in%colnames(IS_table_cheked)) {
            break
          } else {
            columns_with_MASS_TO_ACTUALLY_USE <- paste0(columns_with_MASS_TO_ACTUALLY_USE, "_1")
          }
        }
        IS_table_cheked[, columns_with_MASS_TO_ACTUALLY_USE] <- as.numeric(exactmass_calculated)
      }
    }

    if (length(columns_with_rt)==1) {
      IS_table_cheked[, columns_with_rt] <- as.numeric(pull(IS_table_cheked, columns_with_rt))
      if (any(is.na(pull(IS_table_cheked, columns_with_rt)))) {
        stop_vector <- character()
        for (i in which(is.na(pull(IS_table_cheked, columns_with_rt)))) {
          stop_vector <- c(stop_vector, paste0("'", pull(IS_table_cheked, columns_with_names[1])[i], "' (row ", IS_table_cheked$IS_id[i], "), ", columns_with_rt, " not recognised value: ", pull(IS_table_cheked, columns_with_rt)[i]))
        }
        stop(paste0(stop_vector, collapse = "\n"))
      }
    }

    if (length(columns_with_MASS_TO_ACTUALLY_USE)==0 & length(columns_with_rt)==0) {
      stop("At least a way to match at least mass or rt should be provided in the IS_table")
    }


    if (length(columns_with_MASS_TO_ACTUALLY_USE)==1) {
      columns_with_MASS_TO_ACTUALLY_USE_min <- "MASS_TO_ACTUALLY_USE_min"
      columns_with_MASS_TO_ACTUALLY_USE_max <- "MASS_TO_ACTUALLY_USE_max"

      repeat {
        if (!columns_with_MASS_TO_ACTUALLY_USE_min%in%colnames(IS_table_cheked)) {
          break
        } else {
          columns_with_MASS_TO_ACTUALLY_USE_min <- paste0(columns_with_MASS_TO_ACTUALLY_USE_min, "_1")
        }
      }
      IS_table_cheked[, columns_with_MASS_TO_ACTUALLY_USE_min] <- pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE)-(pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE)*(ppm_error/10^6))

      repeat {
        if (!columns_with_MASS_TO_ACTUALLY_USE_max%in%colnames(IS_table_cheked)) {
          break
        } else {
          columns_with_MASS_TO_ACTUALLY_USE_max <- paste0(columns_with_MASS_TO_ACTUALLY_USE_max, "_1")
        }
      }
      IS_table_cheked[, columns_with_MASS_TO_ACTUALLY_USE_max] <- pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE)+(pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE)*(ppm_error/10^6))
    } else {
      columns_with_MASS_TO_ACTUALLY_USE_min <- character()
      columns_with_MASS_TO_ACTUALLY_USE_max <- character()
    }


    if (length(columns_with_rt)==1) {
      columns_with_rt_min <- "the_rt_min"
      columns_with_rt_max <- "the_rt_max"

      repeat {
        if (!columns_with_rt_min%in%colnames(IS_table_cheked)) {
          break
        } else {
          columns_with_rt_min <- paste0(columns_with_rt_min, "_1")
        }
      }
      IS_table_cheked[, columns_with_rt_min] <- pull(IS_table_cheked, columns_with_rt)-rt_window

      repeat {
        if (!columns_with_rt_max%in%colnames(IS_table_cheked)) {
          break
        } else {
          columns_with_rt_max <- paste0(columns_with_rt_max, "_1")
        }
      }
      IS_table_cheked[, columns_with_rt_max] <- pull(IS_table_cheked, columns_with_rt)+rt_window
    } else {
      columns_with_rt_min <- character()
      columns_with_rt_max <- character()
    }



  } else {
    if (!check_d) {
      cat("\n\nIS_table is NULL and check_d is FALSE, so nothing has been performed!\n\n")
    }
  }


  checking_GRL_findIS_ondf <- function(GRLdf, polarity, check_d, is_null_IS_table, ask) {
    if (check_d | !is_null_IS_table) {
      if (!"Metabolite_name"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Metabolite_name'"))}
    }
    if (!is_null_IS_table) {
      if (columns_with_MASS_TO_ACTUALLY_USE %in% colnames(IS_table_cheked)) {
        if (!"neutral_mass_calc"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'neutral_mass_calc'"))}
        if (any(is.na(GRLdf$neutral_mass_calc))) {stop(paste0("GRL$", polarity, ", in neutral_mass_calc column there are NAs"))}
        neutral_mass_calc_numeric <- as.numeric(GRLdf$neutral_mass_calc)
        if (any(is.na(neutral_mass_calc_numeric))) {stop(paste0("GRL$", polarity, ", in neutral_mass_calc column there are non-numeric values"))}
      }
      if (length(columns_with_rt)==1) {
        if (!"Average_Rt.min_"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Average_Rt.min_'"))}
        if (any(is.na(GRLdf$Average_Rt.min_))) {stop(paste0("GRL$", polarity, ", in Average_Rt.min_ column there are NAs"))}
        Average_Rt.min_numeric <- as.numeric(GRLdf$Average_Rt.min_)
        if (any(is.na(Average_Rt.min_numeric))) {stop(paste0("GRL$", polarity, ", in Average_Rt.min_ column there are non-numeric values"))}
      }
    }

    if ("IS" %in% colnames(GRLdf)) {
      warning("The 'IS' column was already present in GRL$", polarity , ", and now it will be replaced")
    }
    if ("IS_reason" %in% colnames(GRLdf)) {
      warning("The 'IS_reason' column was already present in GRL$", polarity , ", and now it will be replaced")
    }

    if (!is_null_IS_table & ask) {
      if (!all(c("Alignment_ID", "Average_Rt.min_", "Average_Mz", "Metabolite_name", "Adduct_type", "Formula", "Ontology")%in%colnames(GRLdf))) {
        stop(paste0("GRL$", polarity, " should also contain columns named:\n",
                    paste0(c("Alignment_ID", "Average_Rt.min_", "Average_Mz", "Metabolite_name", "Adduct_type", "Formula", "Ontology")[which(!c("Alignment_ID", "Average_Rt.min_", "Average_Mz", "Metabolite_name", "Adduct_type", "Formula", "Ontology")%in%colnames(GRLdf))], collapse = "\n")))
      }
    }
  }

  GRL_findIS_ondf <- function(GRLdf, polarity, is_null_IS_table, check_d, ppm_error, rt_window, ask,
                              IS_table_cheked = NULL, columns_with_names = NULL, columns_with_neutral_formula = NULL, columns_with_neutral_mass = NULL, columns_with_MASS_TO_ACTUALLY_USE = NULL, columns_with_rt = NULL,
                              columns_with_MASS_TO_ACTUALLY_USE_min = NULL, columns_with_MASS_TO_ACTUALLY_USE_max = NULL, columns_with_rt_min = NULL, columns_with_rt_max = NULL) {


    if ("IS" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -IS)
    }
    if ("IS_reason" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -IS_reason)
    }
    GRLdf_output <- add_column(GRLdf,
                               IS = rep(FALSE, nrow(GRLdf)),
                               IS_reason = rep(NA_character_, nrow(GRLdf)),
                               .before = "kept")

    if (ask & !is_null_IS_table) {
      IS_matching_to_check <- rep(list(integer(0)), nrow(IS_table_cheked))
    }

    if (length(columns_with_MASS_TO_ACTUALLY_USE)==1 & length(columns_with_rt)==0) {
      text_match_with <- "mass"
    } else if (length(columns_with_MASS_TO_ACTUALLY_USE)==0 & length(columns_with_rt)==1) {
      text_match_with <- "rt"
    } else if (length(columns_with_MASS_TO_ACTUALLY_USE)==1 & length(columns_with_rt)==1) {
      text_match_with <- "mass and rt"
    }


    for (i in seq(nrow(GRLdf))) {
      these_reasons <- character()
      if (check_d) {
        if (grepl("(d", GRLdf$Metabolite_name[i], fixed = TRUE)) {
          GRLdf_output$IS[i] <- TRUE
          these_reasons <- c(these_reasons, "d in Metabolite_name")
        }
      }

      if (!is_null_IS_table) {
        if (length(columns_with_MASS_TO_ACTUALLY_USE)==1 & length(columns_with_rt)==0) {
          possible_matching_IS <- GRLdf$neutral_mass_calc[i] >= pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE_min) & GRLdf$neutral_mass_calc[i] <= pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE_max)
        } else if (length(columns_with_MASS_TO_ACTUALLY_USE)==0 & length(columns_with_rt)==1) {
          possible_matching_IS <- GRLdf$Average_Rt.min_[i] >= pull(IS_table_cheked, columns_with_rt_min) & GRLdf$Average_Rt.min_[i] <= pull(IS_table_cheked, columns_with_rt_max)
        } else if (length(columns_with_MASS_TO_ACTUALLY_USE)==1 & length(columns_with_rt)==1) {
          possible_matching_IS <- GRLdf$neutral_mass_calc[i] >= pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE_min) & GRLdf$neutral_mass_calc[i] <= pull(IS_table_cheked, columns_with_MASS_TO_ACTUALLY_USE_max) & GRLdf$Average_Rt.min_[i] >= pull(IS_table_cheked, columns_with_rt_min) & GRLdf$Average_Rt.min_[i] <= pull(IS_table_cheked, columns_with_rt_max)
        }

        if (!ask) {
          if (sum(possible_matching_IS)>0) {
            GRLdf_output$IS[i] <- TRUE
            these_reasons <- c(these_reasons, paste0(text_match_with, " match with: ", paste0(pull(IS_table_cheked, columns_with_names[1])[which(possible_matching_IS)], collapse = ", ")))
          }
        } else {
          if (sum(possible_matching_IS)>0) {
            for (IS_id_n in which(possible_matching_IS)) {
              IS_matching_to_check[[IS_id_n]] <- c(IS_matching_to_check[[IS_id_n]], i)
            }
          }
        }
      }

      if (GRLdf_output$IS[i]) {
        GRLdf_output$kept[i] <- TRUE
        GRLdf_output$IS_reason[i] <- paste0(these_reasons, collapse = "; ")
      }
    }

    if (ask) {

      if (text_match_with == "mass") {
        text_match_with_w <- paste0("mass (ppm error: \u00B1 ", ppm_error, ")")
      } else if (text_match_with == "rt") {
        text_match_with_w <- paste0("rt (rt window: \u00B1 ", rt_window, ")")
      } else if (text_match_with == "mass and rt") {
        text_match_with_w <- paste0("mass (ppm error: \u00B1 ", ppm_error, ") and rt (rt window: \u00B1 ", rt_window, ")")
      }

      Sys.sleep(1)

      cat(paste0("\n\n--- Check the match of the ", nrow(IS_table_cheked), " internal standards, considering ", text_match_with_w,", in ", polarity," ---\n"))
      Sys.sleep(1)

      for (IS_n in seq(length(IS_matching_to_check))) {

        cat(paste0("\n ", IS_n, ") "))
        for (cwn in columns_with_names) {
          cat(paste0(cwn, ": ", pull(IS_table_cheked, cwn)[IS_n], "; "))
        }
        if (length(columns_with_neutral_formula)==1) {
          cat(paste0(columns_with_neutral_formula, ": ", pull(IS_table_cheked, columns_with_neutral_formula)[IS_n], "; "))
        }
        if (length(columns_with_neutral_mass)==1) {
          cat(paste0(columns_with_neutral_mass, ": ", pull(IS_table_cheked, columns_with_neutral_mass)[IS_n], "; "))
        }
        if (length(columns_with_rt)==1) {
          cat(paste0(columns_with_rt, ": ", pull(IS_table_cheked, columns_with_rt)[IS_n], "; "))
        }
        Sys.sleep(1)

        if (length(IS_matching_to_check[[IS_n]])==0) {
          cat("\n has no potential matches!\n")
        } else {
          if (length(IS_matching_to_check[[IS_n]])==1) {
            cat("\n has a potential match!\n")
            Sys.sleep(1)
            cat("\nChoose an option:\n0 - Don't match!\n")
            cat(paste0("1 - ", paste0("Alignment_ID: ", GRLdf$Alignment_ID[IS_matching_to_check[[IS_n]]], "; Average_Rt.min_: ", GRLdf$Average_Rt.min_[IS_matching_to_check[[IS_n]]], "; Average_Mz: ", GRLdf$Average_Mz[IS_matching_to_check[[IS_n]]], "; Metabolite_name: ", GRLdf$Metabolite_name[IS_matching_to_check[[IS_n]]], "; Adduct_type: ", GRLdf$Adduct_type[IS_matching_to_check[[IS_n]]], "; Formula: ", GRLdf$Formula[IS_matching_to_check[[IS_n]]], "; Ontology: ", GRLdf$Ontology[IS_matching_to_check[[IS_n]]]), "\n"))
          } else {
            cat(paste0("\n has ", length(IS_matching_to_check[[IS_n]]) ," potential matches!\n"))
            Sys.sleep(1)
            cat("\nChoose one or more options, separated by commas:\n0 - None of them!\n")
            for (pot_match_n in IS_matching_to_check[[IS_n]]) {
              cat(which(IS_matching_to_check[[IS_n]] == pot_match_n), "-", paste0("Alignment_ID: ", GRLdf$Alignment_ID[pot_match_n], "; Average_Rt.min_: ", GRLdf$Average_Rt.min_[pot_match_n], "; Average_Mz: ", GRLdf$Average_Mz[pot_match_n], "; Metabolite_name: ", GRLdf$Metabolite_name[pot_match_n], "; Adduct_type: ", GRLdf$Adduct_type[pot_match_n], "; Formula: ", GRLdf$Formula[pot_match_n], "; Ontology: ", GRLdf$Ontology[pot_match_n]), "\n")
            }
            cat("ALL - All of them!\n")
          }

          repeat {
            input_read <- readline("Your choices: ")

            if (tolower(trimws(input_read))%in%c("all", "al", "a", "inf")) {
              choice_made <- seq(length(IS_matching_to_check[[IS_n]]))
              break
            } else if (tolower(trimws(input_read))%in%c("0", "00", "000", "0000","none", "non", "no", "n")) {
              choice_made <- integer()
              break
            } else {
              input_read_num <- as.numeric(strsplit(trimws(input_read), ",")[[1]])

              if (any(is.na(input_read_num))) {
                cat("Some of the options are not valid!! Try again!")
              } else if (any(input_read_num %% 1 != 0 | input_read_num>length(IS_matching_to_check[[IS_n]]) | input_read_num<0)) {
                if (length(input_read_num[which(input_read_num %% 1 != 0 | input_read_num>length(IS_matching_to_check[[IS_n]]) | input_read_num<0)])==1) {
                  cat(paste0("Option ", input_read_num[which(input_read_num %% 1 != 0 | input_read_num>length(IS_matching_to_check[[IS_n]]) | input_read_num<0)], " is not a valid!! Try again!"))
                } else {
                  cat(paste0("The options ", paste0(input_read_num[which(input_read_num %% 1 != 0 | input_read_num>length(IS_matching_to_check[[IS_n]]) | input_read_num<0)], collapse = ", "), " are not valid!! Try again!"))
                }
              } else {
                choice_made <- sort(unique(input_read_num))

                if (length(choice_made)>1 & any(choice_made==0) & any(choice_made!=0)) {
                  cat("You chose both 0 and other numbers! What am I suppose to do, then?!! Try again!")
                } else {
                  break
                }
              }
            }
          }

          if (length(choice_made) > 0) {
            if (all(choice_made!=0)) {
              for (cmade in choice_made) {
                confirmed_feat_row_n <- IS_matching_to_check[[IS_n]][cmade]

                GRLdf_output$IS[confirmed_feat_row_n] <- TRUE
                GRLdf_output$kept[confirmed_feat_row_n] <- TRUE
                if (is.na(GRLdf_output$IS_reason[confirmed_feat_row_n])) {
                  GRLdf_output$IS_reason[confirmed_feat_row_n] <- paste0("confirmed IS ", pull(IS_table_cheked, columns_with_names[1])[IS_n])
                } else {
                  GRLdf_output$IS_reason[confirmed_feat_row_n] <- paste0("confirmed IS ", pull(IS_table_cheked, columns_with_names[1])[IS_n], "; ", GRLdf_output$IS_reason[confirmed_feat_row_n])
                }
              }
            }
          }
        }
        Sys.sleep(1)
      }

      cat(paste0("\n--- Check completed in ", polarity, " ---\n"))
      Sys.sleep(1)
    }

    return(GRLdf_output)
  }

  finalmessage_GRL_findIS_ondf <- function(GRLdf_output, polarity) {
    only_confirmed_IS <- sum(grepl("confirmed IS ", GRLdf_output$IS_reason[which(GRLdf_output$IS)]) & !grepl("d in Metabolite_name", GRLdf_output$IS_reason[which(GRLdf_output$IS)]))
    both_confirmed_IS_and_d <- sum(grepl("confirmed IS ", GRLdf_output$IS_reason[which(GRLdf_output$IS)]) & grepl("d in Metabolite_name", GRLdf_output$IS_reason[which(GRLdf_output$IS)]))

    only_matched_IS <- sum(grepl("match with", GRLdf_output$IS_reason[which(GRLdf_output$IS)]) & !grepl("d in Metabolite_name", GRLdf_output$IS_reason[which(GRLdf_output$IS)]))
    both_matched_IS_and_d <- sum(grepl("match with", GRLdf_output$IS_reason[which(GRLdf_output$IS)]) & grepl("d in Metabolite_name", GRLdf_output$IS_reason[which(GRLdf_output$IS)]))

    only_d <- sum(grepl("d in Metabolite_name", GRLdf_output$IS_reason[which(GRLdf_output$IS)]) & !grepl("confirmed IS ", GRLdf_output$IS_reason[which(GRLdf_output$IS)]) & !grepl("match with", GRLdf_output$IS_reason[which(GRLdf_output$IS)]))


    cat(paste0("\n\n ", polarity, ":\n  ", sum(GRLdf_output$IS, na.rm = TRUE), " IS found"))

    if (sum(only_confirmed_IS, both_confirmed_IS_and_d, only_matched_IS, both_matched_IS_and_d, only_d)>0) {
      cat(", of which\n")
      if (only_confirmed_IS>0) {
        cat(paste0("      ", only_confirmed_IS, " just manually confirmed\n"))
      }
      if (both_confirmed_IS_and_d>0) {
        cat(paste0("      ", both_confirmed_IS_and_d, " just manually confirmed and containing d in Metabolite name\n"))
      }
      if (only_matched_IS>0) {
        cat(paste0("      ", only_matched_IS, " matched\n"))
      }
      if (both_matched_IS_and_d>0) {
        cat(paste0("      ", both_matched_IS_and_d, " matched and containing d in Metabolite name\n"))
      }
      if (only_d>0) {
        cat(paste0("      ", only_d, " containing d in Metabolite name\n"))
      }
    }
  }





  GRL_output <- GRL

  if (is.null(IS_table)) {

    if (!is.null(GRL$NEG)) {checking_GRL_findIS_ondf(GRLdf = GRL$NEG, polarity = "NEG", check_d = check_d, is_null_IS_table = TRUE, ask = ask)}
    if (!is.null(GRL$POS)) {checking_GRL_findIS_ondf(GRLdf = GRL$POS, polarity = "POS", check_d = check_d, is_null_IS_table = TRUE, ask = ask)}
    if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_findIS_ondf(GRLdf = GRL$NEG, polarity = "NEG", is_null_IS_table = TRUE, check_d = check_d, ppm_error = ppm_error, rt_window = rt_window, ask = ask)}
    if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_findIS_ondf(GRLdf = GRL$POS, polarity = "POS", is_null_IS_table = TRUE, check_d = check_d, ppm_error = ppm_error, rt_window = rt_window, ask = ask)}


  } else {

    if (!is.null(GRL$NEG)) {checking_GRL_findIS_ondf(GRLdf = GRL$NEG, polarity = "NEG", check_d = check_d, is_null_IS_table = FALSE, ask = ask)}
    if (!is.null(GRL$POS)) {checking_GRL_findIS_ondf(GRLdf = GRL$POS, polarity = "POS", check_d = check_d, is_null_IS_table = FALSE, ask = ask)}
    if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_findIS_ondf(GRLdf = GRL$NEG, polarity = "NEG", is_null_IS_table = FALSE, check_d = check_d, ppm_error = ppm_error, rt_window = rt_window, ask = ask,
                                                              IS_table_cheked = IS_table_cheked, columns_with_names = columns_with_names, columns_with_neutral_formula = columns_with_neutral_formula, columns_with_neutral_mass = columns_with_neutral_mass, columns_with_MASS_TO_ACTUALLY_USE = columns_with_MASS_TO_ACTUALLY_USE, columns_with_rt = columns_with_rt,
                                                              columns_with_MASS_TO_ACTUALLY_USE_min = columns_with_MASS_TO_ACTUALLY_USE_min, columns_with_MASS_TO_ACTUALLY_USE_max = columns_with_MASS_TO_ACTUALLY_USE_max, columns_with_rt_min = columns_with_rt_min, columns_with_rt_max = columns_with_rt_max)}
    if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_findIS_ondf(GRLdf = GRL$POS, polarity = "POS", is_null_IS_table = FALSE, check_d = check_d, ppm_error = ppm_error, rt_window = rt_window, ask = ask,
                                                              IS_table_cheked = IS_table_cheked, columns_with_names = columns_with_names, columns_with_neutral_formula = columns_with_neutral_formula, columns_with_neutral_mass = columns_with_neutral_mass, columns_with_MASS_TO_ACTUALLY_USE = columns_with_MASS_TO_ACTUALLY_USE, columns_with_rt = columns_with_rt,
                                                              columns_with_MASS_TO_ACTUALLY_USE_min = columns_with_MASS_TO_ACTUALLY_USE_min, columns_with_MASS_TO_ACTUALLY_USE_max = columns_with_MASS_TO_ACTUALLY_USE_max, columns_with_rt_min = columns_with_rt_min, columns_with_rt_max = columns_with_rt_max)}

  }

  if (!is.null(GRL$NEG)) {finalmessage_GRL_findIS_ondf(GRLdf_output = GRL_output$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {finalmessage_GRL_findIS_ondf(GRLdf_output = GRL_output$POS, polarity = "POS")}


  cat("\n")

  return(GRL_output)
}
