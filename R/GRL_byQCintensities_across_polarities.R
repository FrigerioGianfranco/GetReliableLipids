#' Get reliable lipids by keeping the unique closer for retention time.
#'
#' Given a list imported with GRL_importMSDIAL, it suggests which features could be reliable lipids based on duplicate patterns when the retention time is similar. Considering across the NEG and POS polarity.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param rt_window numeric. The Retention Time window within which the features with the same annotated name will be grouped.
#' @param QC_colnames NULL or a character vector, or a list with two character vector elements. The pattern to recognise QCs in the column names. If NULL, column containing 'QC' will be automatically considered.
#' @param only_on_kept logical. If TRUE (the default) it will run the check on features initially TRUE in the 'kept' column; if FALSE, on all features.
#' @param RTcolumn character of length 1. The name of the column containing the retention time data.
#' @param pattern_to_remove character of length 2. The string that you need to remove from sample names to make them the same across NEG and POS.
#'
#'
#' @return A data frame with the combined NEG and POS data, and with three additional columns: group_byQCintensities_across_polarities, kept_byQCintensities_across_polarities, reason_byQCintensities_across_polarities.
#'
#'
#' @export
GRL_byQCintensities_across_polarities <- function(GRL, rt_window = 0.5, QC_colnames = NULL, only_on_kept = TRUE, RTcolumn = "Average_Rt.min_", pattern_to_remove = c("_NEG", "_POS")) {

  checkGRL(GRL)
  if (is.null(GRL$NEG) | is.null(GRL$POS)) {stop("Both GRL$NEG and GRL$POS must be present to run this function that works across polarities")}

  if (length(rt_window)!=1) {stop("rt_window must be a single positive number")}
  if (is.na(rt_window)) {stop("rt_window must be a single positive number")}
  if (!is.numeric(rt_window)) {stop("rt_window must be a single positive number")}
  if (rt_window<0) {stop("rt_window must be a single positive number")}

  if (is.null(QC_colnames)) {
    QC_colnames <- list(NEG = c("QC"),
                        POS = c("QC"))
    QC_colnames_was_NULL <- TRUE
  } else {
    if (!is.list(QC_colnames)) {
      if (!is.character(QC_colnames)) {
        stop("QC_colnames must be NULL, a list, or a character vector")
      } else {
        QC_colnames <- list(NEG = QC_colnames,
                            POS = QC_colnames)
      }
    } else {
      if (length(QC_colnames)>2) {stop("If a list, QC_colnames should not be longer than two elements")}
      if (is.null(names(QC_colnames))) {stop("If a list, QC_colnames must have as element names 'NEG' and/or 'POS'")}
      if (!all(names(QC_colnames) %in% c("NEG", "POS"))) {stop("If a list, QC_colnames must have as element names 'NEG' and/or 'POS'")}
      if (any(duplicated(names(QC_colnames)))) {stop("If a list, QC_colnames must have as element names 'NEG' and/or 'POS', but not both the same")}
      if (!is.null(GRL$NEG)) {
        if (!"NEG" %in% names(QC_colnames)) {stop("If a list, QC_colnames must have as element name 'NEG' since the NEG table is present in GRL")}
      }
      if (!is.null(GRL$POS)) {
        if (!"POS" %in% names(QC_colnames)) {stop("If a list, QC_colnames must have as element name 'POS' since the POS table is present in GRL")}
      }
    }
    QC_colnames_was_NULL <- FALSE
  }

  if (length(only_on_kept)!=1) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (!is.logical(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (is.na(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}

  if (length(RTcolumn)!=1) {stop("RTcolumn must be a character of length 1")}
  if (is.na(RTcolumn)) {stop("RTcolumn must not be a missing value")}
  if (!is.character(RTcolumn)) {stop("RTcolumn must be a character")}

  if (length(pattern_to_remove)!=2) {stop("pattern_to_remove must be a character of length 2")}
  if (any(is.na(pattern_to_remove))) {stop("pattern_to_remove must not contain missing values")}
  if (!is.character(pattern_to_remove)) {stop("pattern_to_remove must be a character vector")}


  checking_GRL_unique_ondf_and_get_QCcols <- function(GRLdf, polarity, QC_colnamesdf, QC_colnames_was_NULL, RTcolumn) {
    if (!RTcolumn%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named '", RTcolumn, "'. You could also check what to pass to the RTcolumn argument."))}
    if (!is.numeric(pull(GRLdf, RTcolumn))) {stop(paste0("The column '", RTcolumn, "' of GRL$", polarity, " must contain numerical values!"))}
    if (any(is.na(pull(GRLdf, RTcolumn)))) {stop(paste0("The column '", RTcolumn, "' of GRL$", polarity, " must not contain missing values!"))}
    if (!"Metabolite_name"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Metabolite_name'"))}
    if (!"Alignment_ID"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Alignment_ID'"))}
    if (any(duplicated(GRLdf$Alignment_ID))) {stop(paste0("The column 'Alignment_ID' of GRL$", polarity, " contains duplicated!"))}
    if ("IS"%in%colnames(GRLdf)) {
      if (!is.logical(GRLdf$IS)) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must be logical!"))}
      if (any(is.na(GRLdf$IS))) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must not contain mising values!"))}
    }

    if (QC_colnames_was_NULL) {
      if (!any(grepl("QC", colnames(GRLdf), fixed = TRUE))) {stop(paste0("In GRL$", polarity, ", no 'QC' can be found among the column names"))}
      potential_QC_cols <- character()
      for (i_QC_colnamesdf in seq(length(QC_colnamesdf))) {
        potential_QC_cols <- c(potential_QC_cols, colnames(GRLdf)[which(grepl(QC_colnamesdf[i_QC_colnamesdf], colnames(GRLdf), fixed = TRUE))])
      }
      actual_QC_cols <- unique(potential_QC_cols)
      is_numeric_actual_QC_cols <- rep(NA, length(actual_QC_cols))
      for (i_actual_QC_cols in seq(length(actual_QC_cols))) {
        is_numeric_actual_QC_cols[i_actual_QC_cols] <- is.numeric(pull(GRLdf, actual_QC_cols[i_actual_QC_cols]))
      }
      if (!any(is_numeric_actual_QC_cols)) {stop(paste0("In GRL$", polarity, " none of the following columns are numeric:\n'",
                                                        paste0(actual_QC_cols, collapse = "'\n'"), "'"))}
    } else {
      check_vector_valid_QC_colnamesdf <- rep(NA, length(QC_colnamesdf))
      potential_QC_cols <- character()
      for (i_QC_colnamesdf in seq(length(QC_colnamesdf))) {
        check_vector_valid_QC_colnamesdf[i_QC_colnamesdf] <- any(grepl(QC_colnamesdf[i_QC_colnamesdf], colnames(GRLdf), fixed = TRUE))
        potential_QC_cols <- c(potential_QC_cols, colnames(GRLdf)[which(grepl(QC_colnamesdf[i_QC_colnamesdf], colnames(GRLdf), fixed = TRUE))])
      }
      if (!all(check_vector_valid_QC_colnamesdf)) {
        stop(paste0("In GRL$", polarity, " the following column names indicated in the QC_colnames argument cannot be found:\n'",
                    paste0(QC_colnamesdf[!check_vector_valid_QC_colnamesdf], collapse = "'\n'"), "'"))
      }
      actual_QC_cols <- unique(potential_QC_cols)
      actual_QC_cols <- actual_QC_cols[which(!actual_QC_cols%in%c("group_byQCintensities_within_polarity", "kept_byQCintensities_within_polarity", "reason_byQCintensities_within_polarity",
                                                                  "group_byQCintensities_across_polarities", "kept_byQCintensities_across_polarities", "reason_byQCintensities_across_polarities"))]
      is_numeric_actual_QC_cols <- rep(NA, length(actual_QC_cols))
      for (i_actual_QC_cols in seq(length(actual_QC_cols))) {
        is_numeric_actual_QC_cols[i_actual_QC_cols] <- is.numeric(pull(GRLdf, actual_QC_cols[i_actual_QC_cols]))
      }
      if (!any(is_numeric_actual_QC_cols)) {stop(paste0("In GRL$", polarity, " none of the following columns are numeric:\n'",
                                                        paste0(actual_QC_cols, collapse = "', '"), "'"))}
    }

    actual_QC_cols_num <- actual_QC_cols[is_numeric_actual_QC_cols]

    new_columns <- c("group_byQCintensities_across_polarities", "kept_byQCintensities_across_polarities", "reason_byQCintensities_across_polarities")
    if (any(new_columns%in%colnames(GRLdf))) {
      warning(paste0("The following columns were alread present in GRL$", polarity, ", and now they will be replaced",
                     paste0(new_columns[which(new_columns%in%colnames(GRLdf))], collapse = "\n")))
    }

    return(actual_QC_cols_num)
  }

  GRL_NEG <- GRL$NEG
  GRL_POS <- GRL$POS

  actual_QC_cols_num_NEG <- checking_GRL_unique_ondf_and_get_QCcols(GRLdf = GRL_NEG, polarity = "NEG", QC_colnamesdf = QC_colnames$NEG, QC_colnames_was_NULL = QC_colnames_was_NULL, RTcolumn = RTcolumn)
  actual_QC_cols_num_POS <- checking_GRL_unique_ondf_and_get_QCcols(GRLdf = GRL_POS, polarity = "POS", QC_colnamesdf = QC_colnames$POS, QC_colnames_was_NULL = QC_colnames_was_NULL, RTcolumn = RTcolumn)

  if (length(actual_QC_cols_num_NEG)!=length(actual_QC_cols_num_POS)) {
    cat(paste0("\n The columns considered as QCs in NEG are the following:\n  '",
               paste0(actual_QC_cols_num_NEG, collapse = "'\n  '"), "'\n"))
    cat(paste0("\n The columns considered as QCs in POS are the following:\n  '",
               paste0(actual_QC_cols_num_POS, collapse = "'\n  '"), "'\n"))

    stop("The columns considered as QCs in NEG and in POS are not of the same length, so they cannot be matched!\n
         Consider specifying exactly which QC columns you wish to consider with the argument 'QC_colnames'")


  } else {

    cat("\n The columns considered as QCs in NEG and POS, respectively, are the following and matched in this way:\n")
    for (i_QC_col in seq(length(actual_QC_cols_num_NEG))) {
      cat(paste0("  '", actual_QC_cols_num_NEG[i_QC_col], "' <=> '", actual_QC_cols_num_POS[i_QC_col], "'\n"))
    }
  }


  GRL_NEG_QCs <- GRL_NEG[,c("Alignment_ID", "Metabolite_name", RTcolumn, actual_QC_cols_num_NEG)]
  GRL_POS_QCs <- GRL_POS[,c("Alignment_ID", "Metabolite_name", RTcolumn, actual_QC_cols_num_POS)]

  for (i_actual_QC_cols_num_NEG in seq(length(actual_QC_cols_num_NEG))) {
    if (any(is.na(pull(GRL_NEG_QCs, actual_QC_cols_num_NEG[i_actual_QC_cols_num_NEG])))) {
      for (i_row in which(is.na(pull(GRL_NEG_QCs, actual_QC_cols_num_NEG[i_actual_QC_cols_num_NEG])))) {
        GRL_NEG_QCs[i_row, actual_QC_cols_num_NEG[i_actual_QC_cols_num_NEG]] <- 0
      }
    }
  }
  for (i_actual_QC_cols_num_POS in seq(length(actual_QC_cols_num_POS))) {
    if (any(is.na(pull(GRL_POS_QCs, actual_QC_cols_num_POS[i_actual_QC_cols_num_POS])))) {
      for (i_row in which(is.na(pull(GRL_POS_QCs, actual_QC_cols_num_POS[i_actual_QC_cols_num_POS])))) {
        GRL_POS_QCs[i_row, actual_QC_cols_num_POS[i_actual_QC_cols_num_POS]] <- 0
      }
    }
  }

  if (length(which(names(pattern_to_remove)=="NEG"))==1) {
    pattern_to_remove_NEG_i <- which(names(pattern_to_remove)=="NEG")
  } else {
    pattern_to_remove_NEG_i <- 1L
  }
  if (length(which(names(pattern_to_remove)=="POS"))==1) {
    pattern_to_remove_POS_i <- which(names(pattern_to_remove)=="POS")
  } else {
    pattern_to_remove_POS_i <- 2L
  }

  colnames(GRL_NEG) <- str_remove_all(colnames(GRL_NEG), pattern_to_remove[pattern_to_remove_NEG_i])
  colnames(GRL_POS) <- str_remove_all(colnames(GRL_POS), pattern_to_remove[pattern_to_remove_POS_i])

  GRL_NEG <- add_column(GRL_NEG,
                        polarity = rep("NEG", nrow(GRL_NEG)),
                        .before = 1)
  GRL_POS <- add_column(GRL_POS,
                        polarity = rep("POS", nrow(GRL_POS)),
                        .before = 1)

  GRL_togheter <- bind_rows(GRL_NEG, GRL_POS)


  sse <- function(i, j) {
    m <- j - i + 1
    sum_x  <- pref[j + 1]  - pref[i]
    sum_x2 <- pref2[j + 1] - pref2[i]
    sum_x2 - (sum_x^2 / m)
  }


  if ("group_byQCintensities_across_polarities" %in% colnames(GRL_togheter)) {
    GRL_togheter <- select(GRL_togheter, -group_byQCintensities_across_polarities)
  }
  if ("kept_byQCintensities_across_polarities" %in% colnames(GRL_togheter)) {
    GRL_togheter <- select(GRL_togheter, -kept_byQCintensities_across_polarities)
  }
  if ("reason_byQCintensities_across_polarities" %in% colnames(GRL_togheter)) {
    GRL_togheter <- select(GRL_togheter, -reason_byQCintensities_across_polarities)
  }

  GRL_togheter_output <- add_column(GRL_togheter,
                                    group_byQCintensities_across_polarities = rep(NA_character_, nrow(GRL_togheter)),
                                    kept_byQCintensities_across_polarities = rep(NA, nrow(GRL_togheter)),
                                    reason_byQCintensities_across_polarities = rep(NA_character_, nrow(GRL_togheter)),
                                    .before = "kept")


  if ("IS"%in%colnames(GRL_togheter)) {
    consider_IS <- TRUE
  } else {
    consider_IS <- FALSE
  }


  if (only_on_kept) {
    i_to_check <- which(GRL_togheter$kept)
  } else {
    i_to_check <- seq(nrow(GRL_togheter))
  }

  if (consider_IS) {
    i_to_check <- i_to_check[which(!i_to_check%in%which(GRL_togheter$IS))]
  }

  GRL_togheter_to_check <- GRL_togheter_output[i_to_check,]


  a_cool_progress_bar <- progress::progress_bar$new(format = paste0("  [:bar] :percent | :current/:total unique lipid names"),
                                                    total = length(unique(GRL_togheter_to_check$Metabolite_name)),
                                                    clear = FALSE,
                                                    width = 75,
                                                    show_after = 0)
  a_cool_progress_bar$tick(0)

  for (uni_met_name in unique(GRL_togheter_to_check$Metabolite_name)) {

    GRL_togheter_to_check_fil <- filter(GRL_togheter_to_check, Metabolite_name == uni_met_name)

    if (nrow(GRL_togheter_to_check_fil) == 1) {

      thisidx <- which(GRL_togheter_output$Alignment_ID == GRL_togheter_to_check_fil$Alignment_ID &
                         GRL_togheter_output$polarity == GRL_togheter_to_check_fil$polarity)

      GRL_togheter_output$kept_byQCintensities_across_polarities[thisidx] <- TRUE
      GRL_togheter_output$reason_byQCintensities_across_polarities[thisidx] <- "unique"

    } else {

      GRL_togheter_to_check_fil <- arrange(GRL_togheter_to_check_fil, !!sym(RTcolumn))

      vals <- pull(GRL_togheter_to_check_fil, RTcolumn)
      n <- length(vals)

      pref  <- c(0, cumsum(vals))
      pref2 <- c(0, cumsum(vals^2))

      best_n_groups <- rep(Inf, n)
      best_sse <- rep(Inf, n)
      best_start <- integer(n)

      for (j in seq(n)) {

        possible_starts <- which(vals[j] - vals[seq(j)] <= rt_window)

        for (i in possible_starts) {

          if (i == 1) {
            n_groups <- 1
          } else {
            n_groups <- best_n_groups[i - 1] + 1
          }

          if (i == 1) {
            total_sse <- sse(i, j)
          } else {
            total_sse <- best_sse[i - 1] + sse(i, j)
          }

          if (
            n_groups < best_n_groups[j] ||
            (n_groups == best_n_groups[j] && total_sse < best_sse[j])
          ) {
            best_n_groups[j] <- n_groups
            best_sse[j] <- total_sse
            best_start[j] <- i
          }
        }
      }

      groups_sorted <- integer(n)
      intervals <- list()
      j <- n

      while (j >= 1) {
        i <- best_start[j]
        intervals <- c(list(c(i, j)), intervals)
        j <- i - 1
      }

      for (g in seq_along(intervals)) {
        idx <- intervals[[g]][1]:intervals[[g]][2]
        groups_sorted[idx] <- g
      }

      groups_sorted_names <- zero_prefixing(groups_sorted, highest = 99, additional_prefix = paste0(uni_met_name, " - gr"))

      GRL_togheter_to_check_fil$group_byQCintensities_across_polarities <- groups_sorted_names

      for (gr in unique(GRL_togheter_to_check_fil$group_byQCintensities_across_polarities)) {

        GRL_togheter_to_check_fil_thisgr <- filter(GRL_togheter_to_check_fil, group_byQCintensities_across_polarities == gr)

        if (nrow(GRL_togheter_to_check_fil_thisgr) == 1) {

          thissidx <- which(GRL_togheter_output$Alignment_ID == GRL_togheter_to_check_fil_thisgr$Alignment_ID &
                              GRL_togheter_output$polarity == GRL_togheter_to_check_fil_thisgr$polarity)

          GRL_togheter_output$group_byQCintensities_across_polarities[thissidx] <- gr
          GRL_togheter_output$kept_byQCintensities_across_polarities[thissidx] <- TRUE
          GRL_togheter_output$reason_byQCintensities_across_polarities[thissidx] <- "unique in group"

        } else {

          tie <- FALSE

          length_QCs <- length(colnames(GRL_NEG_QCs))-3

          cols_intens_QC_extracted <-  paste0("cols_intens_QC_extracted_number_", seq(length_QCs))

          GRL_togheter_to_check_fil_thisgr[,cols_intens_QC_extracted] <- 0
          for (i_GRL_togheter_to_check_fil_thisgr in seq(nrow(GRL_togheter_to_check_fil_thisgr))) {
            if (GRL_togheter_to_check_fil_thisgr$polarity[i_GRL_togheter_to_check_fil_thisgr] == "NEG") {
              GRL_togheter_to_check_fil_thisgr[i_GRL_togheter_to_check_fil_thisgr, cols_intens_QC_extracted] <- GRL_NEG_QCs[which(GRL_NEG_QCs$Alignment_ID==GRL_togheter_to_check_fil_thisgr$Alignment_ID[i_GRL_togheter_to_check_fil_thisgr]), 4:length(GRL_NEG_QCs)]
            } else if (GRL_togheter_to_check_fil_thisgr$polarity[i_GRL_togheter_to_check_fil_thisgr] == "POS") {
              GRL_togheter_to_check_fil_thisgr[i_GRL_togheter_to_check_fil_thisgr, cols_intens_QC_extracted] <- GRL_POS_QCs[which(GRL_POS_QCs$Alignment_ID==GRL_togheter_to_check_fil_thisgr$Alignment_ID[i_GRL_togheter_to_check_fil_thisgr]), 4:length(GRL_POS_QCs)]
            }
          }

          where_is_highest <- rep(NA_integer_, length_QCs)
          names(where_is_highest) <- cols_intens_QC_extracted

          for (QC_col in cols_intens_QC_extracted) {
            if (length(which(pull(GRL_togheter_to_check_fil_thisgr, QC_col) == max(pull(GRL_togheter_to_check_fil_thisgr, QC_col)))) == 1) {
              where_is_highest[QC_col] <- which(pull(GRL_togheter_to_check_fil_thisgr, QC_col) == max(pull(GRL_togheter_to_check_fil_thisgr, QC_col)))
            }
          }

          where_is_highest <- where_is_highest[which(!is.na(where_is_highest))]

          if (length(where_is_highest)==0) {
            tie <- TRUE
          } else {
            summarising_where_is_highest <- table(where_is_highest)
            the_top_highest <- as.integer(names(summarising_where_is_highest)[summarising_where_is_highest == max(summarising_where_is_highest)])

            if (length(the_top_highest)!=1) {
              tie <- TRUE
            }
          }

          if (tie) {
            mean_QCs <- rep(NA_real_, nrow(GRL_togheter_to_check_fil_thisgr))
            sum_QCs <- rep(NA_real_, nrow(GRL_togheter_to_check_fil_thisgr))
            median_QCs <- rep(NA_real_, nrow(GRL_togheter_to_check_fil_thisgr))

            for (i_GRL_togheter_to_check_fil_thisgr in seq(nrow(GRL_togheter_to_check_fil_thisgr))) {
              QC_intensities <- as.numeric(GRL_togheter_to_check_fil_thisgr[i_GRL_togheter_to_check_fil_thisgr, cols_intens_QC_extracted])

              mean_QCs[i_GRL_togheter_to_check_fil_thisgr] <- mean(QC_intensities, na.rm = TRUE)
              sum_QCs[i_GRL_togheter_to_check_fil_thisgr] <- sum(QC_intensities, na.rm = TRUE)
              median_QCs[i_GRL_togheter_to_check_fil_thisgr] <- median(QC_intensities, na.rm = TRUE)
            }

            if (length(which(mean_QCs==max(mean_QCs, na.rm = TRUE)))==1) {
              the_top_highest <- which(mean_QCs==max(mean_QCs, na.rm = TRUE))
            } else if (length(which(sum_QCs==max(sum_QCs, na.rm = TRUE)))==1) {
              the_top_highest <- which(sum_QCs==max(sum_QCs, na.rm = TRUE))
            } else if (length(which(median_QCs==max(median_QCs, na.rm = TRUE)))==1) {
              the_top_highest <- which(median_QCs==max(median_QCs, na.rm = TRUE))
            } else {
              the_top_highest <- 1
            }
          }

          the_highest_Alignment_ID <- GRL_togheter_to_check_fil_thisgr$Alignment_ID[the_top_highest]
          the_highest_polarity <- GRL_togheter_to_check_fil_thisgr$polarity[the_top_highest]

          the_not_highest_Alignment_IDs <- GRL_togheter_to_check_fil_thisgr$Alignment_ID[-the_top_highest]
          the_not_highest_polarity <- GRL_togheter_to_check_fil_thisgr$polarity[-the_top_highest]

          GRL_togheter_output$group_byQCintensities_across_polarities[which(GRL_togheter_output$Alignment_ID==the_highest_Alignment_ID & GRL_togheter_output$polarity==the_highest_polarity)] <- gr
          GRL_togheter_output$kept_byQCintensities_across_polarities[which(GRL_togheter_output$Alignment_ID==the_highest_Alignment_ID & GRL_togheter_output$polarity==the_highest_polarity)] <- TRUE
          GRL_togheter_output$reason_byQCintensities_across_polarities[which(GRL_togheter_output$Alignment_ID==the_highest_Alignment_ID & GRL_togheter_output$polarity==the_highest_polarity)] <- "highest in group"

          for (this_not_highest_i in seq(length(the_not_highest_Alignment_IDs))) {

            this_not_highest_Alignment_ID <- the_not_highest_Alignment_IDs[this_not_highest_i]
            this_not_highest_polarity <- the_not_highest_polarity[this_not_highest_i]

            GRL_togheter_output$group_byQCintensities_across_polarities[which(GRL_togheter_output$Alignment_ID==this_not_highest_Alignment_ID & GRL_togheter_output$polarity==this_not_highest_polarity)] <- gr
            GRL_togheter_output$kept_byQCintensities_across_polarities[which(GRL_togheter_output$Alignment_ID==this_not_highest_Alignment_ID & GRL_togheter_output$polarity==this_not_highest_polarity)] <- FALSE
            GRL_togheter_output$reason_byQCintensities_across_polarities[which(GRL_togheter_output$Alignment_ID==this_not_highest_Alignment_ID & GRL_togheter_output$polarity==this_not_highest_polarity)] <- paste0("dropped over ", the_highest_polarity, "_", the_highest_Alignment_ID)
            GRL_togheter_output$kept[which(GRL_togheter_output$Alignment_ID==this_not_highest_Alignment_ID & GRL_togheter_output$polarity==this_not_highest_polarity)] <- FALSE
          }
        }
      }
    }
    a_cool_progress_bar$tick()
  }


  cat(paste0("\n\nAmong the ", nrow(GRL_togheter_to_check), " features considered,\n ",
             sum(GRL_togheter_output$reason_byQCintensities_across_polarities=="unique", na.rm = TRUE), " are already unique, so kept\n ",
             sum(GRL_togheter_output$reason_byQCintensities_across_polarities=="unique in group", na.rm = TRUE), " are unique within their RT window group, so kept\n ",
             sum(GRL_togheter_output$reason_byQCintensities_across_polarities=="highest in group", na.rm = TRUE), " are the highest within their RT window group, so kept\n ",
             sum(grepl("dropped over", GRL_togheter_output$reason_byQCintensities_across_polarities), na.rm = TRUE), " were dropped over the highest one within their RT window group\n ",
             " So, considering also the IS (", sum(GRL_togheter_output$IS, na.rm = FALSE) ,"), the total number of kept is ", sum(GRL_togheter_output$kept, na.rm = TRUE), ".\n---\n"))

  return(GRL_togheter_output)
}

