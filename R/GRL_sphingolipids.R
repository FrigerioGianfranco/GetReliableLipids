#' Get reliable sphingolipids.
#'
#' Given a table imported with GRL_importMSDIAL, it suggest which features to consider as reliable sphingolipids.
#'
#' @param GRL a table imported with GRL_importMSDIAL.
#'
#' @return The tibble with more columns indicating which features to remove and why.
#'
#' @export
GRL_sphingolipids <- function(GRL) {

  if (!is.data.frame(GRL)) {stop("GRL must be a data frame")}
  if (!"kept"%in%colnames(GRL)) {stop("GRL should contain a column names 'kept'")}
  if (!"Metabolite_name"%in%colnames(GRL)) {stop("GRL should contain a column names 'Metabolite_name'")}
  if (!"Ontology"%in%colnames(GRL)) {stop("GRL should contain a column names 'Metabolite_name'")}
  if ("IS"%in%colnames(GRL)) {
    if (!is.logical(GRL$IS)) {stop("if the column 'IS' is present, it must be logical!")}
    if (any(is.na(GRL$IS))) {stop("if the column 'IS' is present, it must not contain mising values!")}
    consider_IS <- TRUE
  } else {
    consider_IS <- FALSE
  }

  GRL_output <- add_column(GRL,
                           kept_sphingolipids_chain_summed = rep(NA, nrow(GRL)),
                           kept_sphingolipids_chain_separated = rep(NA, nrow(GRL)),
                           reason_sphingolipids_chain_summed = rep(NA_character_, nrow(GRL)),
                           reason_sphingolipids_chain_separated = rep(NA_character_, nrow(GRL)),
                           kept_sphingolipids = rep(NA, nrow(GRL)),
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
      if (!is.na(GRL$Ontology[i])) {
        the_metabolite_name <- GRL$Metabolite_name[i]
        if (startsWith(the_metabolite_name, "w/o MS2:")) {the_metabolite_name <- str_remove_all(the_metabolite_name, "w/o MS2:")}
        go_on <- TRUE
        if (startsWith(GRL$Ontology[i], "Cer") | startsWith(GRL$Ontology[i], "HexCer") | startsWith(GRL$Ontology[i], "Hex2Cer") | startsWith(GRL$Ontology[i], "Hex3Cer")) {

          if (startsWith(GRL$Ontology[i], "Cer")) {
            ont <- "Cer"
          } else if (startsWith(GRL$Ontology[i], "HexCer")) {
            ont <- "HexCer"
          } else if (startsWith(GRL$Ontology[i], "Hex2Cer")) {
            ont <- "Hex2Cer"
          } else if (startsWith(GRL$Ontology[i], "Hex3Cer")) {
            ont <- "Hex3Cer"
          }

          three_chians_ont <- paste0(ont, c("_EBDS", "_EODS", "_EOS"))

          if (GRL$Ontology[i] %in% three_chians_ont) {
            n_chains <- 3
          } else {
            n_chains <- 2
          }

          if (!startsWith(the_metabolite_name, ont)) {stop(paste0("in ", pull(GRL, 1)[i], ", the Ontology sarts with '", ont, "', but the Metabolite_name does't starts with '", ont, "'"))}
          if (grepl("\\|", the_metabolite_name)) {

            summed_and_separated_present <- TRUE

            name_chain_summed <- str_split(the_metabolite_name, "\\|", n = 2, simplify = TRUE)[1,1]
            name_chain_separated <- str_split(the_metabolite_name, "\\|", n = 2, simplify = TRUE)[1,2]

            if (!startsWith(name_chain_separated, ont)) {stop(paste0("in ", pull(GRL, 1)[i], ", the Ontology sarts with '", ont, "', but the chain separated in the Metabolite_name does't starts with '", ont, "'"))}

            first_chain  <- str_match(name_chain_separated, paste0(ont, "\\s*(\\d+:\\d+);"))[, 2]
            second_chain  <- str_extract(name_chain_separated, "(?<=/)\\d+:\\d+(?=\\D|$)")

            if (n_chains == 3) {
              if (!grepl("\\(FA", name_chain_separated)) {stop(paste0("in ", pull(GRL, 1)[i], ", the Ontology suppose the structure to have three chains, but the chain separated in the Metabolite_name does't contain 'FA (...'"))}
              third_chain <- str_match(name_chain_separated, "\\(FA\\s*(\\d+:\\d+)\\)")[, 2]
            }

          } else {

            summed_and_separated_present <- FALSE

            name_chain_summed <- the_metabolite_name

          }

        } else if (GRL$Ontology[i] == "SM") {

          n_chains <- 2

          if (!startsWith(the_metabolite_name, "SM")) {stop(paste0("in ", pull(GRL, 1)[i], ", the Ontology is 'SM', but the Metabolite_name does't starts with 'SM'"))}

          if (grepl("\\|", the_metabolite_name)) {

            summed_and_separated_present <- TRUE

            name_chain_summed <- str_split(the_metabolite_name, "\\|", n = 2, simplify = TRUE)[1,1]
            name_chain_separated <- str_split(the_metabolite_name, "\\|", n = 2, simplify = TRUE)[1,2]

            if (!startsWith(name_chain_separated, "SM")) {stop(paste0("in ", pull(GRL, 1)[i], ", the Ontology is 'SM', but the chain separated in the Metabolite_name does't starts with 'SM'"))}

            first_chain  <- str_match(name_chain_separated, "SM\\s*(\\d+:\\d+);")[, 2]
            second_chain  <- str_extract(name_chain_separated, "(?<=/)\\d+:\\d+(?=\\D|$)")

          } else {
            summed_and_separated_present <- FALSE

            name_chain_summed <- the_metabolite_name

          }
        } else if (GRL$Ontology[i] == "Sph") {

          n_chains <- 1
          summed_and_separated_present <- FALSE

          if (!startsWith(the_metabolite_name, "SPB")) {stop(paste0("in ", pull(GRL, 1)[i], ", the Ontology is 'Sph', but the Metabolite_name does't starts with 'SPB'"))}

          name_chain_summed <- the_metabolite_name

        } else {
          go_on <- FALSE
        }

        if (go_on) {
          if (summed_and_separated_present) {

            info_matrix <- matrix(NA_integer_, nrow = 2, ncol = n_chains)
            rownames(info_matrix) <- c("C", "insaturations")

            info_matrix[1,1] <- as.integer(strsplit(first_chain , ":", fixed = TRUE)[[1]][1])
            info_matrix[2,1] <- as.integer(strsplit(first_chain , ":", fixed = TRUE)[[1]][2])

            if (n_chains >= 2) {
              info_matrix[1,2] <- as.integer(strsplit(second_chain , ":", fixed = TRUE)[[1]][1])
              info_matrix[2,2] <- as.integer(strsplit(second_chain , ":", fixed = TRUE)[[1]][2])
            }
            if (n_chains >= 3) {
              info_matrix[1,3] <- as.integer(strsplit(third_chain , ":", fixed = TRUE)[[1]][1])
              info_matrix[2,3] <- as.integer(strsplit(third_chain , ":", fixed = TRUE)[[1]][2])
            }
          }

          total_C <- as.integer(str_match(name_chain_summed , "\\s(\\d+):")[, 2])
          total_insaturations <- as.integer(str_extract(name_chain_summed, "(?<=:)\\d+"))



          if (summed_and_separated_present) {


            if (info_matrix[1,1]==16 | info_matrix[1,1]==18) {first_chain_C_ok <- TRUE} else {first_chain_C_ok <- FALSE}
            if (info_matrix[2,1]==0 | info_matrix[2,1]==1 | info_matrix[2,1]==2) {first_chain_insaturations_ok <- TRUE} else {first_chain_insaturations_ok <- FALSE}

            if (info_matrix[1,2] %% 2L == 1L) {second_chain_C_odd <- TRUE} else {second_chain_C_odd <- FALSE}
            if (info_matrix[1,2] < 16) {second_chain_C_less16 <- TRUE} else {second_chain_C_less16 <- FALSE}
            if (info_matrix[1,2] > 28) {second_chain_C_greater28 <- TRUE} else {second_chain_C_greater28 <- FALSE}

            if (n_chains == 2) {
              if (all(first_chain_C_ok & first_chain_insaturations_ok & !second_chain_C_odd & !second_chain_C_less16 & !second_chain_C_greater28)) {
                GRL_output$kept_sphingolipids_chain_separated[i] <- TRUE
                GRL_output$reason_sphingolipids_chain_separated[i] <- "valid chain separated"
              } else if ((info_matrix[1,2]==16 | info_matrix[1,2]==18) & (info_matrix[2,2]==0 | info_matrix[2,2]==1 | info_matrix[2,2]==2) & info_matrix[1,1] %% 2L == 0L & info_matrix[1,1]>=16 & info_matrix[1,1]<=28) {
                GRL_output$kept_sphingolipids_chain_separated[i] <- TRUE
                GRL_output$reason_sphingolipids_chain_separated[i] <- "valid chain separated BUT with exchanged chains"
              } else {
                GRL_output$kept_sphingolipids_chain_separated[i] <- FALSE
                the_reasons <- character()
                if (!first_chain_C_ok) {the_reasons <- c(the_reasons, "first chain not 16 or 18")}
                if (!first_chain_insaturations_ok) {the_reasons <- c(the_reasons, "first chain more than 2 insaturations")}
                if (second_chain_C_odd) {the_reasons <- c(the_reasons, "second chain odd C")}
                if (second_chain_C_less16) {the_reasons <- c(the_reasons, "second chain less than 16 C")}
                if (second_chain_C_greater28) {the_reasons <- c(the_reasons, "second chain greater than 28 C")}
                GRL_output$reason_sphingolipids_chain_separated[i] <- paste0(the_reasons, collapse = "; ")
              }
            } else if (n_chains == 3) {

              if (info_matrix[1,3] %% 2L == 1L) {third_chain_C_odd <- TRUE} else {third_chain_C_odd <- FALSE}
              if (info_matrix[1,3] < 16) {third_chain_C_less16 <- TRUE} else {third_chain_C_less16 <- FALSE}
              if (info_matrix[1,3] > 28) {third_chain_C_greater28 <- TRUE} else {third_chain_C_greater28 <- FALSE}

              if (all(first_chain_C_ok & first_chain_insaturations_ok & !second_chain_C_odd & !second_chain_C_less16 & !second_chain_C_greater28 & !third_chain_C_odd & !third_chain_C_less16 & !third_chain_C_greater28)) {
                GRL_output$kept_sphingolipids_chain_separated[i] <- TRUE
                GRL_output$reason_sphingolipids_chain_separated[i] <- "valid chain separated"
              } else if (((info_matrix[1,2]==16 | info_matrix[1,2]==18) & (info_matrix[2,2]==0 | info_matrix[2,2]==1 | info_matrix[2,2]==2) & info_matrix[1,1] %% 2L == 0L & info_matrix[1,1]>=16 & info_matrix[1,1]<=28 & info_matrix[1,3] %% 2L == 0L & info_matrix[1,3]>=16 & info_matrix[1,3]<=28)|
                         ((info_matrix[1,2]==16 | info_matrix[1,2]==18) & (info_matrix[2,2]==0 | info_matrix[2,2]==1 | info_matrix[2,2]==2) & info_matrix[1,3] %% 2L == 0L & info_matrix[1,3]>=16 & info_matrix[1,3]<=28 & info_matrix[1,1] %% 2L == 0L & info_matrix[1,1]>=16 & info_matrix[1,1]<=28)|
                         ((info_matrix[1,3]==16 | info_matrix[1,3]==18) & (info_matrix[2,3]==0 | info_matrix[2,3]==1 | info_matrix[2,3]==2) & info_matrix[1,1] %% 2L == 0L & info_matrix[1,1]>=16 & info_matrix[1,1]<=28 & info_matrix[1,2] %% 2L == 0L & info_matrix[1,2]>=16 & info_matrix[1,2]<=28)|
                         ((info_matrix[1,3]==16 | info_matrix[1,3]==18) & (info_matrix[2,3]==0 | info_matrix[2,3]==1 | info_matrix[2,3]==2) & info_matrix[1,2] %% 2L == 0L & info_matrix[1,2]>=16 & info_matrix[1,2]<=28 & info_matrix[1,1] %% 2L == 0L & info_matrix[1,1]>=16 & info_matrix[1,1]<=28)) {
                GRL_output$kept_sphingolipids_chain_separated[i] <- TRUE
                GRL_output$reason_sphingolipids_chain_separated[i] <- "valid chain separated BUT with exchanged chains"
              } else {
                GRL_output$kept_sphingolipids_chain_separated[i] <- FALSE
                the_reasons <- character()
                if (!first_chain_C_ok) {the_reasons <- c(the_reasons, "first chain not 16 or 18")}
                if (!first_chain_insaturations_ok) {the_reasons <- c(the_reasons, "first chain more than 2 insaturations")}
                if (second_chain_C_odd) {the_reasons <- c(the_reasons, "second chain odd C")}
                if (second_chain_C_less16) {the_reasons <- c(the_reasons, "second chain less than 16 C")}
                if (second_chain_C_greater28) {the_reasons <- c(the_reasons, "second chain greater than 28 C")}
                if (third_chain_C_odd) {the_reasons <- c(the_reasons, "second chain odd C")}
                if (third_chain_C_less16) {the_reasons <- c(the_reasons, "second chain less than 16 C")}
                if (third_chain_C_greater28) {the_reasons <- c(the_reasons, "second chain greater than 28 C")}
                GRL_output$reason_sphingolipids_chain_separated[i] <- paste0(the_reasons, collapse = "; ")
              }
            }
          }



          if (n_chains == 1) {
            min_C <- 16
            max_C <- 28
            n_chains_text <- "1chain"
          } else if (n_chains == 2) {
            min_C <- 16+16
            max_C <- 18+28
            n_chains_text <- "2chains"
          } else if (n_chains == 3) {
            min_C <- 16+16+16
            max_C <- 18+28+28
            n_chains_text <- "3chains"
          }

          if (total_C %% 2L == 1L) {total_C_odd <- TRUE} else {total_C_odd <- FALSE}
          if (total_C < min_C) {total_C_toolow <- TRUE} else {total_C_toolow <- FALSE}
          if (total_C > max_C) {total_C_toohigh <- TRUE} else {total_C_toohigh <- FALSE}

          if (!total_C_odd & !total_C_toolow & !total_C_toohigh) {
            GRL_output$kept_sphingolipids_chain_summed[i] <- TRUE

            GRL_output$reason_sphingolipids_chain_summed[i] <- "valid chian summed"

          } else {
            GRL_output$kept_sphingolipids_chain_summed[i] <- FALSE
            the_reasons <- character()
            if (total_C_odd) {the_reasons <- c(the_reasons, "odd C")}
            if (total_C_toolow) {the_reasons <- c(the_reasons, paste0("total C less than ", min_C, " in a ", n_chains_text, " structure"))}
            if (total_C_toohigh) {the_reasons <- c(the_reasons, paste0("total C greater than ", max_C, " in a ", n_chains_text, " structure"))}
            GRL_output$reason_sphingolipids_chain_summed[i] <- paste0(the_reasons, collapse = "; ")
          }

          if (any(c(GRL_output$kept_sphingolipids_chain_summed[i], GRL_output$kept_sphingolipids_chain_separated[i]), na.rm = TRUE)) {
            GRL_output$kept_sphingolipids[i] <- TRUE
          } else {
            GRL_output$kept_sphingolipids[i] <- FALSE
          }

          if (!GRL_output$kept_sphingolipids[i]) {
            GRL_output$kept[i] <- FALSE
          }
        }
      }
    }
  }

  cat(paste0("\n\n ",
             sum(GRL_output$kept_sphingolipids==FALSE, na.rm = TRUE)+sum(GRL_output$kept_sphingolipids, na.rm = TRUE), " sphingolipids assessed:\n  ",
             sum(GRL_output$kept_sphingolipids==FALSE, na.rm = TRUE), " considered not reliable.\n  ",
             sum(GRL_output$kept_sphingolipids, na.rm = TRUE), " sphingolipids kept.\n\n"))

  return(GRL_output)
}


