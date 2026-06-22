#' Get reliable lipids by order of retention times.
#'
#' Given a list imported with GRL_importMSDIAL, it suggests which features could be reliable lipids based on their retention time order. This function makes sense only if we consider all the insaturations as cis (which is the most common thing for endogenous lipids anyway).
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param ontologies  NULL, or a data frame, or a character vector of length 1 with a file name in the local working directory of a table. Such table must contain the information about the ontologies to consider, similarly to the table reported in extdata (which is the table that will be used if NULL is passed).
#' @param only_on_kept logical. If TRUE (the default) it will run the check on features initially TRUE in the 'kept' column; if FALSE, on all features.
#' @param RTcolumn character of length 1. The name of the column containing the retention time data.
#' @param reversed_phase logical. If TRUE, it consider the evaluation of retention times order for a reversed phase cinematography, specifically it expects higher RT for higher number of carbon atoms, for lower insaturations, and for lower oxigen atoms. If FALSE, it consider the opposite.
#' @param permissive Logical. If TRUE, features that are valid in at least one of the RTgroups they were grouped in will be kept, if FALSE, they are kept only if they are valid in all their RTgroups.
#' @param tab_group_RTorder_name character of length 1. The name that will be used to create the group_RTorder table, both in the current working environment, and exported as .tsv file.
#'
#' @return The list in which the tables have two additional columns (kept_byRT, reason_byRT).
#'
#'
#' @export
GRL_byRTorder <- function(GRL, ontologies = "GRL_bynames_ontologies.tsv", only_on_kept = TRUE, RTcolumn = "Average_Rt.min_", reversed_phase = TRUE, permissive = TRUE, tab_group_RTorder_name = "tab_groups_RTorder") {

  checkGRL(GRL)

  if (is.null(ontologies)) {
    ontologies_tab_cheking <- read_tsv(system.file("extdata", filename = "GRL_ontologies.tsv", package = "GetReliableLipids", mustWork = TRUE), show_col_types = FALSE)
    cat(" - The ontologies reference table is being used.\n")
  } else if (is.character(ontologies)) {
    if (length(ontologies)!=1) {stop("If a character, ontologies must be of length 1")}
    if (is.na(ontologies)) {stop("ontologies must not be NA")}

    if (endsWith(tolower(ontologies), ".txt") | endsWith(tolower(ontologies), ".tsv")) {
      ontologies_tab_cheking <- read_tsv(ontologies, show_col_types = FALSE)
    } else if (endsWith(tolower(ontologies), ".csv")) {
      ontologies_tab_cheking <- read_csv(ontologies, show_col_types = FALSE)
    } else if (endsWith(tolower(ontologies), ".xlsx") | endsWith(tolower(ontologies), ".xls")) {
      ontologies_tab_cheking <- read_excel(ontologies)
    } else {
      stop("If a character, ontologies must ends in .txt, .tsv, .csv, .xlsx, or .xls")
    }
    cat(paste0(" - The imported file '", ontologies, "' is being used as ontologies table.\n"))
  } else if (is.data.frame(ontologies)) {
    ontologies_tab_cheking <- as_tibble(ontologies)
    cat(paste0(" - The dataframe passed to the argument ontologies is being used as ontologies table.\n"))
  } else {
    stop("ontologies must be NULL, a character with a file name, or a data frame")
  }

  categorydf <- tibble(abbr = c("FA", "GL", "GP", "PR", "SL", "SP", "ST"),
                       normalnames = c("Fatty acyls", "Glycerolipids", "Glycerophospholipids", "Prenol Lipids", "Saccharolipids", "Sphingolipids", "Sterol Lipids"),
                       CAPnospacenames = c("FATTYACYLS", "GLYCEROLIPIDS", "GLYCEROPHOSPHOLIPIDS", "PRENOLLIPIDS", "SACCHAROLIPIDS", "SPHINGOLIPIDS", "STEROLLIPIDS"))

  category_CHOICES <- c(categorydf$abbr, categorydf$CAPnospacenames)

  colnames(ontologies_tab_cheking) <- str_replace(colnames(ontologies_tab_cheking), "^.", ~ str_to_lower(.x))
  if (any(duplicated(colnames(ontologies_tab_cheking)))) {stop("There must not be duplicated names in the column names of the ontologies tables")}
  if (!all(c("ontology", "to_consider", "category", "n_chain")%in%colnames(ontologies_tab_cheking))) {stop(paste0("the following columns are missing from the ontologies table:\n       ",
                                                                                                                  paste0(c("ontology", "to_consider", "category", "n_chain")[which(!c("ontology", "to_consider", "category", "n_chain")%in%colnames(ontologies_tab_cheking))], collapse = "    ")))}

  ontologies_tab_all <- tibble(ontology = rep(NA_character_, nrow(ontologies_tab_cheking)),
                               to_consider = rep(NA, nrow(ontologies_tab_cheking)),
                               category = rep(NA_character_, nrow(ontologies_tab_cheking)),
                               n_chain = rep(NA_integer_, nrow(ontologies_tab_cheking)))

  for (oi in 1:nrow(ontologies_tab_cheking)) {
    if (is.na(ontologies_tab_cheking$ontology[oi])) {stop(paste0("In the ontologies table, row ", oi, ", column ontology, there is a missing value"))}
    ontologies_tab_all$ontology[oi] <- as.character(ontologies_tab_cheking$ontology[oi])

    ontologies_tab_all$to_consider[oi] <- as.logical(ontologies_tab_cheking$to_consider[oi])
    if (is.na(ontologies_tab_all$to_consider[oi])) {stop(paste0("In the ontologies table, row ", oi, ", to_consider column, '", ontologies_tab_cheking$to_consider[oi] , "' is not a valid as that must be TRUE or FALSE"))}

    this_category <- ontologies_tab_cheking$category[oi]
    this_category <- toupper(gsub("[^\\p{L}\\p{N}]", "", this_category, perl = TRUE))
    this_category <- category_CHOICES[pmatch(this_category, category_CHOICES)]
    if (is.na(this_category)) {stop(paste0("In the ontologies table, row ", oi, ", '"  , ontologies_tab_cheking$category[oi], "' is not a valid category"))}
    if (this_category %in% categorydf$CAPnospacenames) {
      this_category <- categorydf$abbr[which(categorydf$CAPnospacenames==this_category)]
    }
    ontologies_tab_all$category[oi] <- this_category

    if (!is.na(ontologies_tab_cheking$n_chain[oi])) {
      if (as.integer(ontologies_tab_cheking$n_chain[oi]) != ontologies_tab_cheking$n_chain[oi]) {stop(paste0("In the ontologies table, row ", oi, ", n_chain column, '", ontologies_tab_cheking$n_chain[oi] , "' is not a valid integer number"))}
      if (as.integer(ontologies_tab_cheking$n_chain[oi]) < 0 | as.integer(ontologies_tab_cheking$n_chain[oi]) > 6) {stop(paste0("In the ontologies table, row ", oi, ", n_chain column, '", ontologies_tab_cheking$n_chain[oi] , "' is not a valid number"))}
      ontologies_tab_all$n_chain[oi] <- as.integer(ontologies_tab_cheking$n_chain[oi])
    }
  }

  ontologies_tab_dplc <- filter(ontologies_tab_all, to_consider)

  for (ont in unique(ontologies_tab_dplc$ontology)) {
    ontologies_tab_dplc_fil <- filter(ontologies_tab_dplc, ontology == ont)
    if (nrow(ontologies_tab_dplc_fil)>1) {
      if (!all(ontologies_tab_dplc_fil$category==ontologies_tab_dplc_fil$category[1])) {stop(paste0("In the ontologies table, the ontology ", ont, " does not have a consistent category"))}
      if (any(is.na(ontologies_tab_dplc_fil$n_chain))) {
        if (!all(is.na(ontologies_tab_dplc_fil$n_chain))) {stop(paste0("In the ontologies table, the ontology ", ont, " does not have a consistent n_chain"))}
      } else {
        if (!all(ontologies_tab_dplc_fil$n_chain==ontologies_tab_dplc_fil$n_chain[1])) {stop(paste0("In the ontologies table, the ontology ", ont, " does not have a consistent n_chain"))}
      }
    }
  }

  ontologies_tab <- filter(ontologies_tab_dplc, !duplicated(ontology))

  for (ooi in 1:nrow(ontologies_tab)) {
    if (is.na(ontologies_tab$n_chain[ooi])) {
      ontologies_tab$n_chain[ooi] <- 0L
    }
  }

  if (length(only_on_kept)!=1) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (!is.logical(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (is.na(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}

  if (length(RTcolumn)!=1) {stop("RTcolumn must be a character of length 1")}
  if (is.na(RTcolumn)) {stop("RTcolumn must not be a missing value")}
  if (!is.character(RTcolumn)) {stop("RTcolumn must be a character")}

  if (length(reversed_phase)!=1) {stop("reversed_phase must be exclusively TRUE or FALSE")}
  if (!is.logical(reversed_phase)) {stop("reversed_phase must be exclusively TRUE or FALSE")}
  if (is.na(reversed_phase)) {stop("reversed_phase must be exclusively TRUE or FALSE")}

  if (length(permissive)!=1) {stop("permissive must be exclusively TRUE or FALSE")}
  if (!is.logical(permissive)) {stop("permissive must be exclusively TRUE or FALSE")}
  if (is.na(permissive)) {stop("permissive must be exclusively TRUE or FALSE")}

  if (length(tab_group_RTorder_name)!=1) {stop("tab_group_RTorder_name must be a character of length 1")}
  if (is.na(tab_group_RTorder_name)) {stop("tab_group_RTorder_name must not be a missing value")}
  if (!is.character(tab_group_RTorder_name)) {stop("tab_group_RTorder_name must be a character")}

  getting_table_chains_components <- function(the_chain_name) {

    the_chain_name_cleaned <- str_extract_all(the_chain_name, "\\d+:\\d+(?:[^A-Za-z0-9:/_]*O\\d*)?(?:[^A-Za-z:/_]*\\d*OH)?")[[1]]

    chain_tibble_out <- tibble(n_C = rep(NA_integer_, length(the_chain_name_cleaned)),
                               n_ins = rep(NA_integer_, length(the_chain_name_cleaned)),
                               n_O =  rep(NA_integer_, length(the_chain_name_cleaned)))

    if (length(the_chain_name_cleaned)>0) {
      for (i in 1:length(the_chain_name_cleaned)) {
        chain_tibble_out$n_C[i] <- as.integer(str_match(the_chain_name_cleaned[i], "([0-9]+):")[, 2])
        chain_tibble_out$n_ins[i] <- as.integer(str_match(the_chain_name_cleaned[i], ":(\\d+)")[, 2])
        if (grepl("OH", the_chain_name_cleaned[i])) {
          OHn <- str_match(the_chain_name_cleaned[i], "\\d+:\\d+[^A-Za-z]*?(\\d*)OH")[, 2]
          if (is.na(OHn)) {OHn <- 1}
          if (OHn == "") {OHn <- 1}
          chain_tibble_out$n_O[i] <- as.integer(OHn) - 1L
        } else if (grepl("O", the_chain_name_cleaned[i])) {
          On <- str_match(the_chain_name_cleaned[i], "\\d+:\\d+[^A-Za-z0-9]*O(\\d*)")[, 2]
          if (is.na(On)) {On <- 1}
          if (On == "") {On <- 1}
          chain_tibble_out$n_O[i] <- as.integer(On)
        } else {
          chain_tibble_out$n_O[i] <- 0L
        }
      }
    }

    return(chain_tibble_out)
  }

  flag_block_aware_RT_flow <- function(df_ord, order_verse) {

    block <- df_ord$n_evaluated
    rt <- df_ord$RT

    n <- nrow(df_ord)

    best_n_blocks <- rep(1L, n)
    best_n_rows <- rep(1L, n)

    previous_best <- replicate(n, integer(0), simplify = FALSE)

    order_ok <- function(previous_rt, current_rt) previous_rt <= current_rt

    better_score <- function(blocks_a, rows_a, blocks_b, rows_b) {
      blocks_a > blocks_b |
        (blocks_a == blocks_b & rows_a > rows_b)
    }

    same_score <- function(blocks_a, rows_a, blocks_b, rows_b) {
      blocks_a == blocks_b & rows_a == rows_b
    }

    for (i in seq_len(n)) {

      previous_rows <- seq_len(i - 1L)

      if (order_verse=="increasing") {
        candidates <- previous_rows[rt[previous_rows] <= rt[i]]
      } else if (order_verse=="decreasing") {
        candidates <- previous_rows[rt[previous_rows] >= rt[i]]
      }

      for (j in candidates) {

        add_new_block <- as.integer(block[j] != block[i])

        candidate_n_blocks <- best_n_blocks[j] + add_new_block
        candidate_n_rows <- best_n_rows[j] + 1L

        if (better_score(candidate_n_blocks,
                         candidate_n_rows,
                         best_n_blocks[i],
                         best_n_rows[i])) {

          best_n_blocks[i] <- candidate_n_blocks
          best_n_rows[i] <- candidate_n_rows
          previous_best[[i]] <- j

        } else if (same_score(candidate_n_blocks,
                              candidate_n_rows,
                              best_n_blocks[i],
                              best_n_rows[i])) {

          previous_best[[i]] <- c(previous_best[[i]], j)
        }
      }
    }

    optimal_n_blocks <- max(best_n_blocks)

    optimal_n_rows <- max(best_n_rows[best_n_blocks == optimal_n_blocks])

    end_rows <- which(best_n_blocks == optimal_n_blocks &
                        best_n_rows == optimal_n_rows)

    keep <- rep(FALSE, n)

    rows_to_visit <- end_rows

    while (length(rows_to_visit) > 0) {

      current_row <- rows_to_visit[1]
      rows_to_visit <- rows_to_visit[-1]

      if (!keep[current_row]) {
        keep[current_row] <- TRUE
        rows_to_visit <- c(rows_to_visit, previous_best[[current_row]])
      }
    }

    df_ord_with_sense <- df_ord
    df_ord_with_sense$makes_sense <- keep

    return(df_ord_with_sense)
  }


  checking_GRL_byRTorder_ondf <- function(GRLdf, polarity) {
    if (!RTcolumn%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named '", RTcolumn, "'. You could also check what to pass to the RTcolumn argument."))}
    if (!"Ontology"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Ontology'"))}
    if (!"Alignment_ID"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Alignment_ID'"))}
    if (!"Metabolite_name"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Metabolite_name'"))}

    if ("IS"%in%colnames(GRLdf)) {
      if (!is.logical(GRLdf$IS)) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must be logical!"))}
      if (any(is.na(GRLdf$IS))) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must not contain mising values!"))}
    }
    new_columns <- c("kept_byRTorder", "reason_byRTorder")
    if (any(new_columns%in%colnames(GRLdf))) {
      warning(paste0("The following columns were alread present in GRL$", polarity, ", and now they will be replaced",
                     paste0(new_columns[which(new_columns%in%colnames(GRLdf))], collapse = " ")))
    }
  }

  GRL_byRTorder_ondf <- function(GRLdf, polarity, ontologies_tab, only_on_kept, RTcolumn, reversed_phase, permissive) {

    if ("kept_byRTorder" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -kept_byRTorder)
    }
    if ("reason_byRTorder" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -reason_byRTorder)
    }

    if ("IS"%in%colnames(GRLdf)) {
      consider_IS <- TRUE
    } else {
      consider_IS <- FALSE
    }

    GRLdf_output <- add_column(GRLdf,
                               kept_byRTorder = rep(NA, nrow(GRLdf)),
                               reason_byRTorder = rep(NA_character_, nrow(GRLdf)),
                               .before = "kept")

    if (only_on_kept) {
      for_loop_i_vector <- which(GRLdf$kept)
    } else {
      for_loop_i_vector <- seq(nrow(GRLdf))
    }


    tab_for_checking_the_order <- tibble(row_original_df = integer(),
                                         ontology = character(),
                                         category = character(),
                                         chain_summed_n_C = integer(),
                                         chain_summed_n_ins = integer(),
                                         chain_summed_n_O = integer(),
                                         chain_separated1_n_C = integer(),
                                         chain_separated1_n_ins = integer(),
                                         chain_separated1_n_O = integer(),
                                         chain_separated2_n_C = integer(),
                                         chain_separated2_n_ins = integer(),
                                         chain_separated2_n_O = integer(),
                                         chain_separated3_n_C = integer(),
                                         chain_separated3_n_ins = integer(),
                                         chain_separated3_n_O = integer(),
                                         chain_separated4_n_C = integer(),
                                         chain_separated4_n_ins = integer(),
                                         chain_separated4_n_O = integer(),
                                         chain_separated5_n_C = integer(),
                                         chain_separated5_n_ins = integer(),
                                         chain_separated5_n_O = integer(),
                                         chain_separated6_n_C = integer(),
                                         chain_separated6_n_ins = integer(),
                                         chain_separated6_n_O = integer())

    a_cool_progress_bar_part1 <- progress::progress_bar$new(format = paste0("   ", polarity, ", part 1 of 2: reading names [:bar] :percent | :current/:total features"),
                                                            total = length(for_loop_i_vector),
                                                            clear = FALSE,
                                                            width = 105,
                                                            show_after = 0)
    a_cool_progress_bar_part1$tick(0)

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

        if (!GRLdf$Ontology[i]%in%ontologies_tab$ontology) {

          GRLdf_output$kept_byRTorder[i] <- TRUE
          GRLdf_output$reason_byRTorder[i] <- "not evaluated"

        } else {

          this_metabolite_name <- GRLdf$Metabolite_name[i]
          if (startsWith(this_metabolite_name, "w/o MS2:")) {this_metabolite_name <- str_remove_all(this_metabolite_name, "w/o MS2:")}

          this_ontology <- GRLdf$Ontology[i]
          this_category <- ontologies_tab$category[which(ontologies_tab$ontology==this_ontology)]
          this_n_chain <- ontologies_tab$n_chain[which(ontologies_tab$ontology==this_ontology)]
          chains_to_consider <- 1:this_n_chain

          if (this_n_chain==0) {
            GRLdf_output$kept_byRTorder[i] <- TRUE
            GRLdf_output$reason_byRTorder[i] <- "not evaluated"
          } else {

            tab_for_checking_the_order_new_row <- tibble(row_original_df = i,
                                                         ontology = this_ontology,
                                                         category = this_category,
                                                         chain_summed_n_C = NA_integer_,
                                                         chain_summed_n_ins = NA_integer_,
                                                         chain_summed_n_O = NA_integer_,
                                                         chain_separated1_n_C = NA_integer_,
                                                         chain_separated1_n_ins = NA_integer_,
                                                         chain_separated1_n_O = NA_integer_,
                                                         chain_separated2_n_C = NA_integer_,
                                                         chain_separated2_n_ins = NA_integer_,
                                                         chain_separated2_n_O = NA_integer_,
                                                         chain_separated3_n_C = NA_integer_,
                                                         chain_separated3_n_ins = NA_integer_,
                                                         chain_separated3_n_O = NA_integer_,
                                                         chain_separated4_n_C = NA_integer_,
                                                         chain_separated4_n_ins = NA_integer_,
                                                         chain_separated4_n_O = NA_integer_,
                                                         chain_separated5_n_C = NA_integer_,
                                                         chain_separated5_n_ins = NA_integer_,
                                                         chain_separated5_n_O = NA_integer_,
                                                         chain_separated6_n_C = NA_integer_,
                                                         chain_separated6_n_ins = NA_integer_,
                                                         chain_separated6_n_O = NA_integer_)

            name_chain_summed <- NA_character_
            name_chain_separated <- NA_character_
            if (grepl("\\|", this_metabolite_name)) {
              name_chain_summed <- str_split(this_metabolite_name, "\\|", n = 2, simplify = TRUE)[1,1]
              name_chain_separated <- str_split(this_metabolite_name, "\\|", n = 2, simplify = TRUE)[1,2]
            } else if (this_n_chain==1) {
              name_chain_separated <- this_metabolite_name
            } else if (str_count(this_metabolite_name, ":")>1) {
              name_chain_separated <- this_metabolite_name
            } else {
              name_chain_summed <- this_metabolite_name
            }


            if (!is.na(name_chain_summed)) {
              this_chain_tibble_summed <- getting_table_chains_components(name_chain_summed)

              if (nrow(this_chain_tibble_summed)>0) {
                this_chain_tibble_summed <- this_chain_tibble_summed[1,]
                tab_for_checking_the_order_new_row$chain_summed_n_C <- this_chain_tibble_summed$n_C
                tab_for_checking_the_order_new_row$chain_summed_n_ins <- this_chain_tibble_summed$n_ins
                tab_for_checking_the_order_new_row$chain_summed_n_O <- this_chain_tibble_summed$n_O
              }
            }

            if (!is.na(name_chain_separated)) {
              this_chain_tibble_separated <- getting_table_chains_components(name_chain_separated)
              this_chain_tibble_separated <- add_column(this_chain_tibble_separated,
                                                        chain = 1:nrow(this_chain_tibble_separated),
                                                        .before = 1)

              if (nrow(this_chain_tibble_separated)>0) {
                if (nrow(this_chain_tibble_separated)>this_n_chain) {
                  this_chain_tibble_separated <- this_chain_tibble_separated[chains_to_consider,]
                }
                if (nrow(this_chain_tibble_separated)<this_n_chain) {
                  this_n_chain <- nrow(this_chain_tibble_separated)
                  chains_to_consider <- 1:this_n_chain
                }
              }

              if (1 %in% this_chain_tibble_separated$chain) {
                tab_for_checking_the_order_new_row$chain_separated1_n_C <- this_chain_tibble_separated$n_C[which(this_chain_tibble_separated$chain==1)]
                tab_for_checking_the_order_new_row$chain_separated1_n_ins <- this_chain_tibble_separated$n_ins[which(this_chain_tibble_separated$chain==1)]
                tab_for_checking_the_order_new_row$chain_separated1_n_O <- this_chain_tibble_separated$n_O[which(this_chain_tibble_separated$chain==1)]
              }
              if (2 %in% this_chain_tibble_separated$chain) {
                tab_for_checking_the_order_new_row$chain_separated2_n_C <- this_chain_tibble_separated$n_C[which(this_chain_tibble_separated$chain==2)]
                tab_for_checking_the_order_new_row$chain_separated2_n_ins <- this_chain_tibble_separated$n_ins[which(this_chain_tibble_separated$chain==2)]
                tab_for_checking_the_order_new_row$chain_separated2_n_O <- this_chain_tibble_separated$n_O[which(this_chain_tibble_separated$chain==2)]
              }
              if (3 %in% this_chain_tibble_separated$chain) {
                tab_for_checking_the_order_new_row$chain_separated3_n_C <- this_chain_tibble_separated$n_C[which(this_chain_tibble_separated$chain==3)]
                tab_for_checking_the_order_new_row$chain_separated3_n_ins <- this_chain_tibble_separated$n_ins[which(this_chain_tibble_separated$chain==3)]
                tab_for_checking_the_order_new_row$chain_separated3_n_O <- this_chain_tibble_separated$n_O[which(this_chain_tibble_separated$chain==3)]
              }
              if (4 %in% this_chain_tibble_separated$chain) {
                tab_for_checking_the_order_new_row$chain_separated4_n_C <- this_chain_tibble_separated$n_C[which(this_chain_tibble_separated$chain==4)]
                tab_for_checking_the_order_new_row$chain_separated4_n_ins <- this_chain_tibble_separated$n_ins[which(this_chain_tibble_separated$chain==4)]
                tab_for_checking_the_order_new_row$chain_separated4_n_O <- this_chain_tibble_separated$n_O[which(this_chain_tibble_separated$chain==4)]
              }
              if (5 %in% this_chain_tibble_separated$chain) {
                tab_for_checking_the_order_new_row$chain_separated5_n_C <- this_chain_tibble_separated$n_C[which(this_chain_tibble_separated$chain==5)]
                tab_for_checking_the_order_new_row$chain_separated5_n_ins <- this_chain_tibble_separated$n_ins[which(this_chain_tibble_separated$chain==5)]
                tab_for_checking_the_order_new_row$chain_separated5_n_O <- this_chain_tibble_separated$n_O[which(this_chain_tibble_separated$chain==5)]
              }
              if (6 %in% this_chain_tibble_separated$chain) {
                tab_for_checking_the_order_new_row$chain_separated6_n_C <- this_chain_tibble_separated$n_C[which(this_chain_tibble_separated$chain==6)]
                tab_for_checking_the_order_new_row$chain_separated6_n_ins <- this_chain_tibble_separated$n_ins[which(this_chain_tibble_separated$chain==6)]
                tab_for_checking_the_order_new_row$chain_separated6_n_O <- this_chain_tibble_separated$n_O[which(this_chain_tibble_separated$chain==6)]
              }
            }

            tab_for_checking_the_order <- bind_rows(tab_for_checking_the_order,
                                                    tab_for_checking_the_order_new_row)
          }
        }
      }

      a_cool_progress_bar_part1$tick()
    }

    tab_groups_RTorder <- tibble(group_RTorder = character(),
                                 polarity = character(),
                                 ontology = character(),
                                 category = character(),
                                 chian_type = character(),
                                 what_fixed = character(),
                                 what_evaluated  = character(),
                                 row_original_df = integer(),
                                 Alignment_ID = character(),
                                 Metabolite_name = character(),
                                 n_evaluated = integer(),
                                 RT = numeric(),
                                 makes_sense = logical())

    grRTorder_count <- 0L


    a_cool_progress_bar_part2 <- progress::progress_bar$new(format = paste0("   ", polarity, ", part 2 of 2: bulding the 'groups_RTorder' table [:bar] :percent | :current/:total ontologies"),
                                                            total = length(unique(tab_for_checking_the_order$ontology)),
                                                            clear = FALSE,
                                                            width = 105,
                                                            show_after = 0)
    a_cool_progress_bar_part2$tick(0)

    for (uni_ont in unique(tab_for_checking_the_order$ontology)) {

      tab_for_checking_the_order_this_uni_ont <- filter(tab_for_checking_the_order, ontology == uni_ont)

      if (nrow(tab_for_checking_the_order_this_uni_ont) > 0) {

        chian_type_to_consider_here <- c(ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_summed_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_summed_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_summed_n_ins)),
                                                "chain_summed",
                                                NA),
                                         ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_separated1_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated1_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated1_n_ins)),
                                                "chain_separated1",
                                                NA),
                                         ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_separated2_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated2_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated2_n_ins)),
                                                "chain_separated2",
                                                NA),
                                         ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_separated3_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated3_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated3_n_ins)),
                                                "chain_separated3",
                                                NA),
                                         ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_separated4_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated4_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated4_n_ins)),
                                                "chain_separated4",
                                                NA),
                                         ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_separated5_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated5_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated5_n_ins)),
                                                "chain_separated5",
                                                NA),
                                         ifelse(any(!is.na(tab_for_checking_the_order_this_uni_ont$chain_separated6_n_C) | !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated6_n_ins)| !is.na(tab_for_checking_the_order_this_uni_ont$chain_separated6_n_ins)),
                                                "chain_separated6",
                                                NA))
        chian_type_to_consider_here <- chian_type_to_consider_here[!is.na(chian_type_to_consider_here)]

        if (length(chian_type_to_consider_here)>0) {

          for (this_chian_type in chian_type_to_consider_here) {

            if (this_chian_type=="chain_summed") {
              chain_n_C <- "chain_summed_n_C"
              chain_n_ins <- "chain_summed_n_ins"
              chain_n_O <- "chain_summed_n_O"
            } else if (this_chian_type=="chain_separated1") {
              chain_n_C <- "chain_separated1_n_C"
              chain_n_ins <- "chain_separated1_n_ins"
              chain_n_O <- "chain_separated1_n_O"
            } else if (this_chian_type=="chain_separated2") {
              chain_n_C <- "chain_separated2_n_C"
              chain_n_ins <- "chain_separated2_n_ins"
              chain_n_O <- "chain_separated2_n_O"
            } else if (this_chian_type=="chain_separated3") {
              chain_n_C <- "chain_separated3_n_C"
              chain_n_ins <- "chain_separated3_n_ins"
              chain_n_O <- "chain_separated3_n_O"
            } else if (this_chian_type=="chain_separated4") {
              chain_n_C <- "chain_separated4_n_C"
              chain_n_ins <- "chain_separated4_n_ins"
              chain_n_O <- "chain_separated4_n_O"
            } else if (this_chian_type=="chain_separated5") {
              chain_n_C <- "chain_separated5_n_C"
              chain_n_ins <- "chain_separated5_n_ins"
              chain_n_O <- "chain_separated5_n_O"
            } else if (this_chian_type=="chain_separated6") {
              chain_n_C <- "chain_separated6_n_C"
              chain_n_ins <- "chain_separated6_n_ins"
              chain_n_O <- "chain_separated6_n_O"
            }

            tab_for_checking_the_order_this_uni_ont_this_chian_type <- tab_for_checking_the_order_this_uni_ont[which(!is.na(pull(tab_for_checking_the_order_this_uni_ont, chain_n_C)) | !is.na(pull(tab_for_checking_the_order_this_uni_ont, chain_n_ins)) | !is.na(pull(tab_for_checking_the_order_this_uni_ont, chain_n_ins))),
                                                                                                               c("row_original_df", "ontology", "category", chain_n_C, chain_n_ins, chain_n_O)]
            colnames(tab_for_checking_the_order_this_uni_ont_this_chian_type) <- c("row_original_df", "ontology", "category", "chain_n_C", "chain_n_ins", "chain_n_O")

            if (nrow(tab_for_checking_the_order_this_uni_ont_this_chian_type) > 0) {

              these_unique_n_C <- sort(unique(tab_for_checking_the_order_this_uni_ont_this_chian_type$chain_n_C))
              these_unique_n_ins <- sort(unique(tab_for_checking_the_order_this_uni_ont_this_chian_type$chain_n_ins))
              these_unique_n_O <- sort(unique(tab_for_checking_the_order_this_uni_ont_this_chian_type$chain_n_O))

              tab_n_ins_n_O <- expand_grid(n_ins = these_unique_n_ins,
                                           n_O = these_unique_n_O)
              tab_n_C_n_O <- expand_grid(n_C = these_unique_n_C,
                                         n_O = these_unique_n_O)
              tab_n_C_n_ins <- expand_grid(n_C = these_unique_n_C,
                                           n_ins = these_unique_n_ins)


              for (i_tab_n_ins_n_O in seq(nrow(tab_n_ins_n_O))) {

                tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O <- filter(tab_for_checking_the_order_this_uni_ont_this_chian_type,
                                                                                                     chain_n_ins == tab_n_ins_n_O$n_ins[i_tab_n_ins_n_O],
                                                                                                     chain_n_O == tab_n_ins_n_O$n_O[i_tab_n_ins_n_O])

                length_this_grRTorder <- nrow(tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O)

                if (length_this_grRTorder > 0) {

                  if (length(unique(tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O$chain_n_C)) > 1) {

                    grRTorder_count <- grRTorder_count + 1L

                    this_grRTorder <- zero_prefixing(grRTorder_count,
                                                     highest = 100000,
                                                     additional_prefix = "grRTorder",
                                                     additional_suffix = polarity)

                    tibble_this_grRTorder <- tibble(group_RTorder = rep(this_grRTorder, length_this_grRTorder),
                                                    polarity = rep(polarity, length_this_grRTorder),
                                                    ontology = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O$ontology,
                                                    category = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O$category,
                                                    chian_type = rep(this_chian_type, length_this_grRTorder),
                                                    what_fixed = rep(paste0("n_ins=", tab_n_ins_n_O$n_ins[i_tab_n_ins_n_O], "; n_O=", tab_n_ins_n_O$n_O[i_tab_n_ins_n_O]), length_this_grRTorder),
                                                    what_evaluated  = rep("n_C", length_this_grRTorder),
                                                    row_original_df = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O$row_original_df,
                                                    Alignment_ID = rep(NA_character_, length_this_grRTorder),
                                                    Metabolite_name = rep(NA_character_, length_this_grRTorder),
                                                    n_evaluated = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_ins_n_O$chain_n_C,
                                                    RT = rep(NA_real_, length_this_grRTorder),
                                                    makes_sense = rep(NA, length_this_grRTorder))

                    for (i_tibble_this_grRTorder in seq(nrow(tibble_this_grRTorder))) {
                      tibble_this_grRTorder$Alignment_ID[i_tibble_this_grRTorder] <- GRLdf$Alignment_ID[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                      tibble_this_grRTorder$Metabolite_name[i_tibble_this_grRTorder] <- GRLdf$Metabolite_name[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                      tibble_this_grRTorder$RT[i_tibble_this_grRTorder] <- pull(GRLdf, RTcolumn)[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                    }

                    if (reversed_phase) {
                      tibble_this_grRTorder <- arrange(tibble_this_grRTorder, n_evaluated, RT)
                      tibble_this_grRTorder <- flag_block_aware_RT_flow(tibble_this_grRTorder, order_verse="increasing")
                    } else {
                      tibble_this_grRTorder <- arrange(tibble_this_grRTorder, n_evaluated, desc(RT))
                      tibble_this_grRTorder <- flag_block_aware_RT_flow(tibble_this_grRTorder, order_verse="decreasing")
                    }

                    tab_groups_RTorder <- bind_rows(tab_groups_RTorder, tibble_this_grRTorder)

                  }
                }
              }


              for (i_tab_n_C_n_O in seq(nrow(tab_n_C_n_O))) {

                tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O <- filter(tab_for_checking_the_order_this_uni_ont_this_chian_type,
                                                                                                   chain_n_C == tab_n_C_n_O$n_C[i_tab_n_C_n_O],
                                                                                                   chain_n_O == tab_n_C_n_O$n_O[i_tab_n_C_n_O])

                length_this_grRTorder <- nrow(tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O)

                if (length_this_grRTorder > 0) {

                  if (length(unique(tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O$chain_n_ins)) > 1) {

                    grRTorder_count <- grRTorder_count + 1L

                    this_grRTorder <- zero_prefixing(grRTorder_count,
                                                     highest = 100000,
                                                     additional_prefix = "grRTorder",
                                                     additional_suffix = polarity)

                    tibble_this_grRTorder <- tibble(group_RTorder = rep(this_grRTorder, length_this_grRTorder),
                                                    polarity = rep(polarity, length_this_grRTorder),
                                                    ontology = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O$ontology,
                                                    category = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O$category,
                                                    chian_type = rep(this_chian_type, length_this_grRTorder),
                                                    what_fixed = rep(paste0("n_C=", tab_n_C_n_O$n_C[i_tab_n_C_n_O], "; n_O=", tab_n_C_n_O$n_O[i_tab_n_C_n_O]), length_this_grRTorder),
                                                    what_evaluated  = rep("n_ins", length_this_grRTorder),
                                                    row_original_df = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O$row_original_df,
                                                    Alignment_ID = rep(NA_character_, length_this_grRTorder),
                                                    Metabolite_name = rep(NA_character_, length_this_grRTorder),
                                                    n_evaluated = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_O$chain_n_ins,
                                                    RT = rep(NA_real_, length_this_grRTorder),
                                                    makes_sense = rep(NA, length_this_grRTorder))

                    for (i_tibble_this_grRTorder in seq(nrow(tibble_this_grRTorder))) {
                      tibble_this_grRTorder$Alignment_ID[i_tibble_this_grRTorder] <- GRLdf$Alignment_ID[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                      tibble_this_grRTorder$Metabolite_name[i_tibble_this_grRTorder] <- GRLdf$Metabolite_name[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                      tibble_this_grRTorder$RT[i_tibble_this_grRTorder] <- pull(GRLdf, RTcolumn)[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                    }

                    if (reversed_phase) {
                      tibble_this_grRTorder <- arrange(tibble_this_grRTorder, n_evaluated, desc(RT))
                      tibble_this_grRTorder <- flag_block_aware_RT_flow(tibble_this_grRTorder, order_verse="decreasing")
                    } else {
                      tibble_this_grRTorder <- arrange(tibble_this_grRTorder, n_evaluated, RT)
                      tibble_this_grRTorder <- flag_block_aware_RT_flow(tibble_this_grRTorder, order_verse="increasing")
                    }

                    tab_groups_RTorder <- bind_rows(tab_groups_RTorder, tibble_this_grRTorder)

                  }
                }
              }


              for (i_tab_n_C_n_ins in seq(nrow(tab_n_C_n_ins))) {

                tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins <- filter(tab_for_checking_the_order_this_uni_ont_this_chian_type,
                                                                                                     chain_n_C == tab_n_C_n_ins$n_C[i_tab_n_C_n_ins],
                                                                                                     chain_n_ins == tab_n_C_n_ins$n_ins[i_tab_n_C_n_ins])

                length_this_grRTorder <- nrow(tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins)

                if (length_this_grRTorder > 0) {

                  if (length(unique(tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins$chain_n_O)) > 1) {

                    grRTorder_count <- grRTorder_count + 1L

                    this_grRTorder <- zero_prefixing(grRTorder_count,
                                                     highest = 100000,
                                                     additional_prefix = "grRTorder",
                                                     additional_suffix = polarity)

                    tibble_this_grRTorder <- tibble(group_RTorder = rep(this_grRTorder, length_this_grRTorder),
                                                    polarity = rep(polarity, length_this_grRTorder),
                                                    ontology = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins$ontology,
                                                    category = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins$category,
                                                    chian_type = rep(this_chian_type, length_this_grRTorder),
                                                    what_fixed = rep(paste0("n_C=", tab_n_C_n_ins$n_C[i_tab_n_C_n_ins], "; n_ins=", tab_n_C_n_ins$n_ins[i_tab_n_C_n_ins]), length_this_grRTorder),
                                                    what_evaluated  = rep("n_O", length_this_grRTorder),
                                                    row_original_df = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins$row_original_df,
                                                    Alignment_ID = rep(NA_character_, length_this_grRTorder),
                                                    Metabolite_name = rep(NA_character_, length_this_grRTorder),
                                                    n_evaluated = tab_for_checking_the_order_this_uni_ont_this_chian_type_this_fix_n_C_n_ins$chain_n_O,
                                                    RT = rep(NA_real_, length_this_grRTorder),
                                                    makes_sense = rep(NA, length_this_grRTorder))

                    for (i_tibble_this_grRTorder in seq(nrow(tibble_this_grRTorder))) {
                      tibble_this_grRTorder$Alignment_ID[i_tibble_this_grRTorder] <- GRLdf$Alignment_ID[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                      tibble_this_grRTorder$Metabolite_name[i_tibble_this_grRTorder] <- GRLdf$Metabolite_name[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                      tibble_this_grRTorder$RT[i_tibble_this_grRTorder] <- pull(GRLdf, RTcolumn)[tibble_this_grRTorder$row_original_df[i_tibble_this_grRTorder]]
                    }

                    if (reversed_phase) {
                      tibble_this_grRTorder <- arrange(tibble_this_grRTorder, n_evaluated, desc(RT))
                      tibble_this_grRTorder <- flag_block_aware_RT_flow(tibble_this_grRTorder, order_verse="decreasing")
                    } else {
                      tibble_this_grRTorder <- arrange(tibble_this_grRTorder, n_evaluated, RT)
                      tibble_this_grRTorder <- flag_block_aware_RT_flow(tibble_this_grRTorder, order_verse="increasing")
                    }

                    tab_groups_RTorder <- bind_rows(tab_groups_RTorder, tibble_this_grRTorder)

                  }
                }
              }
            }
          }
        }
      }


      a_cool_progress_bar_part2$tick()
    }


    assign(paste0("tab_group_RTorder_", polarity), tab_groups_RTorder, envir = parent.frame())

    for (i_not_grouped in for_loop_i_vector[which(!for_loop_i_vector%in%unique(tab_groups_RTorder$row_original_df))]) {
      if (is.na(GRLdf_output$kept_byRTorder[i_not_grouped])) {
        GRLdf_output$kept_byRTorder[i_not_grouped] <- TRUE
        GRLdf_output$reason_byRTorder[i_not_grouped] <- "not grouped"
      }
    }

    for (uni_feat_row in unique(tab_groups_RTorder$row_original_df)) {

      tab_groups_RTorder_this_feat_row  <- filter(tab_groups_RTorder, row_original_df==uni_feat_row)

      if (permissive) {
        if (any(tab_groups_RTorder_this_feat_row$makes_sense)) {
          GRLdf_output$kept_byRTorder[uni_feat_row] <- TRUE
        } else {
          GRLdf_output$kept_byRTorder[uni_feat_row] <- FALSE
          GRLdf_output$kept[uni_feat_row] <- FALSE
        }
      } else {
        if (all(tab_groups_RTorder_this_feat_row$makes_sense)) {
          GRLdf_output$kept_byRTorder[uni_feat_row] <- TRUE
        } else {
          GRLdf_output$kept_byRTorder[uni_feat_row] <- FALSE
          GRLdf_output$kept[uni_feat_row] <- FALSE
        }
      }

      these_reasons_vector <- character()
      for (i_this_feat in seq(nrow(tab_groups_RTorder_this_feat_row))) {
        this_reas <- paste0(tab_groups_RTorder_this_feat_row$group_RTorder[i_this_feat], "=", tab_groups_RTorder_this_feat_row$makes_sense[i_this_feat])
        these_reasons_vector <- c(these_reasons_vector, this_reas)
      }

      GRLdf_output$reason_byRTorder[uni_feat_row] <- paste0(these_reasons_vector, collapse = "; ")
    }

    return(GRLdf_output)
  }

  GRL_byRTorder_print_summary_ondfoutput <- function(GRLdf_output, polarity) {
    cat(paste0("\n---\n", polarity, ":\n  Among the ", sum(GRLdf_output$kept_byRTorder + !GRLdf_output$kept_byRTorder, na.rm = TRUE), " features took into account:\n   ",
               sum(GRLdf_output$reason_byRTorder=="not evaluated", na.rm = TRUE), " were not evaluated because the ontology was not to be considered or the chian is not meant to be compared, so kept;\n   ",
               sum(GRLdf_output$reason_byRTorder=="not grouped", na.rm = TRUE), " were not grouped with other lipids for their RTorder evaluation, so kept;\n   ",
               sum(startsWith(GRLdf_output$reason_byRTorder, "grRTorder"), na.rm = TRUE), " were grouped, among which:\n     ",
               sum(startsWith(GRLdf_output$reason_byRTorder, "grRTorder") & GRLdf_output$kept_byRTorder, na.rm = TRUE), " were kept,\n     ",
               sum(startsWith(GRLdf_output$reason_byRTorder, "grRTorder") & !GRLdf_output$kept_byRTorder, na.rm = TRUE), " were not kept.\n ",
               " So, considering everything, including also internal standards, the number of features kept after are ", sum(GRLdf_output$kept, na.rm = TRUE),
               "\n---\n"))
  }

  cat("\n")

  if (!is.null(GRL$NEG)) {checking_GRL_byRTorder_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {checking_GRL_byRTorder_ondf(GRLdf = GRL$POS, polarity = "POS")}

  GRL_output <- GRL

  if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_byRTorder_ondf(GRLdf = GRL$NEG, polarity = "NEG", ontologies_tab = ontologies_tab, only_on_kept = only_on_kept, RTcolumn = RTcolumn, reversed_phase = reversed_phase, permissive = permissive)}
  if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_byRTorder_ondf(GRLdf = GRL$POS, polarity = "POS", ontologies_tab = ontologies_tab, only_on_kept = only_on_kept, RTcolumn = RTcolumn, reversed_phase = reversed_phase, permissive = permissive)}

  if (!is.null(GRL$NEG)) {GRL_byRTorder_print_summary_ondfoutput(GRLdf_output = GRL_output$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {GRL_byRTorder_print_summary_ondfoutput(GRLdf_output = GRL_output$POS, polarity = "POS")}

  cat("\n")

  export_tab_group_RTorder <- TRUE
  if (exists("tab_group_RTorder_NEG", envir = environment(), inherits = FALSE) & exists("tab_group_RTorder_POS", envir = environment(), inherits = FALSE)) {
    tab_group_RTorder_toexport <- bind_rows(tab_group_RTorder_NEG, tab_group_RTorder_POS)
  } else if (exists("tab_group_RTorder_NEG", envir = environment(), inherits = FALSE)) {
    tab_group_RTorder_toexport <- tab_group_RTorder_NEG
  } else if (exists("tab_group_RTorder_POS", envir = environment(), inherits = FALSE)) {
    tab_group_RTorder_toexport <- tab_group_RTorder_POS
  } else {
    export_tab_group_RTorder <- FALSE
  }

  if (export_tab_group_RTorder) {
    assign(tab_group_RTorder_name, tab_group_RTorder_toexport, envir = parent.frame())
    write_tsv(tab_group_RTorder_toexport, paste0(tab_group_RTorder_name, ".tsv"))

    cat(paste0("\nThe table '", tab_group_RTorder_name, ".tsv' has been exported, and also saved as an object in this R session as ", tab_group_RTorder_name,"\n\n"))
  }

  return(GRL_output)
}
