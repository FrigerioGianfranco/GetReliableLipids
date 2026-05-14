#' Get reliable lipids by names.
#'
#' Given a list imported with GRL_importMSDIAL, it suggests which features could be reliable lipids based on their names.
#'
#' @param GRL a list imported with GRL_importMSDIAL.
#' @param criteria NULL, or a data frame, or a character vector of length 1 with a file name in the local working directory of a table. Such table must contain the criteria such as the default one reported in extdata (which is the table that will be used if NULL is passed).
#' @param ontologies  NULL, or a data frame, or a character vector of length 1 with a file name in the local working directory of a table. Such table must contain the information about the ontologies to consider, similarly to the table reported in extdata (which is the table that will be used if NULL is passed).
#' @param only_on_kept logical. If TRUE (the default) it will run the check on features initially TRUE in the 'kept' column; if FALSE, on all features.
#'
#' @return The list in which the tables have six additional columns (kept_bynames_chain_summed, reason_bynames_chain_summed, kept_bynames_chain_separated, reason_bynames_chain_separated, kept_bynames, reason_bynames).
#'
#'
#' @export
GRL_bynames <- function(GRL, criteria = NULL, ontologies = NULL, only_on_kept = TRUE) {

  checkGRL(GRL)

  if (is.null(criteria)) {
    criteria_tab_cheking <- read_tsv(system.file("extdata", filename = "GRL_bynames_criteria.tsv", package = "GetReliableLipids", mustWork = TRUE), show_col_types = FALSE)
    cat("\n\n - The criteria reference table is being used.\n")
  } else if (is.character(criteria)) {
    if (length(criteria)!=1) {stop("If a character, criteria must be of length 1")}
    if (is.na(criteria)) {stop("criteria must not be NA")}

    if (endsWith(tolower(criteria), ".txt") | endsWith(tolower(criteria), ".tsv")) {
      criteria_tab_cheking <- read_tsv(criteria, show_col_types = FALSE)
    } else if (endsWith(tolower(criteria), ".csv")) {
      criteria_tab_cheking <- read_csv(criteria, show_col_types = FALSE)
    } else if (endsWith(tolower(criteria), ".xlsx") | endsWith(tolower(criteria), ".xls")) {
      criteria_tab_cheking <- read_excel(criteria)
    } else {
      stop("If a character, criteria must ends in .txt, .tsv, .csv, .xlsx, or .xls")
    }
    cat(paste0("\n\n - The imported file '", criteria, "' is being used as criteria table.\n"))
  } else if (is.data.frame(criteria)) {
    criteria_tab_cheking <- as_tibble(criteria)
    cat(paste0("\n\n - The dataframe passed to the argument criteria is being used as criteria table.\n"))
  } else {
    stop("criteria must be NULL, a character with a file name, or a data frame")
  }


  categorydf <- tibble(abbr = c("FA", "GL", "GP", "PR", "SL", "SP", "ST"),
                       normalnames = c("Fatty acyls", "Glycerolipids", "Glycerophospholipids", "Prenol Lipids", "Saccharolipids", "Sphingolipids", "Sterol Lipids"),
                       CAPnospacenames = c("FATTYACYLS", "GLYCEROLIPIDS", "GLYCEROPHOSPHOLIPIDS", "PRENOLLIPIDS", "SACCHAROLIPIDS", "SPHINGOLIPIDS", "STEROLLIPIDS"))

  category_CHOICES <- c(categorydf$abbr, categorydf$CAPnospacenames)



  colnames(criteria_tab_cheking) <- str_replace(colnames(criteria_tab_cheking), "^.", ~ str_to_lower(.x))
  if (any(duplicated(colnames(criteria_tab_cheking)))) {stop("There must not be duplicated names in the column names of the criteria tables")}
  if (!all(c("category", "chain", "minC", "maxC", "odd", "oddC", "minins", "maxins", "minO", "maxO", "exact", "permissive")%in%colnames(criteria_tab_cheking))) {stop(paste0("the following columns are missing from the criteria table:\n       ",
                                                                                                                                                               paste0(c("category", "chain", "minC", "maxC", "odd", "oddC", "minins", "maxins", "minO", "maxO", "exact", "permissive")[which(!c("category", "chain", "minC", "maxC", "odd", "oddC", "minins", "maxins", "minO", "maxO", "exact", "permissive")%in%colnames(criteria_tab_cheking))], collapse = "    ")))}


  criteria_tab <- tibble(category = rep(NA_character_, nrow(criteria_tab_cheking)),
                         chain = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         minC = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         maxC = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         odd = rep(NA, nrow(criteria_tab_cheking)),
                         oddC = rep(NA_character_, nrow(criteria_tab_cheking)),
                         minins = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         maxins = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         minO = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         maxO = rep(NA_integer_, nrow(criteria_tab_cheking)),
                         exact = rep(NA, nrow(criteria_tab_cheking)),
                         permissive = rep(NA, nrow(criteria_tab_cheking)))

  for (i in 1:nrow(criteria_tab_cheking)) {
    this_category <- criteria_tab_cheking$category[i]
    this_category <- toupper(gsub("[^\\p{L}\\p{N}]", "", this_category, perl = TRUE))
    this_category <- category_CHOICES[pmatch(this_category, category_CHOICES)]
    if (is.na(this_category)) {stop(paste0("In the criteria table, row ", i, ", '"  , criteria_tab_cheking$category[i], "' is not a valid category"))}
    if (this_category %in% categorydf$CAPnospacenames) {
      this_category <- categorydf$abbr[which(categorydf$CAPnospacenames==this_category)]
    }
    criteria_tab$category[i] <- this_category

    if (is.na(criteria_tab_cheking$chain[i])) {stop(paste0("In the criteria table, row ", i, " the chain should not be a missing value"))}
    if (as.integer(criteria_tab_cheking$chain[i]) != criteria_tab_cheking$chain[i]) {stop(paste0("In the criteria table, row ", i, ", chain column, '", criteria_tab_cheking$chain[i] , "' is not a valid integer number"))}
    if (as.integer(criteria_tab_cheking$chain[i]) < 1 | as.integer(criteria_tab_cheking$chain[i]) > 4) {stop(paste0("In the criteria table, row ", i, ", chain column, '", criteria_tab_cheking$chain[i] , "' is not a valid as that number must be from 1 to 4"))}
    criteria_tab$chain[i] <- as.integer(criteria_tab_cheking$chain[i])

    if (!is.na(criteria_tab_cheking$minC[i])) {
      if (as.integer(criteria_tab_cheking$minC[i]) != criteria_tab_cheking$minC[i]) {stop(paste0("In the criteria table, row ", i, ", minC column, '", criteria_tab_cheking$minC[i] , "' is not a valid integer number"))}
      if (as.integer(criteria_tab_cheking$minC[i]) < 0 | as.integer(criteria_tab_cheking$minC[i]) > 100) {stop(paste0("In the criteria table, row ", i, ", minC column, '", criteria_tab_cheking$minC[i] , "' is not a valid as that number"))}
      criteria_tab$minC[i] <- as.integer(criteria_tab_cheking$minC[i])
    }
    if (!is.na(criteria_tab_cheking$maxC[i])) {
      if (as.integer(criteria_tab_cheking$maxC[i]) != criteria_tab_cheking$maxC[i]) {stop(paste0("In the criteria table, row ", i, ", maxC column, '", criteria_tab_cheking$maxC[i] , "' is not a valid integer number"))}
      if (as.integer(criteria_tab_cheking$maxC[i]) < 0 | as.integer(criteria_tab_cheking$maxC[i]) > 100) {stop(paste0("In the criteria table, row ", i, ", maxC column, '", criteria_tab_cheking$maxC[i] , "' is not a valid as that number"))}
      criteria_tab$maxC[i] <- as.integer(criteria_tab_cheking$maxC[i])
    }

    criteria_tab$odd[i] <- as.logical(criteria_tab_cheking$odd[i])
    if (is.na(criteria_tab$odd[i])) {stop(paste0("In the criteria table, row ", i, ", odd column, '", criteria_tab_cheking$odd[i] , "' is not a valid as that must be TRUE or FALSE"))}

    if (!is.na(criteria_tab_cheking$oddC[i])) {
      this_odd_vector <- as.integer(str_extract_all(criteria_tab_cheking$oddC[i], "\\d+")[[1]])
      if (length(this_odd_vector)>0) {
        if (!all(this_odd_vector %% 2L == 1L)) {stop(paste0("In the criteria table, row ", i, ", oddC column, '", criteria_tab_cheking$oddC[i] , "' is not a valid as all the numbers indicated here must be odd"))}
        if (any(this_odd_vector < 0) | any(this_odd_vector > 100)) {stop(paste0("In the criteria table, row ", i, ", oddC column, '", criteria_tab_cheking$oddC[i] , "' there are some numbers not valid"))}
        criteria_tab$oddC[i] <- paste0(this_odd_vector, collapse = "; ")
      }
    }

    if (!is.na(criteria_tab_cheking$minins[i])) {
      if (as.integer(criteria_tab_cheking$minins[i]) != criteria_tab_cheking$minins[i]) {stop(paste0("In the criteria table, row ", i, ", minins column, '", criteria_tab_cheking$minins[i] , "' is not a valid integer number"))}
      if (as.integer(criteria_tab_cheking$minins[i]) < 0 | as.integer(criteria_tab_cheking$minins[i]) > 100) {stop(paste0("In the criteria table, row ", i, ", minins column, '", criteria_tab_cheking$minins[i] , "' is not a valid as that number"))}
      criteria_tab$minins[i] <- as.integer(criteria_tab_cheking$minins[i])
    }
    if (!is.na(criteria_tab_cheking$maxins[i])) {
      if (as.integer(criteria_tab_cheking$maxins[i]) != criteria_tab_cheking$maxins[i]) {stop(paste0("In the criteria table, row ", i, ", maxins column, '", criteria_tab_cheking$maxins[i] , "' is not a valid integer number"))}
      if (as.integer(criteria_tab_cheking$maxins[i]) < 0 | as.integer(criteria_tab_cheking$maxins[i]) > 100) {stop(paste0("In the criteria table, row ", i, ", maxins column, '", criteria_tab_cheking$maxins[i] , "' is not a valid as that number"))}
      criteria_tab$maxins[i] <- as.integer(criteria_tab_cheking$maxins[i])
    }
    if (!is.na(criteria_tab_cheking$minO[i])) {
      if (as.integer(criteria_tab_cheking$minO[i]) != criteria_tab_cheking$minO[i]) {stop(paste0("In the criteria table, row ", i, ", minO column, '", criteria_tab_cheking$minO[i] , "' is not a valid integer number"))}
      if (as.integer(criteria_tab_cheking$minO[i]) < 0 | as.integer(criteria_tab_cheking$minO[i]) > 100) {stop(paste0("In the criteria table, row ", i, ", minO column, '", criteria_tab_cheking$minO[i] , "' is not a valid as that number"))}
      criteria_tab$minO[i] <- as.integer(criteria_tab_cheking$minO[i])
    }
    if (!is.na(criteria_tab_cheking$maxO[i])) {
      if (as.integer(criteria_tab_cheking$maxO[i]) != criteria_tab_cheking$maxO[i]) {stop(paste0("In the criteria table, row ", i, ", maxO column, '", criteria_tab_cheking$maxO[i] , "' is not a valid integer number"))}
      if (as.integer(criteria_tab_cheking$maxO[i]) < 0 | as.integer(criteria_tab_cheking$maxO[i]) > 100) {stop(paste0("In the criteria table, row ", i, ", maxO column, '", criteria_tab_cheking$maxO[i] , "' is not a valid as that number"))}
      criteria_tab$maxO[i] <- as.integer(criteria_tab_cheking$maxO[i])
    }
    criteria_tab$exact[i] <- as.logical(criteria_tab_cheking$exact[i])
    if (is.na(criteria_tab$exact[i])) {stop(paste0("In the criteria table, row ", i, ", exact column, '", criteria_tab_cheking$exact[i] , "' is not a valid as that must be TRUE or FALSE"))}
    criteria_tab$permissive[i] <- as.logical(criteria_tab_cheking$permissive[i])
    if (is.na(criteria_tab$permissive[i])) {stop(paste0("In the criteria table, row ", i, ", permissive column, '", criteria_tab_cheking$permissive[i] , "' is not a valid as that must be TRUE or FALSE"))}
  }
  for (categ in unique(criteria_tab$category)) {
    this_index_categorydf <- which(categorydf$abbr==categ)
    criteria_tab_fil <- filter(criteria_tab, category == categ)
    if (any(duplicated(criteria_tab_fil$chain))) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' contains duplicated chain index"))}
    if (nrow(criteria_tab_fil)>4) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' has more than 4 rows"))}
    if (nrow(criteria_tab_fil)==4) {
      if (!all(c(1L,2L,3L,4L)%in%criteria_tab_fil$chain)) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' contains inconsisitencies or lacks in the chain index"))}
    } else if (nrow(criteria_tab_fil)==3) {
      if (!all(c(1L,2L,3L)%in%criteria_tab_fil$chain)) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' contains inconsisitencies or lacks in the chain index"))}
    } else if (nrow(criteria_tab_fil)==2) {
      if (!all(c(1L,2L)%in%criteria_tab_fil$chain)) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' contains inconsisitencies or lacks in the chain index"))}
    } else if (nrow(criteria_tab_fil)==1) {
      if (criteria_tab_fil$chain!=1) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' contains inconsisitencies or lacks in the chain index"))}
    }
    if (mean(criteria_tab_fil$permissive)!=0 & mean(criteria_tab_fil$permissive)!=1) {stop(paste0("In the criteria table, the category '", categorydf$normalnames[this_index_categorydf], " [", categ, "]' must have all TRUE or all FALSE for all chains in the permissive column"))}
  }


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
      if (as.integer(ontologies_tab_cheking$n_chain[oi]) < 0 | as.integer(ontologies_tab_cheking$n_chain[oi]) > 100) {stop(paste0("In the ontologies table, row ", oi, ", n_chain column, '", ontologies_tab_cheking$n_chain[oi] , "' is not a valid number"))}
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
    if (ontologies_tab$category[ooi] %in% unique(criteria_tab$category)) {
      if (ontologies_tab$n_chain[ooi] < 0) {stop(paste0("In the ontologies table, the ontology ", ontologies_tab$ontology[ooi], " has a n_chain lower than 0"))}
      if (ontologies_tab$n_chain[ooi] > 4) {stop(paste0("In the ontologies table, the ontology ", ontologies_tab$ontology[ooi], " has a n_chain higher than 4"))}
      criteria_tab_fill <- filter(criteria_tab, category == ontologies_tab$category[ooi])
      if (ontologies_tab$n_chain[ooi] > nrow(criteria_tab_fill)) {stop(paste0("In the ontologies table, the ontology ", ontologies_tab$ontology[ooi], " has a n_chain of ", ontologies_tab$n_chain[ooi], " but the related category ", categorydf$normalnames[which(categorydf$abbr==ontologies_tab$category[ooi])], " [", ontologies_tab$category[ooi], "] has indication only for ", nrow(criteria_tab_fill) , " chains"))}
    }
  }

  if (length(only_on_kept)!=1) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (!is.logical(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}
  if (is.na(only_on_kept)) {stop("only_on_kept must be exclusively TRUE or FALSE")}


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

  checking_GRL_bynames_ondf <- function(GRLdf, polarity) {
    if (!"Metabolite_name"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Metabolite_name'"))}
    if (!"Ontology"%in%colnames(GRLdf)) {stop(paste0("GRL$", polarity, " should contain a column named 'Ontology'"))}
    if ("IS"%in%colnames(GRLdf)) {
      if (!is.logical(GRLdf$IS)) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must be logical!"))}
      if (any(is.na(GRLdf$IS))) {stop(paste0("In GRL$", polarity, ", if the column 'IS' is present, it must not contain mising values!"))}
    }
    new_columns <- c("kept_bynames_chain_summed", "kept_bynames_chain_separated", "kept_bynames", "reason_bynames_chain_summed", "reason_bynames_chain_separated", "reason_bynames")
    if (any(new_columns%in%colnames(GRLdf))) {
      warning(paste0("The following columns were alread present in GRL$", polarity, ", and now they will be replaced",
                     paste0(new_columns[which(new_columns%in%colnames(GRLdf))], collapse = " ")))
    }
  }


  GRL_bynames_ondf <- function(GRLdf, polarity, criteria_tab, ontologies_tab) {
    if ("kept_bynames_chain_summed" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -kept_bynames_chain_summed)
    }
    if ("kept_bynames_chain_separated" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -kept_bynames_chain_separated)
    }
    if ("kept_bynames" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -kept_bynames)
    }
    if ("reason_bynames_chain_summed" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -reason_bynames_chain_summed)
    }
    if ("reason_bynames_chain_separated" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -reason_bynames_chain_separated)
    }
    if ("reason_bynames" %in% colnames(GRLdf)) {
      GRLdf <- select(GRLdf, -reason_bynames)
    }

    if ("IS"%in%colnames(GRLdf)) {
      consider_IS <- TRUE
    } else {
      consider_IS <- FALSE
    }

    GRLdf_output <- add_column(GRLdf,
                               kept_bynames_chain_summed = rep(NA, nrow(GRLdf)),
                               reason_bynames_chain_summed = rep(NA_character_, nrow(GRLdf)),
                               kept_bynames_chain_separated = rep(NA, nrow(GRLdf)),
                               reason_bynames_chain_separated = rep(NA_character_, nrow(GRLdf)),
                               kept_bynames = rep(NA, nrow(GRLdf)),
                               reason_bynames = rep(NA_character_, nrow(GRLdf)),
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
        this_metabolite_name <- GRLdf$Metabolite_name[i]
        if (startsWith(this_metabolite_name, "w/o MS2:")) {this_metabolite_name <- str_remove_all(this_metabolite_name, "w/o MS2:")}

        if (is.na(GRLdf$Ontology[i])) {
          GRLdf_output$kept_bynames[i] <- FALSE
          GRLdf_output$reason_bynames[i] <- "missing ontology"
        } else if (!GRLdf$Ontology[i] %in% ontologies_tab$ontology) {
          GRLdf_output$kept_bynames[i] <- FALSE
          GRLdf_output$reason_bynames[i] <- "invalid ontology"
        } else {

          this_ontology <- GRLdf$Ontology[i]
          this_category <- ontologies_tab$category[which(ontologies_tab$ontology==this_ontology)]
          this_n_chain <- ontologies_tab$n_chain[which(ontologies_tab$ontology==this_ontology)]
          chains_to_consider <- 1:this_n_chain
          criteria_tab_fil_for_this <- filter(criteria_tab, category==this_category)
          criteria_tab_fil_for_this <- criteria_tab_fil_for_this[which(criteria_tab_fil_for_this$chain%in%chains_to_consider),]

          if (this_n_chain==0) {
            GRLdf_output$kept_bynames[i] <- TRUE
            GRLdf_output$reason_bynames[i] <- "valid ontology"
          } else if (!this_category%in%criteria_tab$category) {
            GRLdf_output$kept_bynames[i] <- TRUE
            GRLdf_output$reason_bynames[i] <- "valid ontology"
          } else {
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
              reasons_summed <- character()
              this_chain_tibble_summed <- getting_table_chains_components(name_chain_summed)

              if (nrow(this_chain_tibble_summed)>0) {
                this_chain_tibble_summed <- this_chain_tibble_summed[1,]

                if (any(is.na(criteria_tab_fil_for_this$minC))) {
                  total_minC <- NA_integer_
                } else {
                  total_minC <- sum(criteria_tab_fil_for_this$minC)
                }
                if (any(is.na(criteria_tab_fil_for_this$maxC))) {
                  total_maxC <- NA_integer_
                } else {
                  total_maxC <- sum(criteria_tab_fil_for_this$maxC)
                }
                if (all(criteria_tab_fil_for_this$odd == FALSE)) {
                  total_odd <- FALSE
                } else {
                  total_odd <- TRUE
                }
                if (any(is.na(criteria_tab_fil_for_this$minins))) {
                  total_minins <- NA_integer_
                } else {
                  total_minins <- sum(criteria_tab_fil_for_this$minins)
                }
                if (any(is.na(criteria_tab_fil_for_this$maxins))) {
                  total_maxins <- NA_integer_
                } else {
                  total_maxins <- sum(criteria_tab_fil_for_this$maxins)
                }
                if (any(is.na(criteria_tab_fil_for_this$minO))) {
                  total_minO <- NA_integer_
                } else {
                  total_minO <- sum(criteria_tab_fil_for_this$minO)
                }
                if (any(is.na(criteria_tab_fil_for_this$maxO))) {
                  total_maxO <- NA_integer_
                } else {
                  total_maxO <- sum(criteria_tab_fil_for_this$maxO)
                }

                if (!is.na(total_minC)) {
                  if (this_chain_tibble_summed$n_C<total_minC) {
                    reasons_summed <- c(reasons_summed, paste0("C < ", total_minC))
                  }
                }
                if (!is.na(total_maxC)) {
                  if (this_chain_tibble_summed$n_C>total_maxC) {
                    reasons_summed <- c(reasons_summed, paste0("C > ", total_maxC))
                  }
                }
                if (!total_odd) {
                  if (this_chain_tibble_summed$n_C  %% 2L == 1L) {
                    reasons_summed <- c(reasons_summed, paste0("C odd"))
                  }
                }
                if (!is.na(total_minins)) {
                  if (this_chain_tibble_summed$n_ins<total_minins) {
                    reasons_summed <- c(reasons_summed, paste0("ins < ", total_minins))
                  }
                }
                if (!is.na(total_maxins)) {
                  if (this_chain_tibble_summed$n_ins>total_maxins) {
                    reasons_summed <- c(reasons_summed, paste0("ins > ", total_maxins))
                  }
                }
                if (!is.na(total_minO)) {
                  if (this_chain_tibble_summed$n_O<total_minO) {
                    reasons_summed <- c(reasons_summed, paste0("O < ", total_minO))
                  }
                }
                if (!is.na(total_maxO)) {
                  if (this_chain_tibble_summed$n_O>total_maxO) {
                    reasons_summed <- c(reasons_summed, paste0("O > ", total_maxO))
                  }
                }
              }

              if (length(reasons_summed)>0) {
                GRLdf_output$kept_bynames_chain_summed[i] <- FALSE
                GRLdf_output$reason_bynames_chain_summed[i] <- paste0(reasons_summed, collapse = "; ")
              } else {
                GRLdf_output$kept_bynames_chain_summed[i] <- TRUE
                GRLdf_output$reason_bynames_chain_summed[i] <- "valid"
              }
            }

            if (!is.na(name_chain_separated)) {
              reasons_separated <- character()
              reasons_separated_exact <- character()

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
                  criteria_tab_fil_for_this <- filter(criteria_tab, category==this_category)
                  criteria_tab_fil_for_this <- criteria_tab_fil_for_this[which(criteria_tab_fil_for_this$chain%in%chains_to_consider),]
                }

                if (nrow(criteria_tab_fil_for_this)==1 | all(criteria_tab_fil_for_this$exact)) {
                  only_exact <- TRUE
                  chains_to_consider_exact <- chains_to_consider
                  criteria_tab_fil_for_this_exact <- criteria_tab_fil_for_this
                  exact_params <- c("minC_valid", "maxC_valid", "odd_valid", "minins_valid", "maxins_valid", "minO_valid", "maxO_valid")
                } else {
                  only_exact <- FALSE
                  reasons_separated_notexact <- character()
                  criteria_tab_fil_for_this_exact <- filter(criteria_tab_fil_for_this, exact)
                  criteria_tab_fil_for_this_notexact <- filter(criteria_tab_fil_for_this, !exact)
                  chains_to_consider_exact <- criteria_tab_fil_for_this_exact$chain
                  chains_to_consider_not_exact <- criteria_tab_fil_for_this_notexact$chain
                  this_chain_tibble_separated_notexact <- this_chain_tibble_separated[which(this_chain_tibble_separated$chain%in%chains_to_consider_not_exact),]

                  exact_params <- character()
                  if (all(is.na(criteria_tab_fil_for_this_notexact$minC))) {
                    exact_params <- c(exact_params, "minC_valid")
                  } else if (any(is.na(criteria_tab_fil_for_this_notexact$minC))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$minC==criteria_tab_fil_for_this_notexact$minC[1])) {
                    exact_params <- c(exact_params, "minC_valid")
                  }
                  if (all(is.na(criteria_tab_fil_for_this_notexact$maxC))) {
                    exact_params <- c(exact_params, "maxC_valid")
                  } else if (any(is.na(criteria_tab_fil_for_this_notexact$maxC))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$maxC==criteria_tab_fil_for_this_notexact$maxC[1])) {
                    exact_params <- c(exact_params, "maxC_valid")
                  }
                  if (all(criteria_tab_fil_for_this_notexact$odd==FALSE)) {
                    exact_params <- c(exact_params, "odd_valid")
                  } else if (all(criteria_tab_fil_for_this_notexact$odd) & all(is.na(criteria_tab_fil_for_this_notexact$oddC))) {
                    exact_params <- c(exact_params, "odd_valid")
                  } else if (all(criteria_tab_fil_for_this_notexact$odd) & any(is.na(criteria_tab_fil_for_this_notexact$oddC))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$odd) & all(criteria_tab_fil_for_this_notexact$oddC==criteria_tab_fil_for_this_notexact$oddC[1])) {
                    exact_params <- c(exact_params, "odd_valid")
                  }
                  if (all(is.na(criteria_tab_fil_for_this_notexact$minins))) {
                    exact_params <- c(exact_params, "minins_valid")
                  } else if (any(is.na(criteria_tab_fil_for_this_notexact$minins))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$minins==criteria_tab_fil_for_this_notexact$minins[1])) {
                    exact_params <- c(exact_params, "minins_valid")
                  }
                  if (all(is.na(criteria_tab_fil_for_this_notexact$maxins))) {
                    exact_params <- c(exact_params, "maxins_valid")
                  } else if (any(is.na(criteria_tab_fil_for_this_notexact$maxins))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$maxins==criteria_tab_fil_for_this_notexact$maxins[1])) {
                    exact_params <- c(exact_params, "maxins_valid")
                  }
                  if (all(is.na(criteria_tab_fil_for_this_notexact$minO))) {
                    exact_params <- c(exact_params, "minO_valid")
                  } else if (any(is.na(criteria_tab_fil_for_this_notexact$minO))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$minO==criteria_tab_fil_for_this_notexact$minO[1])) {
                    exact_params <- c(exact_params, "minO_valid")
                  }
                  if (all(is.na(criteria_tab_fil_for_this_notexact$maxO))) {
                    exact_params <- c(exact_params, "maxO_valid")
                  } else if (any(is.na(criteria_tab_fil_for_this_notexact$maxO))) {
                    exact_params <- exact_params
                  } else if (all(criteria_tab_fil_for_this_notexact$maxO==criteria_tab_fil_for_this_notexact$maxO[1])) {
                    exact_params <- c(exact_params, "maxO_valid")
                  }
                  if (identical(exact_params, c("minC_valid", "maxC_valid", "odd_valid", "minins_valid", "maxins_valid", "minO_valid", "maxO_valid"))) {
                    only_exact <- TRUE
                  } else {
                    notexact_params <- c("minC_valid", "maxC_valid", "odd_valid", "minins_valid", "maxins_valid", "minO_valid", "maxO_valid")[which(!c("minC_valid", "maxC_valid", "odd_valid", "minins_valid", "maxins_valid", "minO_valid", "maxO_valid")%in%exact_params)]
                  }
                }


                for (cn in chains_to_consider) {
                  criteria_tab_fil_for_this_cn <- criteria_tab_fil_for_this[which(criteria_tab_fil_for_this$chain==cn),]

                  if ("minC_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                    if (!is.na(criteria_tab_fil_for_this_cn$minC)) {
                      if (this_chain_tibble_separated$n_C[cn]<criteria_tab_fil_for_this_cn$minC) {
                        reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " C < ", criteria_tab_fil_for_this_cn$minC))
                      }
                    }
                  }
                  if ("maxC_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                    if (!is.na(criteria_tab_fil_for_this_cn$maxC)) {
                      if (this_chain_tibble_separated$n_C[cn]>criteria_tab_fil_for_this_cn$maxC) {
                        reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " C > ", criteria_tab_fil_for_this_cn$maxC))
                      }
                    }
                  }
                  if ("odd_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                    if (!is.na(criteria_tab_fil_for_this_cn$odd)) {
                      if (criteria_tab_fil_for_this_cn$odd) {
                        if (!is.na(criteria_tab_fil_for_this_cn$oddC)) {
                          accepted_odd <- as.integer(strsplit(criteria_tab_fil_for_this_cn$oddC, "; ", fixed = TRUE)[[1]])
                          if (this_chain_tibble_separated$n_C[cn] %% 2L == 1L & !this_chain_tibble_separated$n_C[cn]%in%accepted_odd) {
                            reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " C odd not allowed"))
                          }
                        }
                      } else {
                        if (this_chain_tibble_separated$n_C[cn] %% 2L == 1L) {
                          reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " C odd"))
                        }
                      }
                    }
                  }
                  if ("minins_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                    if (!is.na(criteria_tab_fil_for_this_cn$minins)) {
                      if (this_chain_tibble_separated$n_ins[cn]<criteria_tab_fil_for_this_cn$minins) {
                        reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " ins < ", criteria_tab_fil_for_this_cn$minins))
                      }
                    }
                  }
                  if ("maxins_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                    if (!is.na(criteria_tab_fil_for_this_cn$maxins)) {
                      if (this_chain_tibble_separated$n_ins[cn]>criteria_tab_fil_for_this_cn$maxins) {
                        reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " ins > ", criteria_tab_fil_for_this_cn$maxins))
                      }
                    }
                  }
                  if ("minO_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                    if (!is.na(criteria_tab_fil_for_this_cn$minO)) {
                      if (this_chain_tibble_separated$n_O[cn]<criteria_tab_fil_for_this_cn$minO) {
                        reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " O < ", criteria_tab_fil_for_this_cn$minO))
                      }
                    }
                    if ("maxO_valid"%in%exact_params | cn%in%chains_to_consider_exact) {
                      if (!is.na(criteria_tab_fil_for_this_cn$maxO)) {
                        if (this_chain_tibble_separated$n_O[cn]>criteria_tab_fil_for_this_cn$maxO) {
                          reasons_separated_exact <- c(reasons_separated_exact, paste0("chain", cn, " O > ", criteria_tab_fil_for_this_cn$maxO))
                        }
                      }
                    }
                  }
                }

                if (only_exact) {
                  reasons_separated <- reasons_separated_exact
                } else {

                  for (neprm in notexact_params) {
                    if (neprm == "minC_valid") {
                      criteria_tab_fil_for_this_notexact$minC[which(is.na(criteria_tab_fil_for_this_notexact$minC))] <- 0L
                      C_ordered <- this_chain_tibble_separated_notexact$n_C
                      names(C_ordered) <- as.character(this_chain_tibble_separated_notexact$chain)
                      C_ordered <- sort(C_ordered, decreasing = FALSE)
                      Ccutoff_oredered <- sort(criteria_tab_fil_for_this_notexact$minC, decreasing = FALSE)
                      if (any(C_ordered<Ccutoff_oredered)) {
                        for (iccc in which(C_ordered<Ccutoff_oredered)) {
                          reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", names(C_ordered)[iccc], " C < ", Ccutoff_oredered[iccc]))
                        }
                      }
                    } else if (neprm == "maxC_valid") {
                      criteria_tab_fil_for_this_notexact$maxC[which(is.na(criteria_tab_fil_for_this_notexact$maxC))] <- 100L
                      C_ordered <- this_chain_tibble_separated_notexact$n_C
                      names(C_ordered) <- as.character(this_chain_tibble_separated_notexact$chain)
                      C_ordered <- sort(C_ordered, decreasing = TRUE)
                      Ccutoff_oredered <- sort(criteria_tab_fil_for_this_notexact$maxC, decreasing = TRUE)
                      if (any(C_ordered>Ccutoff_oredered)) {
                        for (iccc in which(C_ordered>Ccutoff_oredered)) {
                          reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", names(C_ordered)[iccc], " C > ", Ccutoff_oredered[iccc]))
                        }
                      }
                    } else if (neprm == "odd_valid") {
                      all_C <- this_chain_tibble_separated_notexact$n_C
                      names(all_C) <- as.character(this_chain_tibble_separated_notexact$chain)
                      C_that_are_odd <- all_C[which(all_C %% 2L == 1L)]
                      n_odd_accepted <- sum(criteria_tab_fil_for_this_notexact$odd)
                      if (length(C_that_are_odd)>0) {
                        if (length(C_that_are_odd)>n_odd_accepted) {
                          for (nameCodd in names(C_that_are_odd)) {
                            reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", nameCodd, " C odd"))
                          }
                        } else {
                          criteria_tab_fil_for_this_notexact_oddacc <- filter(criteria_tab_fil_for_this_notexact, odd)
                          oddacc <- vector(mode = "list", length = nrow(criteria_tab_fil_for_this_notexact_oddacc))
                          for (i_oddacc in 1:length(oddacc)) {
                            if (is.na(criteria_tab_fil_for_this_notexact_oddacc$oddC[i_oddacc])) {
                              oddacc[[i_oddacc]] <- as.integer(seq(from = 1, to = 99, by = 2))
                            } else {
                              oddacc[[i_oddacc]] <- as.integer(strsplit(criteria_tab_fil_for_this_notexact_oddacc$oddC[i_oddacc], "; ", fixed = TRUE)[[1]])
                            }
                          }

                          m_chodd <- length(C_that_are_odd)
                          k_chodd <- length(oddacc)
                          opts_chodd <- vector("list", m_chodd)
                          n_options_chodd <- integer(m_chodd)
                          for (j_chodd in 1:m_chodd) {
                            tmp_chodd <- integer(0)
                            for (i_chodd in 1:k_chodd) {
                              if (C_that_are_odd[j_chodd] %in% oddacc[[i_chodd]]) {
                                tmp_chodd <- c(tmp_chodd, i_chodd)
                              }
                            }
                            opts_chodd[[j_chodd]] <- tmp_chodd
                            n_options_chodd[j_chodd] <- length(tmp_chodd)
                          }
                          ord_chodd <- order(n_options_chodd)
                          matchR_chodd <- rep(NA_integer_, k_chodd)
                          for (idx_chodd in 1:length(ord_chodd)) {
                            u0_chodd <- ord_chodd[idx_chodd]
                            seen_chodd <- rep(FALSE, k_chodd)
                            parentU_chodd <- rep(NA_integer_, m_chodd)
                            parentV_chodd <- rep(NA_integer_, k_chodd)
                            iterIdx_chodd <- integer(m_chodd)
                            stackU_chodd <- u0_chodd
                            found_chodd <- FALSE
                            freeV_chodd <- NA_integer_
                            while (length(stackU_chodd) > 0 && !found_chodd) {
                              currU_chodd <- stackU_chodd[length(stackU_chodd)]
                              if (iterIdx_chodd[currU_chodd] < length(opts_chodd[[currU_chodd]])) {
                                iterIdx_chodd[currU_chodd] <- iterIdx_chodd[currU_chodd] + 1
                                v_chodd <- opts_chodd[[currU_chodd]][iterIdx_chodd[currU_chodd]]
                                if (!seen_chodd[v_chodd]) {
                                  seen_chodd[v_chodd] <- TRUE
                                  parentV_chodd[v_chodd] <- currU_chodd
                                  prevU_chodd <- matchR_chodd[v_chodd]
                                  if (is.na(prevU_chodd)) {
                                    found_chodd <- TRUE
                                    freeV_chodd <- v_chodd
                                  } else {
                                    parentU_chodd[prevU_chodd] <- v_chodd
                                    stackU_chodd <- c(stackU_chodd, prevU_chodd)
                                  }
                                }
                              } else {
                                stackU_chodd <- stackU_chodd[-length(stackU_chodd)]
                              }
                            }
                            if (found_chodd) {
                              v_cur_chodd <- freeV_chodd
                              repeat {
                                u_cur_chodd <- parentV_chodd[v_cur_chodd]
                                v_prev_chodd <- parentU_chodd[u_cur_chodd]
                                matchR_chodd[v_cur_chodd] <- u_cur_chodd
                                if (is.na(v_prev_chodd)) {
                                  break
                                } else {
                                  v_cur_chodd <- v_prev_chodd
                                }
                              }
                            }
                          }
                          assignL_chodd <- rep(NA_integer_, m_chodd)
                          for (v_chodd in 1:k_chodd) {
                            if (!is.na(matchR_chodd[v_chodd])) {
                              assignL_chodd[matchR_chodd[v_chodd]] <- v_chodd
                            }
                          }
                          res_chodd <- data.frame(
                            idx_in_C = 1:m_chodd,
                            name_in_C = names(C_that_are_odd),
                            value = as.integer(C_that_are_odd),
                            assigned_to_list_i = assignL_chodd,
                            matched = !is.na(assignL_chodd),
                            n_options = n_options_chodd,
                            stringsAsFactors = FALSE
                          )
                          flagged_chodd <- res_chodd[!res_chodd$matched, ]

                          if (nrow(flagged_chodd)>0) {
                            for (name_in_C_chodd in flagged_chodd$name_in_C) {
                              reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", name_in_C_chodd, " C odd not allowed"))
                            }
                          }
                        }
                      }
                    } else if (neprm == "minins_valid") {
                      criteria_tab_fil_for_this_notexact$minins[which(is.na(criteria_tab_fil_for_this_notexact$minins))] <- 0L
                      ins_ordered <- this_chain_tibble_separated_notexact$n_ins
                      names(ins_ordered) <- as.character(this_chain_tibble_separated_notexact$chain)
                      ins_ordered <- sort(ins_ordered, decreasing = FALSE)
                      inscutoff_oredered <- sort(criteria_tab_fil_for_this_notexact$minins, decreasing = FALSE)
                      if (any(ins_ordered<inscutoff_oredered)) {
                        for (iccc in which(ins_ordered<inscutoff_oredered)) {
                          reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", names(ins_ordered)[iccc], " ins < ", inscutoff_oredered[iccc]))
                        }
                      }
                    } else if (neprm == "maxins_valid") {
                      criteria_tab_fil_for_this_notexact$maxins[which(is.na(criteria_tab_fil_for_this_notexact$maxins))] <- 100L
                      ins_ordered <- this_chain_tibble_separated_notexact$n_ins
                      names(ins_ordered) <- as.character(this_chain_tibble_separated_notexact$chain)
                      ins_ordered <- sort(ins_ordered, decreasing = TRUE)
                      inscutoff_oredered <- sort(criteria_tab_fil_for_this_notexact$maxins, decreasing = TRUE)
                      if (any(ins_ordered>inscutoff_oredered)) {
                        for (iccc in which(ins_ordered>inscutoff_oredered)) {
                          reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", names(ins_ordered)[iccc], " ins > ", inscutoff_oredered[iccc]))
                        }
                      }
                    } else if (neprm == "minO_valid") {
                      criteria_tab_fil_for_this_notexact$minO[which(is.na(criteria_tab_fil_for_this_notexact$minO))] <- 0L
                      O_ordered <- this_chain_tibble_separated_notexact$n_O
                      names(O_ordered) <- as.character(this_chain_tibble_separated_notexact$chain)
                      O_ordered <- sort(O_ordered, decreasing = FALSE)
                      Ocutoff_oredered <- sort(criteria_tab_fil_for_this_notexact$minO, decreasing = FALSE)
                      if (any(O_ordered<Ocutoff_oredered)) {
                        for (iccc in which(O_ordered<Ocutoff_oredered)) {
                          reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", names(O_ordered)[iccc], " O < ", Ocutoff_oredered[iccc]))
                        }
                      }
                    } else if (neprm == "maxO_valid") {
                      criteria_tab_fil_for_this_notexact$maxO[which(is.na(criteria_tab_fil_for_this_notexact$maxO))] <- 100L
                      O_ordered <- this_chain_tibble_separated_notexact$n_O
                      names(O_ordered) <- as.character(this_chain_tibble_separated_notexact$chain)
                      O_ordered <- sort(O_ordered, decreasing = TRUE)
                      Ocutoff_oredered <- sort(criteria_tab_fil_for_this_notexact$maxO, decreasing = TRUE)
                      if (any(O_ordered>Ocutoff_oredered)) {
                        for (iccc in which(O_ordered>Ocutoff_oredered)) {
                          reasons_separated_notexact <- c(reasons_separated_notexact, paste0("chain", names(O_ordered)[iccc], " O > ", Ocutoff_oredered[iccc]))
                        }
                      }
                    }
                  }

                  if (length(reasons_separated_exact) == 0 | length(reasons_separated_notexact) == 0) {
                    reasons_separated <- c(reasons_separated_exact, reasons_separated_notexact)
                  } else {
                    reasons_separated_all <- c(reasons_separated_exact, reasons_separated_notexact)
                    chain_num <- as.integer(sub(".*\\bchain\\s*([0-9]+)\\b.*", "\\1", reasons_separated_all))
                    reasons_separated <- reasons_separated_all[order(chain_num)]
                  }
                }

                if (length(reasons_separated)>0) {
                  GRLdf_output$kept_bynames_chain_separated[i] <- FALSE
                  GRLdf_output$reason_bynames_chain_separated[i] <- paste0(reasons_separated, collapse = "; ")
                } else {
                  GRLdf_output$kept_bynames_chain_separated[i] <- TRUE
                  GRLdf_output$reason_bynames_chain_separated[i] <- "valid"
                }
              }
            }


            if (all(is.na(c(GRLdf_output$kept_bynames_chain_summed[i], GRLdf_output$kept_bynames_chain_separated[i])))) {
              GRLdf_output$kept_bynames[i] <- TRUE
              GRLdf_output$reason_bynames[i] <- "valid ontology"
            } else {

              if (criteria_tab[which(criteria_tab$category==this_category),]$permissive[1]) {
                if (any(c(GRLdf_output$kept_bynames_chain_summed[i], GRLdf_output$kept_bynames_chain_separated[i]), na.rm = TRUE)) {
                  GRLdf_output$kept_bynames[i] <- TRUE
                } else {
                  GRLdf_output$kept_bynames[i] <- FALSE
                }
              } else {
                if (all(c(GRLdf_output$kept_bynames_chain_summed[i], GRLdf_output$kept_bynames_chain_separated[i]), na.rm = TRUE)) {
                  GRLdf_output$kept_bynames[i] <- TRUE
                } else {
                  GRLdf_output$kept_bynames[i] <- FALSE
                }
              }

              reasons_bynames <- character()
              if (!is.na(GRLdf_output$kept_bynames_chain_summed[i])) {
                if (GRLdf_output$kept_bynames_chain_summed[i]) {
                  reasons_bynames <- c(reasons_bynames, "valid chain summed")
                } else {
                  reasons_bynames <- c(reasons_bynames, "invalid chain summed")
                }
              }
              if (!is.na(GRLdf_output$kept_bynames_chain_separated[i])) {
                if (GRLdf_output$kept_bynames_chain_separated[i]) {
                  reasons_bynames <- c(reasons_bynames, "valid chain separated")
                } else {
                  reasons_bynames <- c(reasons_bynames, "invalid chain separated")
                }
              }

              GRLdf_output$reason_bynames[i] <- paste0(reasons_bynames, collapse = "; ")
            }
          }
        }


        if (!GRLdf_output$kept_bynames[i]) {
          GRLdf_output$kept[i] <- FALSE
        }
      }
      a_cool_progress_bar$tick()
    }

    cat(paste0(" ", polarity, ":\n  ", length(for_loop_i_vector), " features initially considered\n    "))

    cat(paste0(sum(GRLdf_output$kept_bynames==FALSE, na.rm = TRUE), " removed:\n"))

    GRLdf_output_not_kept_bynames_summ <- GRLdf_output %>%
      filter(!kept_bynames) %>%
      group_by(reason_bynames) %>%
      summarise(summ_N=n()) %>%
      arrange(reason_bynames)
    for (not_kept_bynames_summ_i in 1:nrow(GRLdf_output_not_kept_bynames_summ)) {
      cat(paste0("      ", GRLdf_output_not_kept_bynames_summ$summ_N[not_kept_bynames_summ_i], " ", GRLdf_output_not_kept_bynames_summ$reason_bynames[not_kept_bynames_summ_i] , "\n"))
    }

    cat(paste0("    ", sum(GRLdf_output$kept_bynames, na.rm = TRUE), " kept:\n"))

    GRLdf_output_kept_bynames_summ <- GRLdf_output %>%
      filter(kept_bynames) %>%
      group_by(reason_bynames) %>%
      summarise(summ_N=n()) %>%
      arrange(reason_bynames)
    for (kept_bynames_summ_i in 1:nrow(GRLdf_output_kept_bynames_summ)) {
      cat(paste0("      ", GRLdf_output_kept_bynames_summ$summ_N[kept_bynames_summ_i], " ",GRLdf_output_kept_bynames_summ$reason_bynames[kept_bynames_summ_i] , "\n"))
    }

    if (consider_IS) {
      cat(paste0("          (", sum(GRLdf_output$IS, na.rm = TRUE), " additionally kept as IS), so total kept: ", sum(GRLdf_output$kept, na.rm = TRUE) ,"\n"))
    }

    cat("\n")


    return(GRLdf_output)

  }

  cat("\n")


  GRL_output <- GRL

  if (!is.null(GRL$NEG)) {checking_GRL_bynames_ondf(GRLdf = GRL$NEG, polarity = "NEG")}
  if (!is.null(GRL$POS)) {checking_GRL_bynames_ondf(GRLdf = GRL$POS, polarity = "POS")}
  if (!is.null(GRL$NEG)) {GRL_output$NEG <- GRL_bynames_ondf(GRLdf = GRL$NEG, polarity = "NEG", criteria_tab = criteria_tab, ontologies_tab = ontologies_tab)}
  if (!is.null(GRL$POS)) {GRL_output$POS <- GRL_bynames_ondf(GRLdf = GRL$POS, polarity = "POS", criteria_tab = criteria_tab, ontologies_tab = ontologies_tab)}

  return(GRL_output)

}
