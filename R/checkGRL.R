#' check a GRL list.
#'
#' Check if a list was actually derived from the GRL_importMSDIAL function.
#'
#' @param GRL a potential list imported with GRL_importMSDIAL.
#'
#' @return It throws an error in case of issues, otherwise it does nothing.
#'
#' @export
checkGRL <- function(GRL) {

  if (!is.list(GRL)) {stop("GRL must be a list")}
  if (length(GRL)!=2) {stop("GRL must be a list with two elements")}
  if (!all(names(GRL)%in%c("NEG", "POS"))) {stop("GRL elements must be called 'NEG' and 'POS'")}
  if (any(duplicated(names(GRL)))) {stop("GRL elements must be called 'NEG' and 'POS'")}

  if (!is.null(GRL$NEG)) {
    if (!is.data.frame(GRL$NEG)) {stop("If not NULL, GRL$NEG must be a data frame")}
    if (!"kept"%in%colnames(GRL$NEG)) {stop("If not NULL, GRL$NEG should contain a column names 'kept'")}
  }
  if (!is.null(GRL$POS)) {
    if (!is.data.frame(GRL$POS)) {stop("If not NULL, GRL$POS must be a data frame")}
    if (!"kept"%in%colnames(GRL$POS)) {stop("If not NULL, GRL$POS should contain a column names 'kept'")}
  }

  if (is.null(GRL$NEG) & is.null(GRL$POS)) {stop("At least one between GRL$NEG and GRL$POS must be positive")}
}
