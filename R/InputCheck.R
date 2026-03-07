# Purpose: Private input validation helpers for score and fit functions.
# Updated: 2026-03-06.

#' Check that an argument is a vector.
#'
#' @param x Object to check.
#' @param arg_name Name of the argument for error messages.
#' @return Invisible NULL. Stops with an error if \code{x} is not a vector.
#' @keywords internal
.CheckVector <- function(x, arg_name = "y") {
  if (!is.vector(x)) {
    stop("A numeric vector is expected for ", arg_name, ".")
  }
  return(invisible(NULL))
}

#' Check that an argument is a matrix.
#'
#' @param x Object to check.
#' @param arg_name Name of the argument for error messages.
#' @return Invisible NULL. Stops with an error if \code{x} is not a matrix.
#' @keywords internal
.CheckMatrix <- function(x, arg_name) {
  if (!is.matrix(x)) {
    stop("A numeric matrix is expected for ", arg_name, ".")
  }
  return(invisible(NULL))
}

#' Check that an argument is logical.
#'
#' @param x Object to check.
#' @param arg_name Name of the argument for error messages.
#' @return Invisible NULL. Stops with an error if \code{x} is not logical.
#' @keywords internal
.CheckLogical <- function(x, arg_name = "l") {
  if (!is.logical(x)) {
    stop("A logical vector is expected for ", arg_name, ".")
  }
  return(invisible(NULL))
}

#' Check that an argument is numeric.
#'
#' @param x Object to check.
#' @param arg_name Name of the argument for error messages.
#' @return Invisible NULL. Stops with an error if \code{x} is not numeric.
#' @keywords internal
.CheckNumeric <- function(x, arg_name = "y") {
  if (!is.numeric(x)) {
    stop("A numeric vector is expected for ", arg_name, ".")
  }
  return(invisible(NULL))
}

#' Check that y and x contain no missing values.
#'
#' @param y Response vector.
#' @param x Model matrix.
#' @return Invisible NULL. Stops with an error if any NA in \code{y} or \code{x}.
#' @keywords internal
.CheckNoNA <- function(y, x) {
  n_miss <- sum(is.na(y)) + sum(is.na(x))
  if (n_miss > 0) {
    stop("Neither y nor x should contain missing values.")
  }
  return(invisible(NULL))
}

#' Check that method is asymptotic or perturbation.
#'
#' @param method Character; method name.
#' @return Invisible NULL. Stops with an error if invalid.
#' @keywords internal
.CheckMethod <- function(method) {
  choices <- c("asymptotic", "perturbation")
  if (!(method %in% choices)) {
    stop("Select method from among asymptotic or perturbation.")
  }
  return(invisible(NULL))
}

#' Check that object inherits from class fit.
#'
#' @param x Object to check.
#' @param arg_name Name of the argument for error messages.
#' @return Invisible NULL. Stops with an error if \code{x} is not a fit object.
#' @keywords internal
.CheckFitObject <- function(x, arg_name = "m0") {
  if (!inherits(x, "fit")) {
    stop("A null model of class fit is expected for ", arg_name, ".")
  }
  return(invisible(NULL))
}

#' Check score test index vector l and design x.
#'
#' Validates that \code{l} has length \code{ncol(x)}, at least one TRUE,
#' and at least one FALSE.
#'
#' @param l Logical index vector.
#' @param x Model matrix.
#' @return Invisible NULL. Stops with an error if invalid.
#' @keywords internal
.CheckScoreTestL <- function(l, x) {
  n_col <- ncol(x)
  k <- sum(l)
  if (length(l) != n_col) {
    stop("l should have as many entries as columns in x.")
  }
  if (k == 0) {
    stop("At least 1 entry of l should be TRUE.")
  }
  if (k == n_col) {
    stop("At least 1 entry of l should be FALSE.")
  }
  return(invisible(NULL))
}

#' Check null coefficient vector b_10.
#'
#' @param b_10 Null coefficient vector.
#' @param k Expected length (number of tested parameters).
#' @return Invisible NULL. Stops with an error if \code{length(b_10) != k}.
#' @keywords internal
.CheckB10 <- function(b_10, k) {
  if (length(b_10) != k) {
    stop("b_10 should contain a reference value for each TRUE element of l.")
  }
  return(invisible(NULL))
}

#' Check weight vector w.
#'
#' @param w Weight vector.
#' @param k Expected length.
#' @return Invisible NULL. Stops with an error if \code{length(w) != k}.
#' @keywords internal
.CheckWeights <- function(w, k) {
  if (length(w) != k) {
    stop("w should contain a weight for each TRUE element of l.")
  }
  return(invisible(NULL))
}

#' Input checks for Score.
#'
#' Validates \code{y}, \code{x}, \code{l}, \code{b_10}, and \code{method}.
#' Fills \code{b_10} with zeros if NULL. Returns the (possibly filled) \code{b_10}
#' and \code{k} for use by the caller.
#'
#' @param y Response vector.
#' @param x Model matrix.
#' @param l Logical index vector.
#' @param b_10 Null coefficient vector or NULL.
#' @param method Method name.
#' @return List with elements \code{b_10} (numeric) and \code{k} (integer).
#' @keywords internal
.InputCheckScore <- function(y, x, l, b_10, method) {
  .CheckVector(y, "y")
  .CheckMatrix(x, "x")
  .CheckLogical(l, "l")
  .CheckScoreTestL(l, x)
  .CheckNoNA(y, x)
  n_col <- ncol(x)
  k <- sum(l)
  if (is.null(b_10)) {
    b_10 <- rep(0, times = k)
  }
  .CheckB10(b_10, k)
  .CheckMethod(method)
  return(list(b_10 = b_10, k = k))
}

#' Input checks for wScore.
#'
#' Validates \code{y}, \code{x}, \code{l}, \code{b_10}, \code{w}, and \code{method}.
#' Fills \code{b_10} and \code{w} with defaults if NULL. Returns the (possibly
#' filled) \code{b_10}, \code{w}, and \code{k} for use by the caller.
#'
#' @param y Response vector.
#' @param x Model matrix.
#' @param l Logical index vector.
#' @param b_10 Null coefficient vector or NULL.
#' @param w Weight vector or NULL.
#' @param method Method name.
#' @return List with elements \code{b_10}, \code{w}, and \code{k}.
#' @keywords internal
.InputCheckWScore <- function(y, x, l, b_10, w, method) {
  .CheckVector(y, "y")
  .CheckMatrix(x, "x")
  .CheckLogical(l, "l")
  .CheckScoreTestL(l, x)
  .CheckNoNA(y, x)
  k <- sum(l)
  if (is.null(b_10)) {
    b_10 <- rep(0, times = k)
  }
  .CheckB10(b_10, k)
  if (is.null(w)) {
    w <- rep(1, times = k)
  }
  .CheckWeights(w, k)
  .CheckMethod(method)
  return(list(b_10 = b_10, w = w, k = k))
}

#' Input checks for pScore.
#'
#' Validates \code{m0}, \code{g}, \code{x}, and \code{method}.
#'
#' @param m0 Prefit null model (fit object).
#' @param g Covariate matrix.
#' @param x Model matrix.
#' @param method Method name.
#' @return Invisible NULL.
#' @keywords internal
.InputCheckPScore <- function(m0, g, x, method) {
  .CheckFitObject(m0, "m0")
  .CheckMatrix(g, "g")
  .CheckMatrix(x, "x")
  .CheckMethod(method)
  return(invisible(NULL))
}

#' Input checks for rScore.
#'
#' Validates \code{y}, \code{g}, and \code{x}; ensures no NA in \code{y} or \code{x}.
#'
#' @param y Response vector.
#' @param g Covariate matrix.
#' @param x Model matrix.
#' @return Invisible NULL.
#' @keywords internal
.InputCheckRScore <- function(y, g, x) {
  .CheckVector(y, "y")
  .CheckMatrix(g, "g")
  .CheckMatrix(x, "x")
  .CheckNoNA(y, x)
  return(invisible(NULL))
}

#' Input checks for FitLinReg.
#'
#' Validates \code{y} is numeric; \code{x} may be NULL (caller creates default).
#' After the caller sets \code{x}, \code{x} must be a matrix. \code{w} is optional
#' and not validated here beyond use in fit. This helper only checks \code{y}
#' and that \code{x} is a matrix when provided.
#'
#' @param y Outcome vector.
#' @param x Model matrix (must already be set by caller if not NULL).
#' @return Invisible NULL.
#' @keywords internal
.InputCheckFitLinReg <- function(y, x) {
  .CheckNumeric(y, "y")
  if (!is.null(x) && !is.matrix(x)) {
    stop("A numeric matrix is expected for x.")
  }
  return(invisible(NULL))
}
