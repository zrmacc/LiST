# Purpose: Package documentation and LiST overview.
# Updated: 2026-03-06.

#' @useDynLib LiST
#' @import Rcpp
NULL

#' LiST: Linear Score Tests
#'
#' Implementation of score tests for linear models. \code{\link{Score}} performs a basic
#' score test, providing either an asymptotic or perturbation p-value. \code{\link{wScore}}
#' performs a weighted score test. \code{\link{rScore}} performs repeated association tests.
#' \code{\link{pScore}} performs score tests on a model previously fit using \code{\link{FitLinReg}}.
#'
#' @author Zachary R. McCaw
#' @keywords internal
"_PACKAGE"
