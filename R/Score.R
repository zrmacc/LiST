# Purpose: Standard score test.
# Updated: 2026-03-06.

#' Standard Score Test
#'
#' Tests the hypothesis that a subset of the regression coefficients are fixed
#' at a reference value. Specifically, let \eqn{\beta} denote the regression
#' coefficient. Partition \eqn{\beta=(\beta_{1},\beta_{2})}. Suppose that
#' interest lies in testing that \eqn{\beta_{1}} is fixed at \eqn{\beta_{10}}.
#' \code{Score} performs a score test of \eqn{H_{0}:\beta_{1}=\beta_{10}}. The
#' test is specified using a logical vector \code{l}, with as many entries as
#' columns in the model matrix \code{x}. The values of \code{l} set to \code{TRUE}
#' are constrained under the null; those set to \code{FALSE} are estimated under
#' the null.
#'
#' @param y Numeric response vector.
#' @param x Numeric model matrix.
#' @param l Logical vector, with as many entries as columns in the model matrix,
#'   indicating which columns have fixed coefficients under the null.
#' @param b_10 Value of the regression coefficient for the selected columns under
#'   the null. Defaults to zero.
#' @param method Either "asymptotic" or "perturbation".
#' @param n_perturb Number of score perturbations.
#'
#' @return A numeric vector containing the score statistic, the degrees of
#'   freedom, and a p-value.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # See Vignette for Data Generation.
#' # Hypothesis test
#' l <- c(FALSE, FALSE, FALSE, FALSE, TRUE)
#' # Asymptotic p-value
#' Score(y = y, x = x, l = l, method = "asymptotic")
#' # Perturbation p-value
#' Score(y = y, x = x, l = l, method = "perturbation")
#' }
Score <- function(
  y,
  x,
  l,
  b_10 = NULL,
  method = "asymptotic",
  n_perturb = 1e3
) {
  chk <- .InputCheckScore(y = y, x = x, l = l, b_10 = b_10, method = method)
  b_10 <- chk$b_10
  k <- chk$k

  # Partition design into tested (xa) and null (xb) columns.
  xa <- x[, l, drop = FALSE]
  xb <- x[, !l, drop = FALSE]

  # Subtract the fixed-coefficient contribution from the response.
  y <- y - as.numeric(MMP(xa, as.matrix(b_10)))

  # Fit the null model (design xb only).
  m0 <- FitOLS(y = y, x = xb)

  # Compute score statistic and inverse efficient information.
  score_out <- ScoreStatStandardWithInfo(
    xa = xa,
    xb = xb,
    resid = m0$Resid,
    v = m0$V,
    i_bb = m0$Ibb
  )
  ts <- score_out$ts

  # Compute p-value (asymptotic chi-squared or perturbation).
  if (method == "asymptotic") {
    p_val <- stats::pchisq(q = ts, df = k, lower.tail = FALSE)
  } else {
    weights <- .RademacherWeights(n_obs = length(y), n_perturb = n_perturb)
    perturb_stats <- ScorePerturbation(
      xa = qr.resid(qr(xb), xa),
      resid = m0$Resid,
      v = m0$V,
      info_e_inv = score_out$info_e_inv,
      weights = weights
    )
    p_val <- .PerturbationPValue(perturb_stats, ts, n_perturb)
  }
  return(.ScoreResult(ts, k, p_val))
}
