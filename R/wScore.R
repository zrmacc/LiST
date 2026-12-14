# Purpose: Weighted score test.
# Updated: 2026-03-06.

#' Weighted Score Test
#'
#' Tests the hypothesis that a subset of the regression coefficients are fixed
#' at a reference value, affording different weights to different coefficients.
#' The weights are renormalized internally such that the observed test statistic
#' is one.
#'
#' @param y Numeric response vector.
#' @param x Numeric model matrix.
#' @param l Logical vector, with as many entries as columns in the model matrix,
#'   indicating which columns have fixed coefficients under the null.
#' @param b_10 Value of the regression coefficient for the selected columns under
#'   the null. Defaults to zero.
#' @param w Weights for the selected regression coefficients under the null.
#'   Defaults to the one vector.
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
#' l <- c(FALSE, FALSE, FALSE, TRUE, TRUE)
#' # Asymptotic p-value
#' wScore(y = y, x = x, l = l, w = c(2, 1), method = "asymptotic")
#' # Perturbation p-value
#' wScore(y = y, x = x, l = l, w = c(2, 1), method = "perturbation")
#' }
wScore <- function(
  y,
  x,
  l,
  b_10 = NULL,
  w = NULL,
  method = "asymptotic",
  n_perturb = 1e3
) {
  chk <- .InputCheckWScore(
    y = y,
    x = x,
    l = l,
    b_10 = b_10,
    w = w,
    method = method
  )
  b_10 <- chk$b_10
  w <- chk$w
  k <- chk$k

  # Partition design into tested (xa) and null (xb) columns.
  xa <- x[, l, drop = FALSE]
  xb <- x[, !l, drop = FALSE]

  # Subtract the fixed-coefficient contribution from the response.
  y <- y - as.numeric(MMP(xa, as.matrix(b_10)))

  # Fit the null model (design xb only).
  m0 <- FitOLS(y = y, x = xb)

  # Raw weighted statistic U' diag(w^2) U; then renormalize w so observed stat = 1.
  score_u <- MatIP(xa, as.matrix(m0$Resid))
  ts <- as.numeric(MatIP(score_u, as.matrix((w^2) * score_u)))
  if (ts == 0) return(.ScoreResult(0, k, 1))
  w <- w / sqrt(ts)
  ts <- 1

  # Compute p-value (asymptotic Davies or perturbation).
  if (method == "asymptotic") {
    i_11 <- MatIP(xa, xa)
    i_12 <- MatIP(xa, xb)
    i_22 <- (m0$Ibb) * m0$V
    schur_v <- SchurC(i_11, i_22, i_12)
    xi <- m0$V * MatQF(diag(w, nrow = k), schur_v)
    lambda <- eigen(x = xi, symmetric = TRUE, only.values = TRUE)$values
    lambda <- round(lambda, digits = 6)
    p_val <- CompQuadForm::davies(q = ts, lambda = lambda)$Qq
  } else {
    weights <- .RademacherWeights(n_obs = length(y), n_perturb = n_perturb)
    perturb_stats <- ScorePerturbationWeighted(
      xa = qr.resid(qr(xb), xa),
      resid = m0$Resid,
      w = w,
      weights = weights
    )
    p_val <- .PerturbationPValue(perturb_stats, ts, n_perturb)
  }
  return(.ScoreResult(ts, k, p_val))
}
