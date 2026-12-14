# Purpose: Private helpers for score test p-value and result construction.
# Updated: 2026-12-14.

#' Rademacher perturbation weight matrix
#'
#' @param n_obs Number of observations (rows).
#' @param n_perturb Number of perturbation vectors (columns).
#' @return Matrix of size n_obs x n_perturb with entries in \{-1, 1\}.
#' @keywords internal
.RademacherWeights <- function(n_obs, n_perturb) {
  w <- 2 * stats::rbinom(n = n_obs * n_perturb, size = 1, prob = 0.5) - 1
  matrix(w, nrow = n_obs, ncol = n_perturb)
}

#' Perturbation-based p-value
#'
#' @param perturb_stats Numeric vector of perturbed test statistics.
#' @param ts Observed test statistic (scalar).
#' @param n_perturb Number of random draws, excluding the observed statistic.
#' @return Scalar p-value in (0, 1].
#' @keywords internal
.PerturbationPValue <- function(perturb_stats, ts, n_perturb) {
  # Sign flips can reproduce the observed statistic exactly (e.g., all
  # signs equal). Allow for roundoff across the two quadratic forms.
  tol <- 128 * .Machine$double.eps * abs(ts)
  (1 + sum(perturb_stats >= ts - tol)) / (1 + n_perturb)
}

#' Named score test result vector
#'
#' @param ts Test statistic.
#' @param k Degrees of freedom.
#' @param p_val P-value.
#' @return Named numeric vector with elements Score, df, p.
#' @keywords internal
.ScoreResult <- function(ts, k, p_val) {
  out <- c(ts, k, p_val)
  names(out) <- c("Score", "df", "p")
  return(out)
}
