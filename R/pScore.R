# Purpose: Prefit score test.
# Updated: 2026-12-14.

#' Prefit Model Score Test
#'
#' Performs a joint score test on the covariates in \code{g} using a previously
#' fit null model \code{m0}. For weighted least squares, the test uses
#' the stored relative precisions for the score, nuisance projection and
#' information. Both methods omit zero-weight rows. Supply \code{g} and
#' \code{x} in the original row order, including those rows. The tested
#' columns must add independent directions on the retained rows.
#' Refit objects saved before LiST 0.2.0 to record the weights.
#'
#' @return A named vector containing the score statistic, degrees of freedom
#'   and p-value.
#'
#' @param m0 Prefit null model.
#' @param g Covariates tested jointly for association with the outcome.
#' @param x Model matrix used to fit \code{m0}.
#' @param method Either "asymptotic" or "perturbation".
#' @param n_perturb Number of score perturbations.
#'
#' @export
#'
#' @examples
#' x <- matrix(1, 8, 1)
#' g <- matrix(rep(0:1, 4), 8, 1)
#' y <- c(1, 4, 3, 5, 2, 2, 6, 4)
#' pScore(FitLinReg(y, x, w = 1:8), g, x)
#' \dontrun{
#' # Fit null model
#' m0 <- FitLinReg(y = y, x = x)
#' # Matrix to test for association
#' g <- matrix(rnorm(2 * length(y)), nrow = length(y))
#' # Prefit model score test
#' pScore(m0 = m0, g = g, x = x)
#' # Standard score test
#' Score(y = y, x = cbind(x, g), l = c(rep(FALSE, ncol(x)), rep(TRUE, ncol(g))))
#' }
pScore <- function(
  m0,
  g,
  x,
  method = "asymptotic",
  n_perturb = 1e3
) {
  .InputCheckPScore(m0 = m0, g = g, x = x, method = method)

  # Number of tested parameters and observations.
  k <- ncol(g)
  n_obs <- nrow(g)
  resid <- m0@Residuals
  v <- m0@V

  if (nrow(g) != n_obs || nrow(x) != n_obs || ncol(x) != ncol(m0@Information)) {
    stop("Use the original design and matching rows for g and x.")
  }
  if (!k) stop("Supply at least one column of g.")
  w <- .FitWeights(m0)
  if (length(w)) {
    keep <- w > 0
    sw <- sqrt(w[keep])
    n_obs <- length(sw)
    resid <- sw * as.numeric(resid)[keep]
    # In whitened coordinates the last k columns of Q span the part
    # of g orthogonal to x. Their unscaled information is the identity.
    design <- sw * cbind(x[keep, , drop = FALSE], g[keep, , drop = FALSE])
    decomp <- qr(design)
    if (decomp$rank < ncol(design)) {
      stop("The positive-weight joint design must have full column rank.")
    }
    z <- qr.Q(decomp)[, ncol(x) + seq_len(k), drop = FALSE]
    ts <- sum(crossprod(z, resid)^2) / v
    if (method == "perturbation") info_inv <- diag(k)
  } else {
    score_out <- ScoreStatStandardWithInfo(g, x, resid, v, m0@Information)
    ts <- score_out$ts
    if (method == "perturbation") {
      z <- qr.resid(qr(x), g)
      info_inv <- score_out$info_e_inv
    }
  }

  # Compute p-value (asymptotic chi-squared or perturbation).
  if (method == "asymptotic") {
    p_val <- stats::pchisq(q = ts, df = k, lower.tail = FALSE)
  } else {
    weights <- .RademacherWeights(n_obs = n_obs, n_perturb = n_perturb)
    perturb_stats <- ScorePerturbation(
      xa = z,
      resid = resid,
      v = v,
      info_e_inv = info_inv,
      weights = weights
    )
    p_val <- .PerturbationPValue(perturb_stats, ts, n_perturb)
  }
  return(.ScoreResult(ts, k, p_val))
}
