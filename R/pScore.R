# Purpose: Prefit score test.
# Updated: 2026-03-06.

#' Prefit Model Score Test
#'
#' Performs a joint score test on the covariates in \code{g} using a previously
#' fit null model \code{m0}.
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
#' \dontrun{
#' # Fit null model
#' m0 <- FitLinReg(y = y, x = x)
#' # Matrix to test for association
#' g <- matrix(rnorm(2e3), nrow = 1e3)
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

  # Compute score statistic and inverse efficient information in one C++ call.
  score_out <- ScoreStatStandardWithInfo(
    xa = g,
    xb = x,
    resid = resid,
    v = v,
    i_bb = m0@Information
  )
  ts <- score_out$ts

  # Compute p-value (asymptotic chi-squared or perturbation).
  if (method == "asymptotic") {
    p_val <- stats::pchisq(q = ts, df = k, lower.tail = FALSE)
  } else {
    weights <- .RademacherWeights(n_obs = n_obs, n_perturb = n_perturb)
    perturb_stats <- ScorePerturbation(
      xa = qr.resid(qr(x), g),
      resid = resid,
      v = v,
      info_e_inv = score_out$info_e_inv,
      weights = weights
    )
    p_val <- .PerturbationPValue(perturb_stats, ts, n_perturb)
  }
  return(.ScoreResult(ts, k, p_val))
}
