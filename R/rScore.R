# Purpose: Repeated score test.
# Updated: 2026-03-06.

#' Repeated Score Test
#'
#' Individually tests each column of \code{g} for association with \code{y}
#' while adjusting for \code{x}. \code{g} may contain missing elements, although
#' the remaining model matrices may not. \code{rScore} accelerates association
#' testing by recycling the same null model for each hypothesis test.
#'
#' @param y Numeric response vector.
#' @param g Numeric matrix of covariates for the target outcome whose regression
#'   coefficients are zero under the null.
#' @param x Numeric model matrix included in the null model.
#' @return Vector of asymptotic p-values, one for each column of \code{g}.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Genotypes
#' g <- replicate(stats::rbinom(n = 1e3, size = 2, prob = 0.25), n = 2000)
#' g[sample(length(g), size = floor(0.01 * length(g)), replace = FALSE)] <- NA
#' storage.mode(g) <- "numeric"
#' # Repeated Score Test
#' p_vals <- rScore(y = y, g = g, x = x)
#' }
rScore <- function(y, g, x) {
  .InputCheckRScore(y = y, g = g, x = x)

  # Fit the null model and get residuals, variance, and scaled information.
  m0 <- FitOLS(y = y, x = x)
  resid <- m0$Resid
  v <- m0$V
  j_22 <- m0$Ibb * v

  # Score statistic for each column of g (C++ handles NA per column).
  score_stats <- ScoreStatsRepeated(
    g = g,
    x = x,
    resid = resid,
    v = v,
    j_22 = j_22
  )
  p_vals <- stats::pchisq(q = score_stats, df = 1, lower.tail = FALSE)
  return(p_vals)
}
