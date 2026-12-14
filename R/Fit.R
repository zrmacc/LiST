# Purpose: Master fitting function for linear regression.
# Updated: 2026-12-14.

#' Fit Linear Regression Model
#'
#' @param y Numeric outcome vector.
#' @param x Numeric model matrix. Include an intercept.
#' @param w Optional numeric vector of known relative precisions. Independent
#'   errors have variance \eqn{\sigma^2/w_i} on positive-weight rows.
#'   Zero weights exclude rows from estimation. Residual degrees of freedom
#'   equal the number of positive weights minus the number of design columns.
#'   The design must have full rank on the retained rows.
#' @return A \code{fit} object with predictions, raw residuals and, for
#'   weighted fits, the supplied weights in original row order.
#' @param sig Significance level, for CIs.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Generate data
#' set.seed(100)
#' # Design
#' x <- cbind(1, matrix(stats::rnorm(4e3), nrow = 1e3))
#' colnames(x) <- c("int", paste0("x", seq_len(4)))
#' b <- c(1, -0.1, 0.2, -0.1, 0)
#' # Linear predictor
#' h <- as.numeric(MMP(x, b))
#' # Outcome
#' y <- h + stats::rnorm(1e3)
#' # Model fit
#' m <- FitLinReg(y = y, x = x)
#' show(m)
#' }
FitLinReg <- function(
  y,
  x = NULL,
  w = NULL,
  sig = 0.05
) {
  n_obs <- length(y)
  .InputCheckFitLinReg(y = y, x = x)
  if (is.null(x)) {
    x <- array(1, dim = c(n_obs, 1))
    colnames(x) <- "int"
  }

  if (nrow(x) != n_obs) stop("Expected one design row per response.")
  if (is.null(w)) {
    m <- FitOLS(y = y, x = x)
    w <- numeric()
  } else {
    if (!is.numeric(w) || !is.null(dim(w)) || length(w) != n_obs ||
        any(!is.finite(w) | w < 0)) {
      stop("Supply one finite nonnegative weight per observation.")
    }
    w <- as.numeric(w)
    keep <- w > 0
    if (sum(keep) <= ncol(x)) {
      stop("Need more positive weights than design columns.")
    }
    # Fit only retained rows so the variance denominator is n_positive - p.
    x_fit <- x[keep, , drop = FALSE]
    if (qr(x_fit * sqrt(w[keep]))$rank < ncol(x)) {
      stop("The positive-weight design must have full column rank.")
    }
    m <- FitWLS(y = y[keep], x = x_fit, w = w[keep])
    if (!is.finite(m$V) || m$V <= 0) {
      stop("Weighted residual variance must be positive and finite.")
    }
  }

  # Extract coefficient vector and compute fitted values.
  b <- m$Beta
  h <- as.numeric(MMP(x, as.matrix(b)))

  # Information matrix and standard errors.
  info_j <- m$Ibb
  info_j_inv <- MatInv(info_j)
  se <- sqrt(diag(info_j_inv))

  # Build coefficient table (name, estimate, SE).
  if (is.null(colnames(x))) {
    colnames(x) <- paste0("x", seq_len(ncol(x)))
  }
  coef_frame <- data.frame(colnames(x), b, se)
  colnames(coef_frame) <- c("Coeff", "Point", "SE")
  rownames(info_j) <- colnames(info_j) <- colnames(x)

  # Confidence limits and two-sided p-values.
  z <- stats::qnorm(1 - sig / 2)
  coef_frame$L <- coef_frame$Point - z * coef_frame$SE
  coef_frame$U <- coef_frame$Point + z * coef_frame$SE
  coef_frame$p <- 2 * stats::pnorm(abs(coef_frame$Point / coef_frame$SE), lower.tail = FALSE)

  # Construct and return the fit S4 object.
  out <- methods::new(
    Class = "fit",
    Coefficients = coef_frame,
    Eta = h,
    Information = info_j,
    Residuals = if (length(w)) as.numeric(y) - h else m$Resid,
    V = m$V,
    Weights = w
  )
  return(out)
}
