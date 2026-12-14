#' Regression Model
#'
#' Defines the object class returned by fitting functions.
#'
#' @slot Coefficients Regression coefficients.
#' @slot Eta Linear predictors.
#' @slot Information Information.
#' @slot Residuals Outcome residuals.
#' @slot V Residual variance scale estimated using positive-weight rows.
#' @slot Weights Relative precisions in input order, or an empty numeric vector for OLS.
#' @name fit-class
#' @rdname fit-class
#' @exportClass fit

setClass(
  Class = "fit",
  representation = representation(
    Coefficients = "data.frame",
    Eta = "vector",
    Information = "matrix",
    Residuals = "vector",
    V = "numeric",
    Weights = "numeric"
  )
)

# Older fits lack the metadata needed to distinguish WLS from OLS.
.FitWeights <- function(object) {
  if (is.null(attr(object, "Weights", exact = TRUE))) {
    stop("Refit with FitLinReg() to record observation weights.")
  }
  object@Weights
}

########################
# Print method.

########################


#' Print for Regression Models
#'
#' Print method for objects of class \code{fit}.
#'
#' @param x A \code{fit} object.
#' @param ... Unused.
#' @export

print.fit <- function(x, ...) {

  # Helper to round numeric columns for display; leave non-numeric unchanged.
  round_val <- function(v) {
    if (is.numeric(v)) {
      return(signif(v, digits = 3))
    } else {
      return(v)
    }
  }

  # Round coefficient table and print.
  coef_frame <- x@Coefficients
  coef_frame[] <- lapply(coef_frame, round_val)

  cat("Fitted Linear Model\n")
  cat("Estimated Coefficients:\n")
  print(coef_frame)
  cat("\n")
}

########################
# Show method.
########################

#' Show for Regression Models
#' @param object A \code{fit} object.
#' @rdname fit-method

methods::setMethod(
  f = "show",
  signature = c(object = "fit"),
  definition = function(object) {
    print.fit(x = object)
  }
)
########################
# Coef method.
########################

#' Extract Coefficients from a Fitted Regression Model
#'
#' Returns the estimated regression coefficients from an object of class \code{fit}.
#'
#' @param object A \code{fit} object.
#' @param ... Unused.
#' @export

coef.fit <- function(object, ...) {

  # Return named vector of point estimates.
  b <- object@Coefficients$Point
  names(b) <- object@Coefficients$Coeff
  return(b)
}

########################
# Predict method.
########################

#' Prediction from a Fitted Regression Model
#'
#' Returns the predicted values (linear predictor) from an object of class \code{fit}.
#'
#' @param object A \code{fit} object.
#' @param ... Unused.
#' @param x Numeric model matrix. If omitted, returns predictions for the
#'   observations used to fit the model.
#' @export
#' @return A numeric vector of predictions.

predict.fit <- function(object, ..., x = NULL) {

  # Linear predictor: X * beta if x given, otherwise fitted eta.
  if (!is.null(x)) {
    out <- as.numeric(MMP(x, as.matrix(object@Coefficients$Point)))
  } else {
    out <- object@Eta
  }
  return(out)
}

########################
# Resid method.
########################

#' Extract Residuals from a Fitted Regression Model
#'
#' Returns the estimated residuals from an object of class \code{fit}.
#'
#' @param object A \code{fit} object.
#' @param ... Unused.
#' @param type Either raw or pearson. Pearson residuals are scaled by
#'   \eqn{\sqrt{w_i}/\hat{\sigma}} and set to zero for excluded rows.
#' @export
#' @return A numeric vector of residuals.

residuals.fit <- function(object, ..., type = "raw") {

  # Raw or Pearson (standardized) residuals.
  raw <- object@Residuals
  if (type == "raw") {
    out <- raw
  } else {
    w <- .FitWeights(object)
    out <- raw / sqrt(object@V)
    if (length(w)) {
      out <- out * sqrt(w)
      out[w == 0] <- 0
    }
  }
  return(out)
}

########################
# Vcov method.
########################

#' Extract Covariance Matrix from a Fitted Regression Model
#'
#' Returns the (inverse) Fisher information of the regression
#' coefficient \eqn{\hat{\beta}}.
#'
#' @param object A \code{fit} object.
#' @param ... Unused.
#' @param inv Invert information matrix?
#' @export
#' @return A numeric matrix.

vcov.fit <- function(object, ..., inv = FALSE) {

  # Return information matrix or its inverse.
  info_j <- object@Information
  if (inv) {
    info_j <- MatInv(info_j)
  }
  return(info_j)
}
