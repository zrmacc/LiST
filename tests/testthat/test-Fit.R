# Tests for FitLinReg and fit object methods.

test_that("FitLinReg returns object of class fit", {
  set.seed(1)
  n_obs <- 100
  x <- cbind(1, matrix(stats::rnorm(4 * n_obs), nrow = n_obs))
  b <- c(1, -0.1, 0.2, -0.1, 0)
  y <- as.numeric(x %*% b) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  expect_s4_class(m, "fit")
  expect_named(m@Coefficients, c("Coeff", "Point", "SE", "L", "U", "p"))
  expect_length(m@Residuals, n_obs)
  expect_length(m@Eta, n_obs)
  expect_equal(length(m@V), 1)
  expect_true(is.matrix(m@Information))
})

test_that("FitLinReg with intercept-only design", {
  set.seed(2)
  y <- stats::rnorm(50)
  m <- FitLinReg(y = y)
  expect_s4_class(m, "fit")
  expect_equal(nrow(m@Coefficients), 1)
  expect_equal(m@Coefficients$Coeff[1], "int")
})

test_that("coef.fit returns named vector", {
  set.seed(3)
  n_obs <- 50
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(0, 1) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  b <- coef(m)
  expect_true(is.vector(b))
  expect_named(b)
  expect_length(b, 2)
})

test_that("predict.fit returns fitted values when x is NULL", {
  set.seed(4)
  n_obs <- 50
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(1, 0) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  expect_equal(predict(m), m@Eta)
})

test_that("predict.fit returns predictions for new x when provided", {
  set.seed(5)
  n_obs <- 50
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(1, 0.5) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  x_new <- cbind(1, c(0, 1))
  pred <- predict(m, x = x_new)
  expect_length(pred, 2)
  expect_equal(as.numeric(pred), as.numeric(x_new %*% coef(m)))
})

test_that("residuals.fit returns raw residuals by default", {
  set.seed(6)
  n_obs <- 50
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(0, 1) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  expect_equal(residuals(m), m@Residuals)
})

test_that("residuals.fit type pearson scales by sqrt(V)", {
  set.seed(7)
  n_obs <- 50
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(0, 1) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  r_pearson <- residuals(m, type = "pearson")
  expect_equal(r_pearson, m@Residuals / sqrt(m@V))
})

test_that("vcov.fit returns information matrix by default", {
  set.seed(8)
  n_obs <- 50
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(0, 1) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  expect_equal(vcov(m), m@Information)
})

test_that("vcov.fit with inv=TRUE returns inverse information", {
  set.seed(9)
  n_obs <- 100
  x <- cbind(1, stats::rnorm(n_obs))
  y <- x %*% c(0, 1) + stats::rnorm(n_obs)
  m <- FitLinReg(y = y, x = x)
  info_j_inv <- vcov(m, inv = TRUE)
  expect_equal(
    as.vector(info_j_inv %*% m@Information),
    as.vector(diag(2)),
    tolerance = 1e-8
  )
})
