test_that("a shift absorbed by the intercept leaves the weighted score unchanged", {
  y <- c(1, 4, 3, 5, 2, 2, 6, 4)
  x <- matrix(1, 8, 1)
  g <- matrix(rep(0:1, 4), 8, 1)
  fit <- FitLinReg(y, x, 1:8)
  out <- pScore(fit, g, x)
  expect_equal(out, pScore(fit, g + 1, x), tolerance = 1e-10)
  expect_equal(unname(out["p"]), 0.81422504, tolerance = 1e-7)
})

test_that("joint scores match independent weighted regressions and sign flips", {
  set.seed(414)
  n <- 43
  x <- cbind(1, rnorm(n))
  g <- cbind(rnorm(n), rnorm(n))
  w <- runif(n, 0.1, 4)
  w[c(2, 19, 39)] <- 0
  y <- 2 + x[, 2] + rnorm(n)
  fit <- FitLinReg(y, x, w)
  keep <- w > 0
  null <- lm.wfit(x, y, w)
  full <- lm.wfit(cbind(x, g), y, w)
  rss <- function(f) sum(w * f$residuals^2)
  v <- rss(null) / (sum(keep) - ncol(x))
  stat <- (rss(null) - rss(full)) / v
  expect_equal(unname(coef(fit)), unname(null$coefficients))
  expect_equal(fit@V, v)
  expect_equal(unname(vcov(fit, inv = TRUE)), unname(v * solve(crossprod(x, w * x))))
  expect_equal(pScore(fit, g, x),
               c(Score = stat, df = 2, p = pchisq(stat, 2, lower.tail = FALSE)),
               tolerance = 1e-10)

  # Explicit weighted projection and quadratic forms, independent of LiST.
  z <- g - x %*% solve(crossprod(x, w * x), crossprod(x, w * g))
  info <- crossprod(z, w * z)
  b <- 199L
  set.seed(801)
  signs <- matrix(2 * rbinom(sum(keep) * b, 1, 0.5) - 1, sum(keep))
  scores <- crossprod(z[keep, ], signs * (w * null$residuals)[keep])
  simulated <- colSums(scores * solve(info, scores)) / v
  expected <- (1 + sum(simulated >= stat)) / (b + 1)
  set.seed(801)
  res <- pScore(fit, g, x, "perturbation", b)
  expect_equal(unname(res["p"]), expected)
  expect_equal(unname(res["Score"]), stat, tolerance = 1e-10)
})

test_that("zero-weight rows are excluded and fitted outputs stay aligned", {
  set.seed(77)
  x <- cbind(1, rnorm(30))
  g <- matrix(rnorm(30))
  y <- rnorm(30)
  w <- rep(c(1, 0, 2), 10)
  use <- w > 0
  sub <- FitLinReg(y[use], x[use, ], w[use])
  fit <- FitLinReg(y, x, w)
  expect_equal(fit@V, sub@V)
  expect_equal(fit@Information, sub@Information)
  expect_equal(as.numeric(residuals(fit)), y - as.numeric(predict(fit)))
  expect_equal(as.numeric(residuals(fit, type = "pearson")),
               sqrt(w / fit@V) * as.numeric(residuals(fit)))
  for (method in c("asymptotic", "perturbation")) {
    score <- function(f, a, b) {
      set.seed(123)
      pScore(f, a, b, method, 99)
    }
    ref <- score(sub, g[use, , drop = FALSE], x[use, ])
    expect_equal(score(fit, g, x), ref)
    expect_equal(score(FitLinReg(y, x, w * 13), g + x[, 2], x), ref)
    expect_equal(score(FitLinReg(y, x, rep(3, 30)), g, x),
                 score(FitLinReg(y, x), g, x))
  }
})

test_that("invalid weights and non-estimable weighted models fail clearly", {
  x <- cbind(1, 1:6)
  y <- c(4, 1, 5, 7, 3, 6)
  for (w in list(1:3, c(-1, 1:5), c(Inf, 1:5), c(NA, 1:5), diag(6), letters[1:6])) {
    expect_error(FitLinReg(y, x, w), "weight")
  }
  expect_error(FitLinReg(y, x, rep(0, 6)), "positive")
  expect_error(FitLinReg(y, x, c(1, 1, 0, 0, 0, 0)), "positive")
  expect_error(FitLinReg(y, cbind(1, c(1, 1, 1, 1, 2, 3)), c(1:4, 0, 0)), "rank")
  fit <- FitLinReg(y, x, 1:6)
  expect_error(pScore(fit, matrix(1, 6), x), "rank")
  expect_error(pScore(fit, matrix(1:5), x), "rows")
  attr(fit, "Weights") <- NULL
  expect_error(pScore(fit, matrix(y), x), "Refit")
})

test_that("roundoff does not discard tied sign flips in small samples", {
  expect_equal(.PerturbationPValue(c(1 - 2e-15, 1, 1 - 1e-10), 1, 3), 3/4)
  set.seed(44)
  x <- cbind(1, rnorm(6))
  g <- matrix(rnorm(12), 6)
  y <- rnorm(6)
  w <- runif(6, 0.2, 1.5)
  evaluate <- function(weights, tested) {
    set.seed(71)
    pScore(FitLinReg(y, x, weights), tested, x, "perturbation", 999)
  }
  expect_equal(evaluate(w, g), evaluate(7 * w, g + x), tolerance = 1e-10)
})
