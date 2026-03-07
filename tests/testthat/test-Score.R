# Tests for Score, wScore, pScore, rScore.

# Shared data for score tests.
set.seed(101)
n_obs <- 200
x <- cbind(1, matrix(stats::rnorm(4 * n_obs), nrow = n_obs))
colnames(x) <- c("int", paste0("x", 1:4))
b <- c(1, -0.1, 0.2, -0.1, 0)
y <- as.numeric(x %*% b) + stats::rnorm(n_obs)

test_that("Score returns vector with names Score, df, p", {
  out <- Score(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE), method = "asymptotic")
  expect_named(out, c("Score", "df", "p"))
  expect_equal(as.vector(out["df"]), 1)
  expect_gte(as.vector(out["p"]), 0)
  expect_lte(as.vector(out["p"]), 1)
})

test_that("Score null true: asymptotic and perturbation p-values are similar", {
  # Test H0: b5 = 0 (true).
  a <- Score(
    y = y,
    x = x,
    l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    method = "asymptotic",
    n_perturb = 500
  )
  p <- Score(
    y = y,
    x = x,
    l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    method = "perturbation",
    n_perturb = 500
  )
  expect_equal(a["p"], p["p"], tolerance = 0.15)
})

test_that("Score rejects when null is false", {
  # Test H0: b2 = 0 (false; true coef is -0.1, but we test 0).
  out <- Score(y = y, x = x, l = c(FALSE, TRUE, FALSE, FALSE, FALSE), method = "asymptotic")
  expect_lt(out["p"], 0.5)
})

test_that("Score with b_10 gives correct null specification", {
  out <- Score(
    y = y,
    x = x,
    l = c(FALSE, TRUE, FALSE, TRUE, FALSE),
    b_10 = c(-0.1, -0.1),
    method = "asymptotic"
  )
  expect_named(out, c("Score", "df", "p"))
  expect_equal(as.vector(out["df"]), 2)
})

test_that("wScore returns vector with names Score, df, p", {
  out <- wScore(
    y = y,
    x = x,
    l = c(FALSE, FALSE, FALSE, TRUE, TRUE),
    w = c(1, 1),
    method = "asymptotic"
  )
  expect_named(out, c("Score", "df", "p"))
  expect_equal(as.vector(out["Score"]), 1)
})

test_that("wScore with custom weights runs without error", {
  expect_error(
    wScore(
      y = y,
      x = x,
      l = c(FALSE, FALSE, FALSE, TRUE, TRUE),
      w = c(2, 1),
      method = "asymptotic"
    ),
    NA
  )
})

test_that("pScore returns vector with names Score, df, p", {
  m0 <- FitLinReg(y = y, x = x)
  g <- matrix(stats::rnorm(2 * n_obs), nrow = n_obs)
  out <- pScore(m0 = m0, g = g, x = x, method = "asymptotic")
  expect_named(out, c("Score", "df", "p"))
  expect_equal(as.vector(out["df"]), 2)
})

test_that("pScore and Score agree for same hypothesis", {
  m0 <- FitLinReg(y = y, x = x[, 1:4, drop = FALSE])
  g <- x[, 5, drop = FALSE]
  p_out <- pScore(
    m0 = m0,
    g = g,
    x = x[, 1:4, drop = FALSE],
    method = "asymptotic"
  )
  s_out <- Score(
    y = y,
    x = x,
    l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    method = "asymptotic"
  )
  expect_equal(p_out["Score"], s_out["Score"], tolerance = 1e-8)
  expect_equal(p_out["df"], s_out["df"])
  expect_equal(p_out["p"], s_out["p"], tolerance = 1e-8)
})

test_that("rScore returns vector of p-values per column", {
  g <- matrix(stats::rnorm(5 * n_obs), nrow = n_obs)
  p_vals <- rScore(y = y, g = g, x = x)
  expect_length(p_vals, 5)
  expect_true(all(p_vals >= 0 & p_vals <= 1))
})

test_that("rScore with one column matches Score asymptotic p-value", {
  g <- x[, 5, drop = FALSE]
  p_r <- rScore(y = y, g = g, x = x[, 1:4, drop = FALSE])
  p_s <- Score(
    y = y,
    x = x,
    l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
    method = "asymptotic"
  )
  expect_equal(as.vector(p_r[1]), as.vector(p_s["p"]), tolerance = 1e-8)
})

test_that("Score and wScore error on invalid l", {
  expect_error(Score(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE), method = "asymptotic"))
  expect_error(Score(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE, FALSE), method = "asymptotic"))
  expect_error(Score(y = y, x = x, l = c(TRUE, TRUE, TRUE, TRUE, TRUE), method = "asymptotic"))
  expect_error(
    wScore(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE), w = 1, method = "asymptotic")
  )
})

test_that("pScore errors when m0 is not of class fit", {
  g <- matrix(stats::rnorm(2 * n_obs), nrow = n_obs)
  expect_error(pScore(m0 = list(), g = g, x = x))
})

# Methodological tests: score statistic and inference under the null.

test_that("Score statistic agrees with direct ScoreStatStandard computation", {
  # Same setup as Score(): partition x, adjust y for b_10, fit null, then statistic.
  l <- c(FALSE, FALSE, FALSE, FALSE, TRUE)
  b_10 <- 0
  xa <- x[, l, drop = FALSE]
  xb <- x[, !l, drop = FALSE]
  y_adj <- y - as.numeric(xa %*% b_10)
  m0 <- LiST:::FitOLS(y = y_adj, x = xb)
  ts_direct <- LiST:::ScoreStatStandard(
    xa = xa,
    xb = xb,
    resid = m0$Resid,
    v = m0$V,
    i_bb = m0$Ibb
  )
  out <- Score(y = y, x = x, l = l, b_10 = b_10, method = "asymptotic")
  expect_equal(as.vector(out["Score"]), ts_direct, tolerance = 1e-10)
})

test_that("Score statistic under null has mean approximately equal to df", {
  # Under H0, T ~ chi-squared(k), so E[T] = k. Simulate under null and check.
  set.seed(201)
  n_sim <- 300
  k <- 1
  ts_vec <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y_sim <- as.numeric(x %*% b) + stats::rnorm(n_obs)
    out <- Score(
      y = y_sim,
      x = x,
      l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
      method = "asymptotic"
    )
    ts_vec[i] <- as.vector(out["Score"])
  }
  expect_equal(mean(ts_vec), k, tolerance = 0.25)
})

test_that("Asymptotic p-value under null is approximately uniform", {
  # Under H0, p-value ~ Uniform(0,1). Check proportion with p < 0.05 is near 0.05.
  set.seed(202)
  n_sim <- 400
  p_vec <- numeric(n_sim)
  for (i in seq_len(n_sim)) {
    y_sim <- as.numeric(x %*% b) + stats::rnorm(n_obs)
    out <- Score(
      y = y_sim,
      x = x,
      l = c(FALSE, FALSE, FALSE, FALSE, TRUE),
      method = "asymptotic"
    )
    p_vec[i] <- as.vector(out["p"])
  }
  prop_low <- mean(p_vec < 0.05)
  expect_gte(prop_low, 0.02)
  expect_lte(prop_low, 0.08)
})

test_that("Score statistic with non-zero b_10 agrees with direct computation", {
  # Test H0: b2 = b4 = -0.1. Adjust y by X_a %*% b_10, then same as above.
  l <- c(FALSE, TRUE, FALSE, TRUE, FALSE)
  b_10 <- c(-0.1, -0.1)
  xa <- x[, l, drop = FALSE]
  xb <- x[, !l, drop = FALSE]
  y_adj <- y - as.numeric(xa %*% b_10)
  m0 <- LiST:::FitOLS(y = y_adj, x = xb)
  ts_direct <- LiST:::ScoreStatStandard(
    xa = xa,
    xb = xb,
    resid = m0$Resid,
    v = m0$V,
    i_bb = m0$Ibb
  )
  out <- Score(
    y = y,
    x = x,
    l = l,
    b_10 = b_10,
    method = "asymptotic"
  )
  expect_equal(as.vector(out["Score"]), ts_direct, tolerance = 1e-10)
  expect_equal(as.vector(out["df"]), 2)
})
