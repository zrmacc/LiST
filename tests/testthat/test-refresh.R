test_that("scalar weights and nuisance adjustment are well defined", {
  y <- rep(c(1, 3, 2, 2, 5, 2), 8)
  x <- cbind(1, seq_along(y))
  l <- c(FALSE, TRUE)
  expect_equal(unname(wScore(y, x, l, w = 0)["p"]), 1)
  expect_true(is.finite(wScore(y, x, l, w = 2)["p"]))
  test <- function(x) {
    set.seed(1)
    Score(y, x, l, method = "perturbation", n_perturb = 99)
  }
  expect_equal(test(x), test(cbind(1, x[, 2] + 100)))
  expect_equal(as.numeric(coef(FitLinReg(y, x, w = 1:48))),
               as.numeric(lm.wfit(x, y, 1:48)$coefficients))
})
