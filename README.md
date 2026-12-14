
# LiST: Linear Model Score Tests

Zachary R. McCaw <br> Updated: 2026-12-14

[![R-CMD-check](https://github.com/zrmacc/LiST/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zrmacc/LiST/actions/workflows/R-CMD-check.yaml)

## Package Vignette

# Contents

- [Setting](#setting)
- [Mathematical background](#mathematical-background)
- [Example data](#example-data)
- [Score tests](#score-tests)

# Setting

For ordinary least squares, consider the linear model

$$
y = X\beta + \varepsilon, \qquad \varepsilon \sim \mathrm{N}(0, \sigma^2 I_n),
$$

where $y \in \mathbb{R}^n$ is the response,
$X \in \mathbb{R}^{n \times p}$ is the design matrix,
$\beta \in \mathbb{R}^p$ is the regression coefficient, and $\sigma^2$
is the residual variance. This package implements score tests for
hypotheses that a subset of the coefficients equal a reference value,
i.e. $H_0 : \beta_1 = \beta_1^\dagger$, with the remaining coefficients
$\beta_2$ (nuisance) estimated under the null.

# Mathematical background

## Partition and null hypothesis

Partition the design and coefficient as $X = (X_1, X_2)$ and
$\beta = (\beta_1^\top, \beta_2^\top)^\top$, with
$\beta_1 \in \mathbb{R}^k$ the parameters under test and
$\beta_2 \in \mathbb{R}^{p-k}$ the nuisance parameters. The null
hypothesis is

$$
H_0 : \beta_1 = \beta_1^\dagger
$$

for a fixed reference value $\beta_1^\dagger$ (often zero). Fit the
reduced model to the adjusted outcome $y_0 = y-X_1\beta_1^\dagger$. The
null residuals are $\hat r=y_0-X_2\hat\beta_2$.

## Score vector and information

The score for $\beta_1$ evaluated at the null is

$$
U = X_1^\top \hat{r}.
$$

The full-model Fisher information (scaled by $\sigma^2$) has blocks
$I_{11} = X_1^\top X_1$, $I_{12} = X_1^\top X_2$, and
$I_{22} = X_2^\top X_2$. The *efficient information* for $\beta_1$ is
the Schur complement

$$
\mathrm{I}_e = I_{11} - I_{12} I_{22}^{-1} I_{12}^\top.
$$

## Standard score statistic

The score test statistic is the quadratic form

$$
T = \frac{1}{\hat{\sigma}^2} \, U^\top \mathrm{I}_e^{-1} U,
$$

where $\hat{\sigma}^2$ is the residual variance estimate from the null
fit. Under $H_0$, $T \xrightarrow{d} \chi^2_k$ as $n \to \infty$, so
$p$-values are obtained from the chi-squared distribution with $k$
degrees of freedom.

## Perturbation-based $p$-values

First remove the projection of $X_1$ onto $X_2$ to obtain $Z$. For each
replicate $b$, draw a vector $s_b$ of independent random signs with
equal probabilities. The perturbed score is
$U_b=Z^\top (s_b \odot \hat r)$, and the perturbed statistic is

$$
T_b = \frac{1}{\hat{\sigma}^2} \, U_b^\top \mathrm{I}_e^{-1} U_b.
$$

The perturbation $p$-value is the fraction of $\{T, T_1, \ldots, T_B\}$
that are $\geq T$ (including the observed $T$).

## Observation weights for a prefitted model

**FitLinReg** accepts known relative precisions $w_i$. On the
positive-weight rows the errors are independent with covariance
$\sigma^2 W^{-1}$, where $W=\mathrm{diag}(w_i)$. Unit weights recover
ordinary least squares. If the null design has $q$ columns and $n_+$
observations have positive weights, the estimated scale is

$$
\hat\sigma^2 = \frac{\hat r^\top W\hat r}{n_+-q}.
$$

For **pScore**, let $G$ contain the covariates to test, with null
coefficient zero. The adjusted design, scaled score and information are

$$
Z_W=G-X_2(X_2^\top W X_2)^{-1}X_2^\top W G,\qquad
U=Z_W^\top W\hat r,\qquad
\mathrm{I}_e=Z_W^\top WZ_W.
$$

Use the same statistic $T$ as above. For perturbations replace $\hat r$
in $U$ by $s_b\odot\hat r$. Only retained observations receive random
signs. The implementation multiplies each row by $\sqrt{w_i}$ and uses
QR decomposition to project out the null design without constructing a
dense weight matrix.

## Weighted score test

For a weighted combination of the components of $\beta_1$, let
$D_w = \mathrm{diag}(w_1^2, \ldots, w_k^2)$ with user-defined weights
$w_j > 0$. The weighted statistic is $T_w = U^\top D_w U$ (after
renormalizing $w$ so the observed $T_w = 1$). Under $H_0$, $T_w$ is
approximated by a linear combination of $\chi^2_1$ variables; the
package uses the *Davies* algorithm (via **CompQuadForm**) to compute
the $p$-value. Perturbation-based $p$-values are also available for the
weighted test.

# Example data

Data are simulated for $n = 10^3$ subjects. The outcome $y_i$ is normal
with mean $x_i^\top \beta$ and unit variance. The design includes an
intercept and four covariates. Fitting is done with `FitLinReg`.

``` r
library(Rcpp)
library(LiST)

set.seed(102)

n_obs <- 1e3
x <- cbind(1, matrix(rnorm(4 * n_obs), nrow = n_obs))
colnames(x) <- c("int", paste0("x", seq_len(4)))

coef_true <- c(1, -0.1, 0.2, -0.1, 0)
eta <- as.numeric(x %*% coef_true)
y <- eta + rnorm(n_obs)

fit_null <- FitLinReg(y = y, x = x)
show(fit_null)
```

    ## Fitted Linear Model
    ## Estimated Coefficients:
    ##   Coeff   Point     SE       L       U         p
    ## 1   int  1.0200 0.0315  0.9600  1.0800 2.51e-231
    ## 2    x1 -0.1430 0.0328 -0.2070 -0.0786  1.34e-05
    ## 3    x2  0.1780 0.0310  0.1170  0.2380  1.01e-08
    ## 4    x3 -0.0839 0.0317 -0.1460 -0.0218  8.09e-03
    ## 5    x4 -0.0130 0.0322 -0.0761  0.0500  6.85e-01

# Score tests

## Standard test

`Score` performs a score test of $H_0 : \beta_1 = \beta_1^\dagger$. The
tested coefficients are indicated by a logical vector `l`: entries
`TRUE` are constrained under the null; entries `FALSE` are estimated
(nuisance). At least one `TRUE` (so a test is specified) and one `FALSE`
(so the null model is estimable) are required. $p$-values can be
asymptotic (chi-squared) or perturbation-based.

On the example data:

- First: $H_0 : \beta_4 = 0$ (true).
- Second: $H_0 : \beta_2 = 0$ (false).
- Third: $H_0 : \beta_1 = \beta_3 = -0.1$ (true).

``` r
cat("Score test of b4 = 0\n")
Score(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE), method = "asymptotic")
Score(y = y, x = x, l = c(FALSE, FALSE, FALSE, FALSE, TRUE), method = "perturbation")
cat("\n")

cat("Score test of b2 = 0\n")
Score(y = y, x = x, l = c(FALSE, FALSE, TRUE, FALSE, FALSE), method = "asymptotic")
Score(y = y, x = x, l = c(FALSE, FALSE, TRUE, FALSE, FALSE), method = "perturbation")
cat("\n")

cat("Score test of b1 = b3 = -0.1\n")
Score(
  y = y,
  x = x,
  l = c(FALSE, TRUE, FALSE, TRUE, FALSE),
  b_10 = c(-0.1, -0.1),
  method = "asymptotic"
)
Score(
  y = y,
  x = x,
  l = c(FALSE, TRUE, FALSE, TRUE, FALSE),
  b_10 = c(-0.1, -0.1),
  method = "perturbation"
)
cat("\n")
```

    ## Score test of b4 = 0
    ##     Score        df         p 
    ## 0.1647543 1.0000000 0.6848166 
    ##     Score        df         p 
    ## 0.1647543 1.0000000 0.6533467
    ## 
    ## Score test of b2 = 0
    ##        Score           df            p 
    ## 3.180192e+01 1.000000e+00 1.707236e-08 
    ##        Score           df            p 
    ## 31.801923115  1.000000000  0.000999001 
    ## 
    ## Score test of b1 = b3 = -0.1
    ##     Score        df         p 
    ## 2.0582910 2.0000000 0.3573121 
    ##     Score        df         p 
    ## 2.0582910 2.0000000 0.3356643

## Weighted score test

`wScore` performs a weighted score test, assigning different weights to
the components of $\beta_1$. Below we test $H_0 : \beta_3 = \beta_4 = 0$
with weights $(10, 1)$ (emphasizing $\beta_3$) and $(1, 10)$
(emphasizing $\beta_4$). The first component is false
($\beta_3 = -0.1$), the second is true ($\beta_4 = 0$); whether the
weighted test rejects depends on the weight vector.

``` r
cat("Weighted score test of b3 = b4 = 0 (w = c(10, 1))\n")
wScore(
  y = y,
  x = x,
  l = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  w = c(10, 1),
  method = "asymptotic"
)
wScore(
  y = y,
  x = x,
  l = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  w = c(10, 1),
  method = "perturbation"
)
cat("\n")

cat("Weighted score test of b3 = b4 = 0 (w = c(1, 10))\n")
wScore(
  y = y,
  x = x,
  l = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  w = c(1, 10),
  method = "asymptotic"
)
wScore(
  y = y,
  x = x,
  l = c(FALSE, FALSE, FALSE, TRUE, TRUE),
  w = c(1, 10),
  method = "perturbation"
)
```

    ## Weighted score test of b3 = b4 = 0 (w = c(10, 1))
    ##       Score          df           p 
    ## 1.000000000 2.000000000 0.008175889 
    ##       Score          df           p 
    ## 1.000000000 2.000000000 0.006993007 
    ## 
    ## Weighted score test of b3 = b4 = 0 (w = c(1, 10))
    ##     Score        df         p 
    ## 1.0000000 2.0000000 0.6165647 
    ##     Score        df         p 
    ## 1.0000000 2.0000000 0.6123876

## Reusing a weighted fit

The weights in **FitLinReg** apply to observations. The weights in
**wScore** apply to coefficients. With **pScore**, pass the original
matrices in the same row order as the fit. Zero-weight observations keep
their positions in predictions and raw residuals. Refit models saved
before LiST 0.2.0 because they lack weight information.

``` r
precision <- seq(0.5, 2, length.out = n_obs)
yw <- eta + rnorm(n_obs, sd = 1 / sqrt(precision))
precision[1] <- 0
x0 <- x[, 1:4]
g <- x[, 5, drop = FALSE]
prefit <- FitLinReg(yw, x0, w = precision)
pScore(prefit, g, x0)
```

    ##     Score        df         p
    ## 0.6558660 1.0000000 0.4180232

``` r
pScore(prefit, g, x0, method = "perturbation", n_perturb = 999)
```

    ##    Score       df        p
    ## 0.655866 1.000000 0.436000

## Other functions

- **pScore**: Joint score test for a block of covariates using a
  *prefit* null model (same null fit reused; useful when testing many
  $g$ against one null).
- **rScore**: Repeated score tests, one per column of a matrix $g$, each
  testing that column’s coefficient is zero adjusting for $x$; supports
  missing values in $g$ and reuses a single null fit for speed.
