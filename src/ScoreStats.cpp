// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

//' Standard score test statistic
//'
//' Computes the score test statistic for the hypothesis that a subset of
//' regression coefficients is zero, given the null-model fit. Formula:
//' \eqn{T = (1/\sigma^2) U' (I_{11} - I_{12} I_{22}^{-1} I_{12}')^{-1} U},
//' where \eqn{U = X_a' r} is the score, \eqn{r} is the residual vector,
//' \eqn{X_a} is the design for tested coefficients, and \eqn{I_{11}, I_{12}, I_{22}}
//' are blocks of the information matrix.
//'
//' @param xa Design matrix for tested coefficients (n x k).
//' @param xb Design matrix for null model (n x p).
//' @param resid Residual vector from null fit (length n).
//' @param v Residual variance from null fit (scalar).
//' @param i_bb Information matrix for null parameters (p x p), typically Ibb from fit.
//' @return The score test statistic (scalar).
// [[Rcpp::export]]
double ScoreStatStandard(
    const arma::mat& xa,
    const arma::mat& xb,
    const arma::vec& resid,
    double v,
    const arma::mat& i_bb) {

  // Score vector U = X_a' * r.
  arma::vec score_u = xa.t() * resid;

  // Information blocks for tested (I_11, I_12) and nuisance (I_22) parameters.
  arma::mat i_11 = xa.t() * xa;
  arma::mat i_12 = xa.t() * xb;
  arma::mat i_22 = i_bb * v;

  // Efficient information: Schur complement I_11 - I_12 * I_22^{-1} * I_12'.
  arma::mat info_e = i_11 - i_12 * arma::solve(i_22, i_12.t());

  // Test statistic: (1/v) * U' * inv(info_e) * U.
  double ts = (1.0 / v) * arma::as_scalar(score_u.t() * arma::solve(info_e, score_u));
  return ts;
}

//' Standard score statistic and inverse efficient information
//'
//' Same as \code{ScoreStatStandard} but also returns the inverse of the
//' efficient information matrix, for use in perturbation p-value computation.
//'
//' @param xa Design matrix for tested coefficients (n x k).
//' @param xb Design matrix for null model (n x p).
//' @param resid Residual vector from null fit (length n).
//' @param v Residual variance from null fit (scalar).
//' @param i_bb Information matrix for null parameters (p x p).
//' @return List with elements \code{ts} (test statistic) and \code{info_e_inv} (k x k matrix).
// [[Rcpp::export]]
Rcpp::List ScoreStatStandardWithInfo(
    const arma::mat& xa,
    const arma::mat& xb,
    const arma::vec& resid,
    double v,
    const arma::mat& i_bb) {

  // Same blocks and efficient information as ScoreStatStandard.
  arma::vec score_u = xa.t() * resid;
  arma::mat i_11 = xa.t() * xa;
  arma::mat i_12 = xa.t() * xb;
  arma::mat i_22 = i_bb * v;
  arma::mat info_e = i_11 - i_12 * arma::solve(i_22, i_12.t());
  arma::mat info_e_inv = arma::pinv(info_e);

  // Test statistic and inverse efficient information for perturbation loop.
  double ts = (1.0 / v) * arma::as_scalar(score_u.t() * info_e_inv * score_u);
  return Rcpp::List::create(
      Rcpp::Named("ts") = ts,
      Rcpp::Named("info_e_inv") = info_e_inv);
}

//' Perturbation-based score statistics (standard form)
//'
//' For each column of \code{weights}, computes the score statistic using
//' the perturbed score \eqn{U_b = X_a' (w \odot r)}, where \eqn{w} is the
//' column and \eqn{r} is the residual vector. Used for perturbation p-values.
//'
//' @param xa Design matrix for tested coefficients (n x k).
//' @param resid Residual vector from null fit (length n).
//' @param v Residual variance (scalar).
//' @param info_e_inv Inverse of the efficient information matrix (k x k).
//' @param weights Matrix of Rademacher weights (n x n_perturb); each column is one perturbation.
//' @return Vector of length n_perturb containing the perturbed test statistics.
// [[Rcpp::export]]
arma::vec ScorePerturbation(
    const arma::mat& xa,
    const arma::vec& resid,
    double v,
    const arma::mat& info_e_inv,
    const arma::mat& weights) {
  const int n_perturb = static_cast<int>(weights.n_cols);
  arma::vec perturb_stats(n_perturb);
  for (int i = 0; i < n_perturb; i++) {

    // Perturbed score U_b = X_a' * (w .* resid) for this column of weights.
    arma::vec u_b = xa.t() * (weights.col(i) % resid);

    // Statistic (1/v) * U_b' * inv(info_e) * U_b.
    perturb_stats(i) = (1.0 / v) * arma::as_scalar(u_b.t() * info_e_inv * u_b);
  }
  return perturb_stats;
}

//' Perturbation-based score statistics (weighted form)
//'
//' For each column of \code{weights}, computes the weighted score statistic
//' \eqn{T_b = U_b' D_{w^2} U_b}, where \eqn{U_b = X_a' (w \odot r)} is the
//' perturbed score and \eqn{D_{w^2}} is diagonal with squared weights.
//'
//' @param xa Design matrix for tested coefficients (n x k).
//' @param resid Residual vector from null fit (length n).
//' @param w Weight vector (length k), already renormalized so observed stat = 1.
//' @param weights Matrix of Rademacher weights (n x n_perturb).
//' @return Vector of length n_perturb containing the perturbed test statistics.
// [[Rcpp::export]]
arma::vec ScorePerturbationWeighted(
    const arma::mat& xa,
    const arma::vec& resid,
    const arma::vec& w,
    const arma::mat& weights) {
  const int n_perturb = static_cast<int>(weights.n_cols);
  arma::vec perturb_stats(n_perturb);
  for (int i = 0; i < n_perturb; i++) {

    // Perturbed score U_b = X_a' * (Rademacher weights .* resid).
    arma::vec u_b = xa.t() * (weights.col(i) % resid);

    // Weighted statistic U_b' * diag(w^2) * U_b = sum((w.^2) .* (U_b.^2)).
    perturb_stats(i) = arma::accu((w % w) % (u_b % u_b));
  }
  return perturb_stats;
}

//' Repeated score statistics (one per column of g)
//'
//' For each column of \code{g}, computes the score test statistic for
//' \eqn{H_0: \gamma_j = 0} adjusting for \code{x}, allowing NA in \code{g}.
//' Uses the same null fit (resid, v, j_22) for all columns. For column j,
//' only rows with non-NA \code{g(j)} are used; the information for the
//' nuisance parameters is adjusted by subtracting the contribution of
//' missing rows.
//'
//' @param g Covariate matrix (n x q); may contain NA (stored as NaN).
//' @param x Null model design matrix (n x p).
//' @param resid Residuals from null fit (length n).
//' @param v Residual variance (scalar).
//' @param j_22 Base information matrix for null parameters (p x p), typically Ibb * v from fit.
//' @return Vector of length q containing the score test statistics.
// [[Rcpp::export]]
arma::vec ScoreStatsRepeated(
    const arma::mat& g,
    const arma::mat& x,
    const arma::vec& resid,
    double v,
    const arma::mat& j_22) {
  const int q = static_cast<int>(g.n_cols);
  arma::vec score_stats(q);
  for (int j = 0; j < q; j++) {

    // Indices of rows with finite g(:, j); skip column if all missing.
    arma::vec col_j = arma::vec(g.col(j));
    arma::uvec key = arma::find_finite(col_j);
    if (key.n_elem == 0) {
      score_stats(j) = arma::datum::nan;
      continue;
    }
    arma::vec g0 = col_j.elem(key);
    arma::mat x0 = x.rows(key);
    arma::vec e0 = resid.elem(key);

    // Indices of rows with missing g(:, j); adjust I_22 by subtracting their X'X.
    arma::vec mask(col_j.n_elem);
    for (arma::uword i = 0; i < col_j.n_elem; i++) {
      mask(i) = std::isfinite(col_j(i)) ? 1.0 : 0.0;
    }
    arma::uvec key_miss = arma::find(mask < 0.5);
    arma::mat i_11 = g0.t() * g0;
    arma::mat i_12 = g0.t() * x0;
    arma::mat i_22 = j_22;
    if (key_miss.n_elem > 0) {
      arma::mat x1 = x.rows(key_miss);
      i_22 = j_22 - x1.t() * x1;
    }

    // Efficient information (scalar when testing one coefficient).
    double info_e = arma::as_scalar(i_11 - i_12 * arma::solve(i_22, i_12.t()));

    // Score u = g0' * e0 and statistic u^2 / (v * info_e).
    double u = arma::as_scalar(g0.t() * e0);
    score_stats(j) = (u * u) / (v * info_e);
  }
  return score_stats;
}
