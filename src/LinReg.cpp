// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Ordinary Least Squares
//'
//' Fits the standard OLS model.
//'
//' @param y Numeric vector.
//' @param x Numeric matrix.
//'
//' @return List containing the following:
//' \item{Beta}{Regression coefficient.}
//' \item{V}{Outcome variance.}
//' \item{Ibb}{Information matrix for beta.}
//' \item{Resid}{Outcome residuals.}
//'
// [[Rcpp::export]]
Rcpp::List FitOLS(const arma::vec& y, const arma::mat& x) {
  const int n_obs = static_cast<int>(y.n_elem);
  const int p = static_cast<int>(x.n_cols);

  // Cross-product X'X and OLS solution.
  const arma::mat info_a = x.t() * x;
  const arma::vec beta = arma::solve(info_a, x.t() * y);
  const arma::vec resid = y - x * beta;

  // Residual variance and information scaled by variance.
  const double qf = arma::dot(resid, resid);
  const double v = qf / (n_obs - p);
  const arma::mat i_bb = info_a / v;
  return Rcpp::List::create(
      Rcpp::Named("Beta") = beta,
      Rcpp::Named("V") = v,
      Rcpp::Named("Ibb") = i_bb,
      Rcpp::Named("Resid") = resid);
}

//' Weighted Least Squares
//'
//' Fits the following weighted least squares model:
//' \eqn{y_{i}=x_{i}'\beta+\epsilon_{i}}. Here, the subject-specific residual is
//' normally distributed with mean zero and variance \eqn{\sigma^{2}/w_{i}}.
//' \eqn{w_{i}} is a known, subject-specific weight, and \eqn{\sigma} is a
//' common scale parameter.
//'
//' @param y Response vector.
//' @param x Design matrix.
//' @param w Weight vector.
//'
//' @return List containing the following:
//' \item{Beta}{Regression coefficient.}
//' \item{V}{Outcome variance.}
//' \item{Ibb}{Information matrix for beta.}
//' \item{Resid}{Outcome residuals.}
//'
// [[Rcpp::export]]
Rcpp::List FitWLS(
    const arma::vec& y,
    const arma::mat& x,
    const arma::vec& w
) {
  const int n_obs = static_cast<int>(y.n_elem);
  const int p = static_cast<int>(x.n_cols);

  // Weighted cross-product X'WX and right-hand side X'Wy.
  arma::mat info_a = arma::zeros<arma::mat>(p, p);
  for (int i = 0; i < n_obs; i++) {
    info_a += w(i) * (x.row(i).t() * x.row(i));
  }
  arma::vec u_rhs = arma::zeros<arma::vec>(p);
  for (int i = 0; i < n_obs; i++) {
    u_rhs += x.row(i).t() * w(i) * y(i);
  }

  // WLS solution, residuals, weighted RSS, and scaled information.
  const arma::vec beta = arma::solve(info_a, u_rhs);
  const arma::vec resid = y - x * beta;
  const double qf = arma::accu(w % resid % resid);
  const double v = qf / (n_obs - p);
  const arma::mat i_bb = info_a / v;
  return Rcpp::List::create(
      Rcpp::Named("Beta") = beta,
      Rcpp::Named("V") = v,
      Rcpp::Named("Ibb") = i_bb,
      Rcpp::Named("Resid") = resid);
}
