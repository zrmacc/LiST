// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Matrix Inner Product
//'
//' Calculates the product \eqn{A'B}.
//'
//' @param a Numeric matrix.
//' @param b Numeric matrix.
//' @return Numeric matrix.
// [[Rcpp::export]]
arma::mat MatIP(const arma::mat& a, const arma::mat& b) {
  return a.t() * b;
}

//' Matrix Inverse
//'
//' Calculates \eqn{A^{-1}}.
//'
//' @param a Numeric matrix.
//' @return Numeric matrix.
// [[Rcpp::export]]
arma::mat MatInv(const arma::mat& a) {
  return arma::pinv(a);
}

//' Matrix Matrix Product
//'
//' Calculates the product \eqn{AB}.
//'
//' @param a Numeric matrix.
//' @param b Numeric matrix.
//' @return Numeric matrix.
// [[Rcpp::export]]
arma::mat MMP(const arma::mat& a, const arma::mat& b) {
  return a * b;
}

//' Quadratic Form
//'
//' Calculates the quadratic form \eqn{X'AX}.
//'
//' @param x Numeric matrix.
//' @param a Numeric matrix.
//' @return Numeric matrix.
// [[Rcpp::export]]
arma::mat MatQF(const arma::mat& x, const arma::mat& a) {
  return x.t() * a * x;
}

//' Schur complement
//'
//' Calculates the efficient information \eqn{I_{bb}-I_{ba}I_{aa}^{-1}I_{ab}}.
//'
//' @param i_bb Information of target parameter.
//' @param i_aa Information of nuisance parameter.
//' @param i_ba Cross information between target and nuisance parameters.
//' @return Numeric matrix.
// [[Rcpp::export]]
arma::mat SchurC(
    const arma::mat& i_bb,
    const arma::mat& i_aa,
    const arma::mat& i_ba) {

  // Efficient information: I_bb - I_ba * I_aa^{-1} * I_ba'.
  arma::mat result = i_bb - i_ba * arma::solve(i_aa, i_ba.t());
  return result;
}
