## Version 0.2.0

* Use diagonal relative precision weights in both pScore methods.
  Refit saved models from earlier versions before calling pScore or
  requesting Pearson residuals, as older fits did not retain weights.
* Exclude zero-weight observations from estimation, residual degrees of
  freedom and perturbations. Keep fitted values and raw residuals in input
  order and scale Pearson residuals by the fitted observation precision.

* Count numerical ties consistently when calculating perturbation p-values.

## Version 0.1.0

* Perturb nuisance-adjusted scores using the requested draw count. Handle single and zero weighted scores.
* Use matrix cross-products for weighted least squares.
