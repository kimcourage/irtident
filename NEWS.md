# irtident 0.1.1

* Refits in all diagnostics keep the estimation settings of the fitted model: survey weights, latent density (`dentype`), quadrature, tolerance and `technical` settings.
* `id_samplesize()` keeps fixed parameters, bounds and priors, and draws latent traits from the latent density of the generating model.
* `id_profile()` and `id_multistart()` compare models with priors on the log-likelihood plus the log prior density. Curves and solutions have a new `logprior` column.
* `id_profile()` continues a side of the default grid that ends without crossing the cutoff until it crosses, up to 0.99 for `g`, 0.01 for `u` and eight times the initial distance from the estimate for other parameters. `extend = FALSE` keeps the initial grid.
* `id_profile()` profiles negative slopes on both sides of the estimate.
* `id_profile()` reports a side as `"failed"`, with status `"failed"`, when the refits beyond its last fitted value failed. Printed profiles list the number of failed refits.
* `id_diagnose()` states first when the model did not converge.
* Models that cannot be reproduced from their data, parameters and settings, such as models with covariates, give an error.
* `id_local()` reports `singular = TRUE` when the covariance matrix from mirt is not positive definite.

# irtident 0.1.0

Initial release.

* `id_local()`: item-level variance-inflation decomposition (conditional, within-item, between-item) from the information matrix, boundary flags and weakly identified directions from the scaled information matrix.
* `id_profile()`: profile likelihood intervals with closed / bound / open sides, traced by continuation. Bounds of `g` and `u` are judged with the 50:50 mixture of chi-squared(0) and chi-squared(1).
* `id_multistart()`: multi-start estimation and clustering of solutions into equivalent-fit clusters and inferior optima.
* `id_samplesize()`: repeated-estimate mean and SD, mirt SE, fitting success, convergence and SE failure across simulated sample sizes.
* `id_diagnose()`: combines local, profile and multi-start diagnostics by item.
* Supports unidimensional single-group models from `mirt::mirt()` with itemtypes `Rasch`, `2PL`, `3PL`, `3PLu`, `4PL` and `graded`.
