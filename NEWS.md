# orthoMTL (development version)

## Bug fixes

* `orthoMTL(logistic = TRUE, survival = TRUE)` ignored the censoring mask in
  the gradient (#18, fixed in #19 by @M-Colley). The mask was applied to the
  loss but not to the logistic gradient, so masked (censored) entries still
  drove the fit: flipping only the masked labels changed the coefficients by
  up to 0.44 in the #18 reproduction. Masked entries now contribute nothing to
  the gradient, in both the disjoint and the non-disjoint solver. This changes
  numerical results for logistic survival fits only; logistic survival
  results produced with 0.1.1 or earlier should be recomputed. Regression,
  classification and squared-loss survival fits are unchanged (bit-identical
  to 0.1.1, and still identical to orthopen 1.1.0 on the shared cases).
* With `survival = TRUE`, `NA` entries in `Y` (as produced by
  `create_longitudinal_labels()`) or in `censored.mat` are now treated as
  masked. Previously they made the logistic fit stop with
  `missing value where TRUE/FALSE needed`.
* `orthoMTL(survival = TRUE)` now stops early with an error when
  `censored.mat` does not have the same dimensions as `Y`.

## New features

* `orthoMTL()`, `cv_orthoMTL()` and `bootstrap_orthoMTL()` gain
  `intercept = FALSE`. With `intercept = TRUE`, an unpenalised per-task
  intercept is fitted and returned as `fit$intercept`, and `predict()` adds it.
  Use it when `X` is centred or standardised in survival or logistic mode, so
  the model can represent the baseline probability. The default `FALSE` keeps
  the previous model exactly, and older fitted objects still predict as before.
* `cv_orthoMTL()` exposes `tol`, `stop_no_improve` and `max_iter`, passed to
  `orthoMTL()`. Lowering `max_iter`, or using `schedule = "log"`, bounds the
  cost of `disjoint = TRUE` grid searches.

## Behaviour changes

* `cv_orthoMTL()` now searches `alphas = c(0, 0.5, 0.9)` by default instead of
  `alphas = 0`, so the default grid includes sparse elastic-net fits. Calls
  that rely on the default grid can select a different model than in 0.1.1;
  pass `alphas = 0` to reproduce the old search.
* The README quick-start examples now use `alpha = 0.5`.

# orthoMTL 0.1.1 (2026-10-19)

## Package metadata

* `DESCRIPTION` now lists the project page (`URL`) and the issue tracker
  (`BugReports`), so bug reports can be filed from the CRAN page.

## Bug fixes

* `nnmaxheap_C()`, the projection onto non-negative, non-increasing vectors,
  returned wrong values in the 0.1.0 release (#12, reported by @D4EM3ON). Any
  single-element block overwrote the first value of the next block, and a
  negative final value was not clipped at 0. For example,
  `nnmaxheap_C(c(5, 3, 3, 1))` returned `5 5 5 1` instead of `5 3 3 1`, and
  `nnmaxheap_C(c(3, 1, 2, -1))` returned `3 3 3 -1` instead of `3 1.5 1.5 0`.
  The output was still non-increasing, but its values were inflated, so this
  changes numerical results wherever the projection is applied:
  `predict()` on survival fits (`survival = TRUE`) and the scores used by
  `cv_orthoMTL(survival = TRUE)`, hence its model selection. Regression and
  classification fits are not affected. Results produced with 0.1.0 on
  survival data should be recomputed. The projection used in the earlier
  internal versions of the code behind the published analyses was correct and
  is not affected. The function is now tested against an isotonic-regression
  oracle (`stats::isoreg`).

# orthoMTL 0.1.0 (2026-07-10)

## Renamed from `orthopen` to `orthoMTL`

This release represents a major refactor and scope expansion of the
`orthopen` package (https://github.com/kevinVervier/orthopen).

## New features

* **Survival analysis mode**: `survival` and `censored.mat` arguments
  in `orthoMTL()` enable censored time-to-event data.
* **Elastic-net sparsity**: `alpha` mixing parameter in [0, 1] blending
  the orthogonality penalty (`alpha = 0`) with L1/Lasso (`alpha = 1`).
* **Survival data utilities**: `create_longitudinal_labels()`,
  `create_indicator_matrix()`, `create_constraint_matrix()`.
* **Cross-validation**: `cv_orthoMTL()` with parallel grid search over
  lambda, step size, diagonal value, and elastic-net mixing.
* **Bootstrap inference**: `bootstrap_orthoMTL()` compares real
  coefficient variability against null-model permutations.
* **Evaluation**: `cindex_mtl()` for multi-task concordance index.
* **Visualisation suite**: `plot_heatmap()`, `plot_correlation()`,
  `plot_prediction()`, `plot_bootstrap()`.

## Breaking changes from `orthopen`

* Function renamed: `orthopen()` → `orthoMTL()`.
* Return list key renamed: `$W` → `$B`.
* Default `disjoint` changed from `TRUE` to `FALSE`.
* Elastic-net is controlled by a single `alpha` mixing parameter in
  [0, 1] (replacing the `enet`/`lambda1` pair). The penalty is
  `lambda * [(1-alpha)/2 * Omega_K(W)^2 + alpha * ||W||_1]`, ported from
  orthopen v1.1.0. This fixes the previous inconsistent mixing
  (L2 ≈ 0.25*lambda vs L1 = 0.5*lambda1).
* `Iso` package dependency removed; replaced by internal
  `nnmaxheap_C()`.

## Bug fixes

* Variable `T` (masking `base::TRUE`) renamed to `numTasks`.
* Input validation added for `X`, `Y`, `lambda`, `alpha`.
* Warning emitted when `max_iter` is reached without convergence.
* **Logistic gradient corrected** for labels in {-1, +1} (ported from
  orthopen v1.1.0): the gradient previously used the {0, 1} cross-entropy
  form, which is wrong for `y = -1`.
* **Logistic loss made overflow-safe** via the stable softplus identity
  `max(-z,0) + log1p(exp(-|z|))` and exponent clipping in the gradient.

## Infrastructure

* Package scaffolding: LICENSE (GPL-3), `testthat` runner,
  `inst/CITATION`, GitHub Actions CI.
* Selective NAMESPACE exports.

## General-purpose regression & classification support

The solver already supported regression (`logistic = FALSE`,
`survival = FALSE`) and classification (`logistic = TRUE`); these are now
first-class end-to-end with matching evaluation, tuning, and simulation
scaffolding (previously survival-only):

* **Non-survival metrics**: `rmse_mtl()`, `r2_mtl()` (regression) and
  `accuracy_mtl()`, `auc_mtl()` (classification), complementing the
  survival `cindex_mtl()` (unchanged).
* **Mode-aware cross-validation**: `cv_orthoMTL()` gains `logistic` and
  `metric` arguments. The scoring metric now defaults by mode — `cindex`
  for survival, `auc` for logistic, `rmse` otherwise — and selection
  honours each metric's optimisation direction.
* **`predict()` `type` argument**: `"link"` (default, unchanged),
  `"response"` (sigmoid probabilities for logistic fits), and `"class"`
  (predicted {-1, +1} labels for logistic fits).
* **Simulation modes**: `simulate_mtl(mode = ...)` now generates
  `"regression"` and `"classification"` responses in addition to
  `"survival"` (the default).

## Solver

* **Gradient-step schedule exposed** (`schedule` argument to `orthoMTL()`).
  The previously hardcoded `sqrt(i)` decay is now `schedule = "sqrt"` (the
  default, reproducing prior results exactly); `"log"`, `"const"`, and
  `"linear"` are also available. An A/B study
  (`validation/ab_s02_gradient_schedule.R`) found `"log"`/`"const"` reach the
  same optimum ~12--17x faster than `"sqrt"`, while `"linear"` can stall.
  Changing the schedule changes the optimisation path and the exact
  coefficients, so the default is unchanged. `cv_orthoMTL()` and
  `bootstrap_orthoMTL()` gained a matching `schedule` argument (passed to every
  fit), so grid search and bootstrap can use the faster schedules too.

## Behaviour change

* `cv_orthoMTL(survival = FALSE)` previously scored every fold with the
  survival C-index regardless of the data; it now defaults to RMSE for
  plain regression (and AUC when `logistic = TRUE`). Pass `metric =
  "cindex"` to restore the old scoring.

---

# orthopen 0.0.1 (2017-01-31)

* Initial release on GitHub.
* Core solver for regression and classification with orthogonal
  column constraints and disjoint support constraints.
* Two vignettes reproducing Figures 2 and 3 from Vervier et al.
  (2014, ECML-PKDD).
