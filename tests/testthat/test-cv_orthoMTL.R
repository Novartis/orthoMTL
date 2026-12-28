# Smoke tests for cv_orthoMTL

test_that("cv_orthoMTL returns S3 class with expected structure", {
  set.seed(42)
  n <- 30; p <- 5; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("V", 1:p)
  SurvTime <- rexp(n, 0.1)
  Event <- rbinom(n, 1, 0.7)

  Y <- create_longitudinal_labels(SurvTime, Event, c(4, 6, 10))
  W <- create_indicator_matrix(Y)
  K <- create_constraint_matrix(n_tasks)
  folds <- rep(1:2, length.out = n)

  cv_res <- cv_orthoMTL(
    X.train = X, Y.train = Y, W.train = W, K = K,
    lambdas = c(1e-3), alphas = 0,
    stepsizes = c(0.1), diag_vals = c(0.5),
    survival = TRUE, disjoint = FALSE,
    folds = folds, n_cores = 1, seed = 42, verbose = FALSE
  )

  expect_s3_class(cv_res, "cv_orthoMTL")
  expect_true(is.list(cv_res$best))
  expect_true(is.data.frame(cv_res$results))
  expect_equal(length(cv_res$folds), n)
  expect_true("cv_score" %in% colnames(cv_res$results))
  expect_equal(cv_res$n_folds, 2)
})

test_that("cv_orthoMTL best has all expected fields", {
  set.seed(42)
  n <- 30; p <- 5; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)
  folds <- rep(1:2, length.out = n)

  cv_res <- cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = c(0.01), stepsizes = c(0.1), diag_vals = c(1),
    survival = FALSE, folds = folds, n_cores = 1, verbose = FALSE
  )

  expect_true(all(c("lambda", "alpha", "stepsize", "diag_val", "cv_score")
                  %in% names(cv_res$best)))
})

test_that("cv_orthoMTL searches multiple configurations", {
  set.seed(42)
  n <- 30; p <- 5; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)
  folds <- rep(1:2, length.out = n)

  cv_res <- cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = c(0.001, 0.01), stepsizes = c(0.1, 0.5),
    diag_vals = c(0.5, 1),
    survival = FALSE, folds = folds, n_cores = 1, verbose = FALSE
  )

  # 2 lambdas x 3 default alphas x 2 stepsizes x 2 diag_vals = 24
  expect_equal(cv_res$n_configs, 24)
  expect_equal(nrow(cv_res$results), 24)
  expect_equal(sort(unique(cv_res$results$alpha)), c(0, 0.5, 0.9))

  # Non-survival default metric is RMSE (lower is better), so results are
  # sorted best-first == ascending, and the best score is the minimum.
  expect_equal(cv_res$metric, "rmse")
  expect_true(all(diff(cv_res$results$cv_score) >= 0))
  expect_equal(cv_res$best$cv_score, min(cv_res$results$cv_score))
})

test_that("cv_orthoMTL generates folds with warning when not provided", {
  set.seed(42)
  n <- 20; p <- 3; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)

  expect_warning(
    cv_orthoMTL(X.train = X, Y.train = Y,
                lambdas = c(0.01), stepsizes = c(0.1), diag_vals = c(1),
                survival = FALSE, folds = NULL, n_cores = 1, verbose = FALSE),
    "not provided"
  )
})

test_that("cv_orthoMTL validates inputs", {
  expect_error(
    cv_orthoMTL(X.train = NULL, Y.train = NULL,
                lambdas = 1, stepsizes = 1, diag_vals = 1),
    "must be provided"
  )
})

test_that("print.cv_orthoMTL produces output", {
  set.seed(42)
  n <- 20; p <- 3; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)
  folds <- rep(1:2, length.out = n)

  cv_res <- cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = c(0.01), stepsizes = c(0.1), diag_vals = c(1),
    survival = FALSE, folds = folds, n_cores = 1, verbose = FALSE
  )

  expect_output(print(cv_res), "Cross-validation")
  expect_output(print(cv_res), "Best configuration")
})

test_that("cv_orthoMTL forwards max_iter, tol, stop_no_improve, and intercept (issue #18)", {
  set.seed(42)
  n <- 40; p <- 4; n_tasks <- 2
  X <- scale(matrix(rnorm(n * p), n, p))
  Y <- sweep(X %*% matrix(c(1, 0, 0, 0, 0, 1, 0, 0), p, n_tasks), 2, c(3, -2), "+")
  folds <- rep(1:2, length.out = n)

  cv_int <- cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = 1e-3, alphas = 0.5, stepsizes = 0.1, diag_vals = 1,
    survival = FALSE, schedule = "log", intercept = TRUE,
    tol = 1e-5, stop_no_improve = 50, max_iter = 5000,
    folds = folds, n_cores = 1, verbose = FALSE
  )
  cv_no_int <- cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = 1e-3, alphas = 0.5, stepsizes = 0.1, diag_vals = 1,
    survival = FALSE, schedule = "log", intercept = FALSE,
    tol = 1e-5, stop_no_improve = 50, max_iter = 5000,
    folds = folds, n_cores = 1, verbose = FALSE
  )

  expect_lt(cv_int$best$cv_score, cv_no_int$best$cv_score)

  # max_iter = 1 stops after a single step, yielding worse RMSE than max_iter = 5000
  cv_max1 <- suppressWarnings(cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = 1e-3, alphas = 0.5, stepsizes = 0.1, diag_vals = 1,
    survival = FALSE, schedule = "log", intercept = TRUE,
    tol = 1e-5, stop_no_improve = 50, max_iter = 1,
    folds = folds, n_cores = 1, verbose = FALSE
  ))
  expect_lt(cv_int$best$cv_score, cv_max1$best$cv_score)

  # tol = 10, stop_no_improve = 1 triggers immediate early stopping, yielding worse RMSE
  cv_early <- cv_orthoMTL(
    X.train = X, Y.train = Y,
    lambdas = 1e-3, alphas = 0.5, stepsizes = 0.1, diag_vals = 1,
    survival = FALSE, schedule = "log", intercept = TRUE,
    tol = 10, stop_no_improve = 1, max_iter = 5000,
    folds = folds, n_cores = 1, verbose = FALSE
  )
  expect_lt(cv_int$best$cv_score, cv_early$best$cv_score)
})
