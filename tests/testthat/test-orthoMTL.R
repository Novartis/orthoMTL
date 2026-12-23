# Tests for the core orthoMTL solver

test_that("orthoMTL returns S3 class with expected structure", {
  set.seed(42)
  n <- 30; p <- 5; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("V", seq_len(p))
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)
  colnames(Y) <- paste0("T", seq_len(n_tasks))

  fit <- orthoMTL(X, Y, lambda = 0.01)

  expect_s3_class(fit, "orthoMTL")
  expect_true(is.matrix(fit$B))
  expect_equal(dim(fit$B), c(p, n_tasks))
  expect_identical(fit$B, fit$W)  # alias
  expect_true(is.numeric(fit$obj))
  expect_true(is.numeric(fit$imax))
  expect_true(is.logical(fit$converged))
  expect_true(is.list(fit$hyperparameters))
  expect_equal(fit$n_features, p)
  expect_equal(fit$n_tasks, n_tasks)
  expect_equal(fit$n_obs, n)
  expect_equal(fit$feature_names, colnames(X))
  expect_equal(fit$task_names, colnames(Y))
})

test_that("orthoMTL preserves row/column names on B", {
  X <- matrix(rnorm(40), 8, 5)
  colnames(X) <- paste0("f", 1:5)
  Y <- matrix(rnorm(24), 8, 3)
  colnames(Y) <- c("t1", "t2", "t3")

  fit <- orthoMTL(X, Y, lambda = 0.01)

  expect_equal(rownames(fit$B), colnames(X))
  expect_equal(colnames(fit$B), colnames(Y))
})

test_that("orthoMTL converges on simple regression problem", {
  set.seed(42)
  n <- 100; p <- 5; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  W_true <- matrix(rnorm(p * n_tasks), p, n_tasks)
  Y <- X %*% W_true + matrix(rnorm(n * n_tasks), n) * 0.01

  fit <- orthoMTL(X, Y, lambda = 1e-4, step_size = 0.1)

  expect_true(fit$converged)
  expect_true(fit$imax < 1e6)
})

test_that("orthoMTL respects logistic mode", {
  set.seed(42)
  n <- 50; p <- 5; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(sample(c(-1, 1), n * n_tasks, replace = TRUE), n, n_tasks)

  fit <- orthoMTL(X, Y, lambda = 0.01, logistic = TRUE)

  expect_s3_class(fit, "orthoMTL")
  expect_true(fit$hyperparameters$logistic)
})

test_that("logistic gradient is correct under label flip (REG-01)", {
  # The logistic loss log(1+exp(-Y*Xw)) is invariant under (Y, W) -> (-Y, -W),
  # so flipping all labels must negate the fitted coefficients. The old
  # gradient (-(Y - sigmoid(Xw)), a y in {0,1} form) breaks this symmetry.
  set.seed(7)
  n <- 60; p <- 4; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(sample(c(-1, 1), n * n_tasks, replace = TRUE), n, n_tasks)

  fit_pos <- orthoMTL(X,  Y, lambda = 0.01, logistic = TRUE)
  fit_neg <- orthoMTL(X, -Y, lambda = 0.01, logistic = TRUE)

  expect_equal(fit_neg$B, -fit_pos$B, tolerance = 1e-6)
})

test_that("logistic loss does not overflow on large scores (REG-02)", {
  # Large |Xw| made the naive log(1+exp(-Y*Xw)) overflow to Inf/NaN.
  set.seed(11)
  n <- 40; p <- 3; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p) * 100
  Y <- matrix(sample(c(-1, 1), n * n_tasks, replace = TRUE), n, n_tasks)

  fit <- orthoMTL(X, Y, lambda = 0.01, logistic = TRUE, step_size = 1)

  expect_true(is.finite(fit$obj))
  expect_false(anyNA(fit$B))
})

test_that("orthoMTL survival mode requires censored.mat", {
  X <- matrix(rnorm(20), 4, 5)
  Y <- matrix(c(1, 0, NA, 1, 1, 1, NA, 0), 4, 2)

  expect_error(
    orthoMTL(X, Y, survival = TRUE, censored.mat = NULL),
    "censoring information"
  )
})

test_that("orthoMTL survival mode runs with valid censored.mat", {
  set.seed(42)
  n <- 30; p <- 5; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  SurvTime <- rexp(n, 0.1)
  Event <- rbinom(n, 1, 0.7)

  Y <- create_longitudinal_labels(SurvTime, Event, c(4, 6, 10))
  W <- create_indicator_matrix(Y)

  fit <- orthoMTL(X, Y, lambda = 0.01, survival = TRUE, censored.mat = W)

  expect_s3_class(fit, "orthoMTL")
  expect_true(fit$hyperparameters$survival)
})

test_that("orthoMTL disjoint mode runs", {
  set.seed(42)
  n <- 50; p <- 5; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)

  fit <- orthoMTL(X, Y, lambda = 0.01, disjoint = TRUE, step_size = 5)

  expect_s3_class(fit, "orthoMTL")
  expect_true(fit$hyperparameters$disjoint)
})

test_that("orthoMTL elastic-net (alpha > 0) runs and stores alpha", {
  set.seed(42)
  n <- 50; p <- 5; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)

  fit <- orthoMTL(X, Y, lambda = 0.01, alpha = 0.5)

  expect_s3_class(fit, "orthoMTL")
  expect_equal(fit$hyperparameters$alpha, 0.5)
})

test_that("orthoMTL rejects alpha outside [0, 1]", {
  X <- matrix(rnorm(20), 4, 5)
  Y <- matrix(rnorm(8), 4, 2)
  expect_error(orthoMTL(X, Y, alpha = 1.5), "\\[0, 1\\]")
  expect_error(orthoMTL(X, Y, alpha = -0.1), "\\[0, 1\\]")
})

test_that("elastic-net mixing endpoints both produce finite fits", {
  set.seed(1)
  n <- 40; p <- 6; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)

  fit0 <- orthoMTL(X, Y, lambda = 0.01, alpha = 0)   # pure orthogonality
  fit1 <- orthoMTL(X, Y, lambda = 0.01, alpha = 1)   # pure Lasso

  expect_false(anyNA(fit0$B))
  expect_false(anyNA(fit1$B))
  expect_true(is.finite(fit0$obj))
  expect_true(is.finite(fit1$obj))
})

test_that("orthoMTL stops on invalid inputs", {
  expect_error(orthoMTL(NULL, NULL), "need to be provided")
  expect_error(orthoMTL(matrix(1, 2, 2), matrix(1, 2, 2), lambda = -1),
               "positive")
})

test_that("orthoMTL tol parameter is used", {
  set.seed(42)
  n <- 50; p <- 5; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)

  fit_strict <- orthoMTL(X, Y, lambda = 0.01, tol = 1e-8)
  fit_loose <- orthoMTL(X, Y, lambda = 0.01, tol = 1e-2)

  # Stricter tolerance should take more (or equal) iterations
  expect_true(fit_strict$imax >= fit_loose$imax)
})

test_that("orthoMTL W_0 parameter works", {
  set.seed(42)
  n <- 50; p <- 5; n_tasks <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(rnorm(n * n_tasks), n, n_tasks)

  W_0 <- matrix(0.1, p, n_tasks)
  fit <- orthoMTL(X, Y, lambda = 0.01, W_0 = W_0)

  expect_s3_class(fit, "orthoMTL")
})

test_that("logistic survival mode masks censored and NA entries in gradient (issue #18)", {
  set.seed(1)
  n <- 80; p <- 6; n_tasks <- 3
  X <- matrix(rnorm(n * p), n, p)
  Y <- matrix(sample(c(-1, 1), n * n_tasks, TRUE), n, n_tasks)
  M <- matrix(1, n, n_tasks)
  M[1:25, ] <- 0

  Y_flipped <- Y
  Y_flipped[1:25, ] <- -Y_flipped[1:25, ]

  Y_na <- Y
  Y_na[1:25, ] <- NA

  # Non-disjoint branch
  fit_orig    <- orthoMTL(X, Y,         lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = M)
  fit_flipped <- orthoMTL(X, Y_flipped, lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = M)
  fit_na      <- orthoMTL(X, Y_na,      lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = M)

  expect_equal(fit_orig$B, fit_flipped$B, tolerance = 0)
  expect_equal(fit_orig$B, fit_na$B, tolerance = 0)
  expect_false(anyNA(fit_na$B))
  expect_true(is.finite(fit_na$obj))

  # Disjoint branch (same seed -> identical random init)
  fit_d_orig    <- orthoMTL(X, Y,         lambda = 1e-2, logistic = TRUE, survival = TRUE,
                            censored.mat = M, disjoint = TRUE, seed = 7, schedule = "log",
                            max_iter = 5000)
  fit_d_flipped <- orthoMTL(X, Y_flipped, lambda = 1e-2, logistic = TRUE, survival = TRUE,
                            censored.mat = M, disjoint = TRUE, seed = 7, schedule = "log",
                            max_iter = 5000)
  fit_d_na      <- orthoMTL(X, Y_na,      lambda = 1e-2, logistic = TRUE, survival = TRUE,
                            censored.mat = M, disjoint = TRUE, seed = 7, schedule = "log",
                            max_iter = 5000)

  expect_equal(fit_d_orig$B, fit_d_flipped$B, tolerance = 0)
  expect_equal(fit_d_orig$B, fit_d_na$B, tolerance = 0)
  expect_false(anyNA(fit_d_na$B))

  # NA entries inside censored.mat are treated as masked (same as 0)
  M_na <- M
  M_na[1:25, ] <- NA
  fit_mna         <- orthoMTL(X, Y,         lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = M_na)
  fit_mna_flipped <- orthoMTL(X, Y_flipped, lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = M_na)
  expect_equal(fit_mna$B, fit_orig$B, tolerance = 0)
  expect_equal(fit_mna$B, fit_mna_flipped$B, tolerance = 0)

  # Vector or mismatched-dimension censored.mat must error
  expect_error(
    orthoMTL(X, Y, lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = c(1, 0)),
    "dimensions must match Y"
  )
  expect_error(
    orthoMTL(X, Y, lambda = 1e-2, logistic = TRUE, survival = TRUE, censored.mat = matrix(1, n, 2)),
    "dimensions must match Y"
  )
})

test_that("orthoMTL intercept = TRUE fits unpenalised per-task intercepts (issue #18)", {
  set.seed(12)
  n <- 120; p <- 5; n_tasks <- 3
  X <- scale(matrix(rnorm(n * p), n, p))
  colnames(X) <- paste0("V", seq_len(p))
  W_true <- matrix(c(1, -1, 0, 0, 0,
                     0, 1, -1, 0, 0,
                     0, 0, 1, -1, 0), p, n_tasks)
  offsets <- c(2.0, -1.5, 0.8)
  Y <- sweep(X %*% W_true, 2, offsets, "+") + matrix(rnorm(n * n_tasks, sd = 0.05), n, n_tasks)
  colnames(Y) <- c("T1", "T2", "T3")

  fit_no_int <- orthoMTL(X, Y, lambda = 1e-3, schedule = "log")
  expect_null(fit_no_int$intercept)
  expect_false(fit_no_int$hyperparameters$intercept)

  fit_int <- orthoMTL(X, Y, lambda = 1e-3, schedule = "log", intercept = TRUE)
  expect_true(fit_int$hyperparameters$intercept)
  expect_equal(length(fit_int$intercept), n_tasks)
  expect_equal(names(fit_int$intercept), colnames(Y))
  expect_equal(unname(fit_int$intercept), offsets, tolerance = 0.05)

  preds <- predict(fit_int, newdata = X)
  expect_lt(rmse_mtl(Y, preds), rmse_mtl(Y, predict(fit_no_int, newdata = X)))

  # Logistic + survival mode with intercept
  Y_bin <- ifelse(matrix(runif(n * n_tasks), n, n_tasks) < 0.85, 1, -1)
  M <- matrix(1, n, n_tasks); M[1:10, 1] <- 0
  fit_log <- orthoMTL(X, Y_bin, lambda = 1e-2, logistic = TRUE, survival = TRUE,
                      censored.mat = M, intercept = TRUE, schedule = "log")
  expect_true(all(fit_log$intercept > 0))
  expect_true(all(is.finite(predict(fit_log, newdata = X, type = "response"))))

  # Disjoint mode with intercept in both regression and logistic survival modes
  fit_reg_dj <- orthoMTL(X, Y, lambda = 1e-3, disjoint = TRUE, seed = 12,
                         schedule = "log", intercept = TRUE)
  expect_equal(length(fit_reg_dj$intercept), n_tasks)
  expect_true(all(is.finite(fit_reg_dj$intercept)))
  expect_lt(rmse_mtl(Y, predict(fit_reg_dj, newdata = X)),
            rmse_mtl(Y, predict(fit_no_int, newdata = X)))

  fit_log_dj <- orthoMTL(X, Y_bin, lambda = 1e-2, logistic = TRUE, survival = TRUE,
                         censored.mat = M, disjoint = TRUE, seed = 12,
                         schedule = "log", intercept = TRUE)
  expect_true(all(fit_log_dj$intercept > 0))
  expect_true(all(is.finite(predict(fit_log_dj, newdata = X, type = "response"))))

  expect_error(orthoMTL(X, Y, intercept = NA), "TRUE or FALSE")
})
