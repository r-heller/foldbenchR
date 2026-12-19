test_that("joint scores agree with separate calls and independent alignment", {
  a <- sample_manifold(miura_ori(), 0.83, n = 75, seed = 41)
  y <- stats::prcomp(a$X)$x[, 1:2]
  x <- a$truth
  expect_equal(score_embedding(as.data.frame(y), x, 3L), data.frame(
    rmse = reconstruction_error(y, x),
    trustworthiness = trustworthiness(x, y, 3),
    continuity = continuity(x, y, 3),
    knn_preservation = knn_preservation(x, y, 3)
  ))
  # Minimise the residual sum of squares using the singular values alone.
  u <- scale(y, scale = FALSE)
  v <- scale(x, scale = FALSE)
  ss <- sum(v^2) - sum(svd(crossprod(u, v))$d)^2 / sum(u^2)
  expect_equal(score_embedding(y, x, 3)$rmse, sqrt(ss / nrow(v)))
  expect_error(score_embedding(a$X, x, 3), "dimensions")
})

test_that("paired folds reproduce direct sampling, including paired noise", {
  pattern <- miura_ori(3, 5)
  grid <- c(0.7, 0, 0.3, 0.7)
  for (type in c("none", "ambient", "outlier", "manifold")) {
    noise <- list(type = type, sd = 0.05)
    seen <- list()
    project <- function(x) {
      seen[[length(seen) + 1L]] <<- x
      x[, 1:2]
    }
    res <- benchmark_folds(pattern, grid,
      n = 50, k = 3, seed = 19,
      embed = project, noise = noise
    )
    expect_equal(res$theta, grid)
    for (i in seq_along(grid)) {
      s <- sample_manifold(pattern, grid[i], 50, noise, seed = 19)
      expect_equal(seen[[i]], s$X)
      expect_equal(res$rmse[i], reconstruction_error(s$X[, 1:2], s$truth))
      expect_equal(res$continuity[i], continuity(s$truth, s$X[, 1:2], 3))
    }
  }
})

test_that("the PCA control is exact when flat and seeds cover stochastic callbacks", {
  p <- miura_ori()
  set.seed(2026)
  before <- .Random.seed
  flat <- benchmark_folds(p, 0, 30, 2, seed = 9)
  expect_lt(flat$rmse, 1e-12)
  expect_equal(unlist(flat[5:7], use.names = FALSE), rep(1, 3))
  random <- function(x) matrix(stats::rnorm(nrow(x) * 2), ncol = 2)
  run <- function() benchmark_folds(p, c(0, 0.9), 30, 2, seed = 42, embed = random)
  expect_identical(run(), run())
  expect_error(benchmark_folds(p, 0.4, 30, 2, seed = 7, embed = identity),
               "theta", class = "foldbench_benchmark_error")
  expect_identical(.Random.seed, before)
  expect_error(benchmark_folds(p, grid = 1.01), "grid")
  expect_error(benchmark_folds(p, embed = 1), "embed")
  expect_error(benchmark_folds(p, n = 20, k = 10), "half")
  p$family <- "unrecognised"
  expect_error(benchmark_folds(p), "Unknown folding")
})
