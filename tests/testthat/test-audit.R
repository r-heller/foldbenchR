test_that("rigid sides survive near-complete folds near a right sector angle", {
  for (alpha in c(1e-10, pi / 2 - 1e-14)) {
    p <- miura_ori(3, 4, a = 1.3, b = 1, alpha = alpha)
    for (theta in c(1 - 1e-14, 1)) {
      v <- fold(p, theta)$coords
      expect_equal(sqrt(sum((v[2, ] - v[1, ])^2)), 1, tolerance = 1e-13)
      expect_equal(unname(v[2, 1] * v[5, 1]), 1.3 * cos(alpha), tolerance = 1e-13)
    }
  }
  expect_error(miura_ori(3, 2, a = 1e308), "range")
  expect_error(yoshimura(3, 2, b = 1e308), "range")
})

test_that("scores survive a change of units, including squared-distance overflow", {
  x <- matrix(c(0, 1, 4, 10), ncol = 1)
  y <- x[c(1, 3, 2, 4), , drop = FALSE]
  for (s in c(1e-200, 1e200)) {
    expect_equal(trustworthiness(x * s, y * s, 1), 0.5)
    expect_equal(continuity(x * s, y, 1), 0.5)
    expect_equal(knn_preservation(x, y * s, 1), 0)
    expect_equal(reconstruction_error(x, x * s) / s, 0, tolerance = 1e-13)
    expect_equal(reconstruction_error(y, x * s) / s, reconstruction_error(y, x))
  }
})

test_that("sampling rejects silent changes to simulation settings", {
  p <- miura_ori()
  for (seed in list(0.9, Inf, "1", c(1, 2), NA, 2^31)) {
    expect_error(sample_manifold(p, seed = seed), "seed")
  }
  for (noise in list(
    1, list(typo = "ambient"), list("ambient"),
    list(type = "a"), list(type = "ambient", sd = 1, sd = 4),
    list(type = NULL), list(type = "ambient", sd = NA)
  )) {
    expect_error(sample_manifold(p, noise = noise), "noise")
  }
  clean <- sample_manifold(p, n = 100, seed = 12)
  out <- sample_manifold(p, n = 100, noise = list(type = "outlier", sd = 1), seed = 12)
  expect_identical(clean$truth, out$truth)
  expect_equal(sum(rowSums(clean$X != out$X) > 0), 2)
  expect_identical(clean, sample_manifold(p, n = 100, noise = list(), seed = 12))
  expect_error(short_circuit_theta(p, grid = matrix(c(0, 1))), "grid")
})

test_that("a one-point sample can be lifted or stacked but cannot be scored", {
  m <- sample_manifold(miura_ori(1, 1), n = 1L, seed = 7)
  expect_equal(dim(lift(m, 7L, seed = 11)$X), c(1L, 7L))
  expect_equal(dim(fold_product(m, m)$truth), c(1L, 4L))
  expect_error(reconstruction_error(m$truth, m$truth), "rows")
  expect_error(lift(m, 3), "greater")
  expect_error(fold_product(m), "two")
  expect_error(fold_product(m, list(X = m$X, truth_bad = m$truth)), "truth")
  expect_error(lift(5, 5), "matrices")
})

# Independent full distance matrices and explicit neighbour sets for small cases.
reference_scores <- function(x, y, k) {
  ranks <- function(a) {
    d <- as.matrix(stats::dist(a))
    diag(d) <- Inf
    t(apply(d, 1, rank, ties.method = "first"))
  }
  a <- ranks(x)
  b <- ranks(y)
  n <- nrow(a)
  penalty <- function(r, s) {
    1 - 2 * sum(r[s <= k & r > k] - k) / (n * k * (2 * n - 3 * k - 1))
  }
  c(penalty(a, b), penalty(b, a), sum(a <= k & b <= k) / (n * k))
}

test_that("rank scores match independent sets with ties, duplicates and different dimensions", {
  set.seed(327)
  for (n in c(3, 4, 7, 10, 31)) {
    x <- matrix(sample(0:3, n * 2, replace = TRUE), n)
    y <- matrix(sample(0:3, n * 3, replace = TRUE), n)
    for (k in seq_len(floor((n - 1) / 2))) {
      expect_equal(c(
        trustworthiness(x, y, k), continuity(x, y, k),
        knn_preservation(x, y, k)
      ), reference_scores(x, y, k))
    }
    expect_equal(knn_preservation(x, y, n - 1), 1)
  }
  expect_error(continuity(x[-1, ], y, 2), "same number")
  expect_error(knn_preservation(x, y, n), "smaller")
  expect_error(short_circuit_theta(miura_ori(), k = 10, n = 10), "smaller")
})

test_that("malformed objects and matrices cannot pass as scalar inputs", {
  expect_error(fold(list()), "crease_pattern")
  expect_error(fold(miura_ori(), matrix(0.4)), "theta")
  expect_error(miura_ori(matrix(2)), "n_rows")
  expect_error(miura_ori(b = matrix(1)), "b")
  expect_error(miura_ori(alpha = matrix(1)), "alpha")
})

test_that("a complete neighbour graph can trigger the shortcut even when flat", {
  p <- miura_ori(3, 5)
  expect_equal(short_circuit_theta(p, k = 7, n = 8, grid = c(0.9, 0), seed = 41), 0)
  a <- sample_manifold(p, n = 3, seed = 1)
  b <- sample_manifold(p, n = 5, seed = 2)
  expect_error(fold_product(a, b), "same number", class = "foldbench_input_error")
  expect_error(sample_manifold(p, seed = 1.1), class = "foldbench_input_error")
})

test_that("each cell has the same affine map for interior material points", {
  p <- miura_ori(5, 6, 1.3, 0.6, alpha = 0.83)
  weights <- c(0.08, 0.12, 0.48, 0.32)
  combine <- function(vertices) {
    t(vapply(p$facets, function(ids) {
      colSums(vertices[ids, ] * weights)
    }, numeric(ncol(vertices))))
  }
  for (theta in c(0, 0.48, 0.97, 1)) {
    expected <- combine(fold(p, theta)$coords)
    mapped <- foldbenchR:::.map_flat(p, combine(p$vertices), theta)
    expect_equal(unname(mapped), unname(expected), tolerance = 1e-12)
  }
})

test_that("named neighbourhood sizes leave the output schema unchanged", {
  x <- matrix(1:10, ncol = 1)
  k <- c(size = 2L)
  expect_equal(trustworthiness(x, x, k), 1)
  expect_equal(continuity(x, x, k), 1)
  expect_identical(score_embedding(x, x, k), score_embedding(x, x, 2L))
})

test_that("a large constant offset cannot erase a non-constant axis", {
  x <- matrix(c(0, 1, 4, 10), ncol = 1)
  y <- x[c(1, 3, 2, 4), , drop = FALSE]
  expect_equal(reconstruction_error(cbind(1e200, x), cbind(1e200, x)), 0,
               tolerance = 1e-13)
  expect_equal(trustworthiness(cbind(1e200, x), cbind(1e200, y), 1), 0.5)
  expect_equal(trustworthiness(cbind(1, x * 1e-200), cbind(1, y * 1e-200), 1), 0.5)
})

test_that("a rounded-away side cannot masquerade as a valid facet", {
  expect_error(miura_ori(a = 1, b = 1e30), "range")
  expect_error(miura_ori(b = 1e-300, alpha = 1e-100), "range")
})
