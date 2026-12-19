# The signed height of the opposite vertex over an oriented facet
# distinguishes mountains from valleys without using the arc equations.
measured_bend <- function(p, v) {
  f <- do.call(rbind, p$facets)
  a <- v[f[, 2], ] - v[f[, 1], ]
  b <- v[f[, 3], ] - v[f[, 1], ]
  n <- a[, c(2, 3, 1)] * b[, c(3, 1, 2)] - a[, c(3, 1, 2)] * b[, c(2, 3, 1)]
  n <- n / sqrt(rowSums(n^2))
  vapply(seq_len(nrow(p$creases)), function(k) {
    ij <- c(p$creases$from[k], p$creases$to[k])
    h <- which(rowSums(matrix(f %in% ij, nrow(f))) == 2)
    if (length(h) == 1) return(0)
    other <- setdiff(f[h[2], ], ij)
    side <- sum(n[h[1], ] * (v[other, ] - v[ij[1], ]))
    sign(side) * acos(max(-1, min(1, sum(n[h[1], ] * n[h[2], ]))))
  }, numeric(1))
}

test_that("the open paths preserve every edge and engage every interior hinge", {
  for (p in list(waterbomb(5, 5), waterbomb(2, 3, 1.5, 0.3),
                 yoshimura(5, 6), yoshimura(2, 1, 1, 0.03), yoshimura(1, 1))) {
    e <- p$creases
    lengths_at <- function(v) {
      sqrt(rowSums((v[e$from, , drop = FALSE] - v[e$to, , drop = FALSE])^2))
    }
    signs <- unname(c(B = 0, M = -1, V = 1)[e$assignment])
    expect_equal(fold(p)$coords, cbind(p$vertices, z = 0))
    previous <- rep(0, nrow(e))
    for (theta in c(1e-8, 0.1, 0.45, 0.9, 1)) {
      m <- fold(p, theta)
      expect_gt(m$rise, 0)
      expect_lt(2 * m$half_step * max(p$vertices[, 1]) / p$params$a, 2 * pi)
      expect_equal(lengths_at(m$coords), lengths_at(p$vertices), tolerance = 1e-12)
      if (theta < 0.1) next
      bends <- measured_bend(p, m$coords)
      expect_equal(sign(bends), signs)
      expect_true(all(abs(bends[signs != 0]) > previous[signs != 0]))
      previous <- abs(bends)
    }
  }
})

test_that("square waterbomb reproduces the symmetric half-angle relation", {
  p <- waterbomb(4, 5)
  for (theta in seq(0.1, 1, by = 0.1)) {
    t <- tan(measured_bend(p, fold(p, theta)$coords) / 2)
    h <- t[p$creases$assignment == "V"]
    d <- t[p$creases$assignment == "M"]
    expect_lt(diff(range(h)), 1e-12)
    expect_lt(diff(range(d)), 1e-12)
    expect_equal(mean(h) / mean(d), -1 / sqrt(2), tolerance = 1e-11)
  }
})

test_that("triangle interpolation is affine on both orientations and the cut edges", {
  for (p in list(waterbomb(3, 5, 1.3, 0.7), yoshimura(5, 3, 1.3, 0.7))) {
    for (w in list(c(0.2, 0.7, 0.1), c(0, 0.5, 0.5), c(0.5, 0.5, 0), c(0, 1, 0))) {
      combine <- function(v) {
        t(vapply(p$facets, function(f) colSums(v[f, ] * w), numeric(ncol(v))))
      }
      for (t in c(0, 0.4, 1)) {
        actual <- foldbenchR:::.map_flat(p, combine(p$vertices), t)
        expect_equal(unname(actual), unname(combine(fold(p, t)$coords)), tolerance = 1e-12)
      }
    }
  }
})

test_that("noisy material samples stay inside the cut and benchmarks are paired", {
  for (p in list(waterbomb(3, 4), yoshimura(3, 4))) {
    expect_equal(dim(sample_manifold(p, 0.6, 1)$X), c(1, 3))
    for (type in c("manifold", "none", "outlier", "ambient")) {
      noise <- list(type = type, sd = if (type == "manifold") 20 else 0.02)
      a <- sample_manifold(p, 0, 120, noise, seed = 51)
      b <- sample_manifold(p, 1, 120, noise, seed = 51)
      expect_identical(a$truth, b$truth)
      expect_true(all(b$truth[, 2] >= 0 & b$truth[, 2] <= 3))
      layer <- b$truth[, 2] * if (p$family == "waterbomb") 2 else 1
      offset <- (1 - abs(layer %% 2 - 1)) / 2
      right <- if (p$family == "waterbomb") 4 - offset else 4 + offset
      expect_true(all(b$truth[, 1] >= offset & b$truth[, 1] <= right))
      z <- benchmark_folds(p, c(0, 1), 120, 10, 51, noise = noise)
      xy <- stats::prcomp(b$X)$x[, 1:2]
      expect_equal(z$rmse[2], reconstruction_error(xy, b$truth))
    }
  }
})

test_that("triangular plots retain the original faces and their colours", {
  skip_if_not_installed("plotly")
  for (p in list(yoshimura(), waterbomb())) {
    m <- fold(p, 0.75)
    expect_equal(nrow(plot_fold(m)$data), 3 * length(p$facets))
    mesh <- plotly::plotly_build(plot_fold_3d(m))$x$data[[1]]
    expect_equal(unname(with(mesh, cbind(i, j, k)) + 1), unname(do.call(rbind, p$facets)))
    expect_length(mesh$facecolor, length(p$facets))
  }
})
