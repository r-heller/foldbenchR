test_that("plots retain the edges and facet geometry", {
  for (p in list(miura_ori(3, 5), yoshimura(3, 5))) {
    g <- plot_crease(p)
    expect_s3_class(g, "ggplot")
    expect_equal(nrow(ggplot2::ggplot_build(g)$data[[1]]), nrow(p$creases))
    expect_output(print(p), "vertices")
  }
  m <- fold(miura_ori(3, 5), 0.75)
  profile <- ggplot2::autoplot(m)
  expect_s3_class(profile, "ggplot")
  expect_equal(nrow(ggplot2::ggplot_build(profile)$data[[1]]), nrow(m$pattern$creases))
  g <- plot_fold(m)
  expect_equal(nrow(ggplot2::ggplot_build(g)$data[[1]]), 4 * length(m$pattern$facets))
  expect_error(plot_fold(m$pattern), "fold_manifold")
  expect_error(plot_fold_3d(m$truth), "fold_manifold")
})

test_that("the optional interactive mesh contains two triangles per facet", {
  skip_if_not_installed("plotly")
  m <- fold(miura_ori(3, 5), 0.6)
  widget <- plot_fold_3d(m)
  expect_s3_class(widget, "plotly")
  traces <- plotly::plotly_build(widget)$x$data
  expect_identical(traces[[1]]$type, "mesh3d")
  f <- do.call(rbind, m$pattern$facets)
  triangles <- with(traces[[1]], cbind(i, j, k)) + 1
  expect_equal(unname(triangles), unname(rbind(f[, 1:3], f[, c(1, 3, 4)])))
  expect_equal(as.numeric(traces[[1]]$z), unname(m$coords[, 3]))
  edge_runs <- rle(!is.na(traces[[2]]$x))
  expect_equal(edge_runs$lengths[edge_runs$values], rep(2L, nrow(m$pattern$creases)))
})

test_that("the mesh keeps equal axis units at both endpoints", {
  skip_if_not_installed("plotly")
  for (theta in c(0, 0.72, 1)) {
    m <- fold(miura_ori(4, 6), theta)
    widget <- plotly::plotly_build(plot_fold_3d(m))$x
    scene <- widget$layout$scene
    ranges <- vapply(c("xaxis", "yaxis", "zaxis"), function(axis) {
      diff(scene[[axis]]$range)
    }, numeric(1))
    ratio <- unlist(scene$aspectratio, use.names = FALSE)
    expect_true(all(ranges > 0))
    expect_equal(max(ratio), 1.45)
    expect_equal(unname(ranges / max(ranges)), ratio / max(ratio))
    expect_length(widget$data[[1]]$facecolor, 2 * length(m$pattern$facets))
  }
})
