#' Recover flat material coordinates
#'
#' Returns the coordinates before folding. Local surface lengths and angles
#' within each facet are preserved by the supported rigid map. Euclidean
#' distances between flat points are a benchmark target; they need not be
#' shortest paths constrained to a non-convex finite sheet.
#' @param pattern A `crease_pattern` or `fold_manifold`.
#' @return An `n x 2` matrix of flat material coordinates.
#' @family folding
#' @examples
#' unfold(miura_ori(2, 2))
#' @export
unfold <- function(pattern) {
  if (inherits(pattern, "fold_manifold")) {
    return(pattern$truth)
  }
  .check_pattern(pattern)
  pattern$vertices
}

#' Rigidly fold a finite sheet
#'
#' The placements in `GEOMETRY.md` preserve every facet in an ideal
#' zero-thickness sheet. No thickness or contact mechanics are simulated.
#' @param pattern A `crease_pattern`.
#' @param theta Fraction of the selected path in `[0, 1]`. Zero is flat.
#'   One gives the collapsed Miura limit or the end of the bounded open
#'   arc for Yoshimura and waterbomb. It is not a dihedral angle.
#' @return A `fold_manifold` with `coords`, `truth`, `pattern` and `theta`.
#'   Miura adds `corrugation_angle` in radians. Triangular sheets add
#'   `half_step` (half the turn per pitch in radians) and `rise` (axial
#'   distance between successive layers).
#' @family folding
#' @examples
#' m <- fold(miura_ori(3, 3), theta = 0.5)
#' dim(m$coords)
#' @export
fold <- function(pattern, theta = 0) {
  .check_family(pattern)
  .check_theta(theta)
  p <- pattern$params
  if (pattern$family != "miura") {
    g <- .diamond_geometry(pattern, theta)
    coords <- .diamond_vertices(pattern$vertices, g)
    .check_coordinates(coords)
    return(structure(list(
      coords = coords, truth = pattern$vertices, pattern = pattern,
      theta = theta, half_step = g$beta, rise = g$rise
    ), class = "fold_manifold"))
  }
  phi <- theta * p$alpha
  i <- pattern$grid$col - 1L
  j <- pattern$grid$row - 1L
  # Evaluate sin(alpha + phi) without rounding the sum near pi.
  # Separate square roots also avoid underflow for small sector angles.
  Lx <- p$a * cos(phi)
  H <- p$a * sin(phi)
  dx <- p$b * (cos(p$alpha) / cos(phi))
  plus <- sin(p$alpha) * cos(phi) + cos(p$alpha) * sin(phi)
  Ly <- p$b * (sqrt(plus) * sqrt(sin(p$alpha - phi)) / cos(phi))
  coords <- cbind(x = i * Lx + (j %% 2L) * dx, y = j * Ly, z = (i %% 2L) * H)
  if (theta == 0) coords <- cbind(pattern$vertices, z = 0)
  .check_coordinates(coords)
  structure(list(
    coords = coords, truth = pattern$vertices, pattern = pattern,
    theta = theta, corrugation_angle = phi
  ), class = "fold_manifold")
}

# Map material points by their cell coordinates, preserving the affine facet map.
.map_flat <- function(pattern, truth, theta) {
  if (theta == 0) {
    return(cbind(truth, z = 0))
  }
  if (pattern$family != "miura") return(.map_triangles(pattern, truth, theta))
  vertices <- fold(pattern, theta)$coords
  p <- pattern$params
  h <- p$b * sin(p$alpha)
  offset <- p$b * cos(p$alpha)
  ycell <- truth[, 2] / h
  row <- pmin(pmax(floor(ycell), 0), p$n_rows - 1L)
  v <- ycell - row
  shift <- ifelse(row %% 2L == 0L, v, 1 - v) * offset
  xcell <- (truth[, 1] - shift) / p$a
  col <- pmin(pmax(floor(xcell), 0), p$n_cols - 1L)
  u <- xcell - col
  idx <- col * (p$n_rows + 1L) + row + 1L
  vertices[idx, , drop = FALSE] +
    (vertices[idx + p$n_rows + 1L, , drop = FALSE] - vertices[idx, , drop = FALSE]) * u +
    (vertices[idx + 1L, , drop = FALSE] - vertices[idx, , drop = FALSE]) * v
}

.reflect_interval <- function(x, upper) {
  z <- x %% (2 * upper)
  ifelse(z <= upper, z, 2 * upper - z)
}

#' Sample a finite folded sheet
#'
#' Selects equal-area facets uniformly and samples uniformly within each facet.
#' Coordinates are mapped through that same rigid facet map. A supplied seed
#' makes the sample reproducible; the caller's random-number state is restored
#' afterwards.
#' @param pattern A `crease_pattern`.
#' @param theta Normalised folding parameter; see [fold()].
#' @param n Positive integer number of points.
#' @param noise Named list with `type` (`"none"`, `"ambient"`, `"manifold"`,
#'   `"outlier"`) and non-negative `sd`.
#'   Omitted fields default to `"none"` and zero respectively. Ambient Gaussian noise is in 3D.
#'   Manifold noise perturbs material coordinates and reflects them at the
#'   finite sheet boundaries, then folds; it is not unbounded Gaussian noise.
#'   Outlier noise displaces 2 percent of points (at least one) at `10 * sd`.
#'   For ambient/outlier noise, `truth` records the underlying clean material
#'   coordinates, not an exact inverse of the noisy observation.
#' @param seed Optional integer seed. When `NULL`, the current random-number
#'   stream is used and advanced.
#' @return A list with `X` (`n x 3`) and `truth` (`n x 2`).
#' @family folding
#' @examples
#' sample_manifold(miura_ori(3, 3), theta = 0.5, n = 50, seed = 1)
#' @export
sample_manifold <- function(pattern, theta = 0, n = 500,
                            noise = list(type = "none", sd = 0), seed = NULL) {
  .check_theta(theta)
  if (!is.null(seed)) .local_seed(seed)
  design <- .draw_sample(pattern, n, noise)
  list(X = .observe(pattern, design, theta), truth = design$truth)
}

.draw_sample <- function(pattern, n, noise) {
  .check_family(pattern)
  .check_count(n, "n")
  noise <- .check_noise(noise)
  type <- noise$type
  sd <- noise$sd
  p <- pattern$params
  flat <- pattern$vertices
  if (pattern$family == "miura") {
    rows <- sample.int(p$n_rows, n, replace = TRUE)
    cols <- sample.int(p$n_cols, n, replace = TRUE)
    idx <- (cols - 1L) * (p$n_rows + 1L) + rows
    u <- flat[idx, , drop = FALSE] +
      (flat[idx + 1L, , drop = FALSE] - flat[idx, , drop = FALSE]) * stats::runif(n) +
      (flat[idx + p$n_rows + 1L, , drop = FALSE] - flat[idx, , drop = FALSE]) * stats::runif(n)
    h <- p$b * sin(p$alpha)
    offset <- p$b * cos(p$alpha)
    layers <- p$n_rows
  } else {
    u <- .triangle_sample(pattern, n)
    h <- .diamond_geometry(pattern, 0)$h
    offset <- p$a / 2
    layers <- p$n_rows * if (pattern$family == "waterbomb") 2 else 1
  }
  if (type == "manifold" && sd > 0) {
    u <- u + matrix(stats::rnorm(2 * n, 0, sd), nrow = n)
    u[, 2] <- .reflect_interval(u[, 2], layers * h)
    ycell <- u[, 2] / h
    row <- pmin(floor(ycell), layers - 1L)
    v <- ycell - row
    shift <- ifelse(row %% 2L == 0L, v, 1 - v) * offset
    width <- p$n_cols * p$a
    if (pattern$family == "waterbomb") width <- width - 2 * shift
    u[, 1] <- shift + .reflect_interval(u[, 1] - shift, width)
  }
  .check_coordinates(u)
  delta <- NULL
  if (type == "ambient" && sd > 0) delta <- matrix(stats::rnorm(3 * n, 0, sd), nrow = n)
  if (type == "outlier" && sd > 0) {
    k <- max(1L, round(0.02 * n))
    hit <- sample.int(n, k)
    delta <- matrix(0, n, 3L)
    delta[hit, ] <- stats::rnorm(k * 3, 0, sd * 10)
  }
  list(truth = u, delta = delta)
}

.observe <- function(pattern, design, theta) {
  x <- .map_flat(pattern, design$truth, theta)
  if (!is.null(design$delta)) x <- x + design$delta
  .check_coordinates(x)
  x
}

#' Product of folded manifolds
#'
#' Stack the ambient and material coordinates of several samples by row.
#' For `k` independently sampled sheets the product has `2k` material
#' coordinates and `3k` ambient coordinates. Reusing the same sample can
#' reduce intrinsic dimension. Rows are paired by position.
#'
#' @param ... Two or more lists as returned by [sample_manifold()], all with
#'   the same number of rows.
#' @return A list with `X` and `truth`.
#' @family folding
#' @examples
#' a <- sample_manifold(miura_ori(2, 2), pi / 8, 40, seed = 1)
#' b <- sample_manifold(miura_ori(2, 2, alpha = pi / 4), pi / 8, 40, seed = 2)
#' dim(fold_product(a, b)$X)
#' @export
fold_product <- function(...) {
  parts <- lapply(list(...), .check_sample)
  if (length(parts) < 2L) {
    .abort("`fold_product()` needs at least two manifolds.")
  }
  n <- vapply(parts, function(p) nrow(p$X), integer(1))
  if (length(unique(n)) != 1L) {
    .abort("All manifolds must have the same number of points.")
  }
  parts <- unname(parts)
  list(
    X = do.call(cbind, lapply(parts, `[[`, "X")),
    truth = do.call(cbind, lapply(parts, `[[`, "truth"))
  )
}


#' Lift a manifold into a higher ambient dimension
#'
#' Applies a random orthonormal linear map, so ambient dimension can be set
#' arbitrarily while intrinsic geometry — and therefore the ground truth — is
#' untouched.
#'
#' @param manifold A list with `X` and `truth`, as returned by
#'   [sample_manifold()] or [fold_product()].
#' @param ambient_dim Target dimension; must exceed `ncol(manifold$X)`.
#' @param seed Optional integer seed. A supplied seed makes the map
#'   reproducible and restores the caller's random-number state afterwards;
#'   when `NULL`, the current random-number stream is used and advanced.
#' @return A list with the lifted `X` and the unchanged `truth`.
#' @family folding
#' @examples
#' m <- sample_manifold(miura_ori(2, 2), pi / 8, 30, seed = 1)
#' dim(lift(m, 10, seed = 1)$X)
#' @export
lift <- function(manifold, ambient_dim, seed = NULL) {
  manifold <- .check_sample(manifold)
  .check_count(ambient_dim, "ambient_dim")
  d <- ncol(manifold$X)
  if (ambient_dim <= d) {
    .abort("`ambient_dim` must be a single number greater than ncol(X).")
  }
  if (!is.null(seed)) .local_seed(seed)
  A <- matrix(stats::rnorm(as.double(d) * ambient_dim), nrow = d)
  A <- qr.Q(qr(t(A)))[, seq_len(d), drop = FALSE] # orthonormal columns
  manifold$X <- manifold$X %*% t(A)
  .check_coordinates(manifold$X)
  manifold
}
