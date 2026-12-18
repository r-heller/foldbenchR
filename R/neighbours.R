# Constant axes must not determine the scale of a non-constant chart.
# Use a power of two to preserve ties when changing floating-point units.
.prepare_coords <- function(x) {
  for (j in seq_len(ncol(x))) {
    if (all(x[, j] == x[1L, j])) x[, j] <- 0
  }
  size <- max(abs(x))
  unit <- 1
  if (size > 1e100 || (size > 0 && size < 1e-100)) {
    unit <- 2^min(1023, floor(log2(size)))
    x <- x / unit
  }
  list(x = x, unit = unit, constant = size == 0)
}

.check_k <- function(n, k, ranked = TRUE) {
  .check_count(k, "k")
  if (ranked && k >= n / 2) {
    .abort("`k` must be smaller than half the number of points for rank metrics.")
  }
  if (k >= n) .abort("`k` must be smaller than the number of points.")
}

# Each order contains all other points followed by self. Stable sorting
# breaks equal distances by row index, including coincident observations.
.neighbour_order <- function(x, i) {
  d <- numeric(nrow(x))
  for (j in seq_len(ncol(x))) d <- d + (x[, j] - x[i, j])^2
  d[i] <- Inf
  order(sqrt(d), method = "radix")
}

.neighbour_scores <- function(X, Y, k, ranked = TRUE) {
  X <- .as_matrix(X, "X")
  Y <- .as_matrix(Y, "Y")
  n <- nrow(X)
  if (nrow(Y) != n) .abort("`X` and `Y` must have the same number of rows.")
  .check_k(n, k, ranked)
  k <- unname(k)
  X <- .prepare_coords(X)$x
  Y <- .prepare_coords(Y)$x
  indices <- seq_len(n)
  near <- seq_len(k)
  rx <- ry <- integer(n)
  trust <- cont <- overlap <- 0
  for (i in indices) {
    a <- .neighbour_order(X, i)
    b <- .neighbour_order(Y, i)
    rx[a] <- indices
    intruders <- rx[b[near]] - k
    overlap <- overlap + sum(intruders <= 0)
    if (ranked) {
      ry[b] <- indices
      missing <- ry[a[near]] - k
      trust <- trust + sum(intruders[intruders > 0])
      cont <- cont + sum(missing[missing > 0])
    }
  }
  edges <- as.double(n) * k
  if (!ranked) {
    return(overlap / edges)
  }
  norm <- edges * (2 * n - 3 * k - 1)
  c(
    trustworthiness = 1 - 2 * trust / norm,
    continuity = 1 - 2 * cont / norm,
    knn_preservation = overlap / edges
  )
}
