#' Construct a Miura-ori crease pattern
#'
#' A finite parallelogram sheet with free boundaries. Both `a` and `b` are
#' facet side lengths. Facets are wound counter-clockwise in the flat plane.
#' Mountain/valley labels describe the positive folding branch used by [fold()].
#' Boundary edges carry `"B"` and do not fold.
#'
#' @param n_rows,n_cols Positive integer numbers of cells.
#' @param a,b Positive facet side lengths.
#' @param alpha Acute facet angle, in radians, strictly between 0 and `pi/2`.
#' @return A `crease_pattern` with `vertices` (two columns), `facets` (ordered
#'   vertex indices), `creases` (`from`, `to`, `assignment`), `grid` and `params`.
#' @family pattern constructors
#' @examples
#' p <- miura_ori(3, 4)
#' table(p$creases$assignment)
#' @export
miura_ori <- function(n_rows = 4, n_cols = 4, a = 1, b = 1, alpha = pi / 3) {
  .check_grid(n_rows, n_cols, a, b)
  if (!.scalar(alpha) || alpha <= 0 || alpha >= pi / 2) {
    .abort("`alpha` must be a finite number strictly between 0 and pi/2.")
  }
  a <- as.double(a)
  b <- as.double(b)
  # Reject a sheet whose stagger loses an entire side in double precision.
  offset <- b * cos(alpha)
  if (b * sin(alpha) == 0 || offset + a == offset) {
    .abort("Facet dimensions exceed the representable range. Rescale the sides.")
  }
  grid <- expand.grid(row = seq_len(n_rows + 1L), col = seq_len(n_cols + 1L))
  i <- grid$col - 1L
  j <- grid$row - 1L
  vertices <- cbind(x = i * a + (j %% 2L) * b * cos(alpha), y = j * b * sin(alpha))
  .check_coordinates(vertices)
  # Facets and horizontal creases are row-major. Vertical creases and
  # vertices are column-major. Retain the original public ordering.
  stride <- n_rows + 1L
  row <- rep(seq_len(stride), each = n_cols)
  col <- rep(seq_len(n_cols), stride)
  start <- (col - 1L) * stride + row
  cells <- start[row <= n_rows]
  facets <- lapply(cells, function(i) c(i, i + stride, i + stride + 1L, i + 1L))
  horizontal <- ifelse(row == 1L | row == stride, "B",
    ifelse((row + col) %% 2L == 0L, "M", "V")
  )
  vertical <- which(grid$row <= n_rows)
  j <- grid$col[vertical]
  labels <- ifelse(j == 1L | j == n_cols + 1L, "B",
    ifelse(j %% 2L == 0L, "M", "V")
  )
  creases <- data.frame(
    from = c(start, vertical), to = c(start + stride, vertical + 1L),
    assignment = c(horizontal, labels)
  )
  structure(
    list(
      vertices = vertices, facets = facets, creases = creases,
      grid = grid, family = "miura",
      params = list(n_rows = n_rows, n_cols = n_cols, a = a, b = b, alpha = alpha)
    ),
    class = "crease_pattern"
  )
}

#' Construct an open Yoshimura diamond pattern
#'
#' Each row is shifted by half a pitch relative to its neighbours.
#' `a` is the horizontal pitch and `b` is the height between rows.
#' Set `b = a * sqrt(3) / 2` for equilateral triangles. On the open
#' branch of [fold()], horizontal interior creases are valleys and
#' oblique interior creases are mountains.
#'
#' @inheritParams miura_ori
#' @return A `crease_pattern`, with triangular facets.
#' @family pattern constructors
#' @examples
#' plot_crease(yoshimura(3, 4))
#' @export
yoshimura <- function(n_rows = 4, n_cols = 4, a = 1, b = 1) {
  .check_grid(n_rows, n_cols, a, b)
  a <- as.double(a)
  b <- as.double(b)
  .check_diamond(a, b)
  grid <- expand.grid(row = seq_len(n_rows + 1L), col = seq_len(n_cols + 1L))
  vertices <- cbind(
    x = (grid$col - 1L) * a + ((grid$row - 1L) %% 2L) * a / 2,
    y = (grid$row - 1L) * b
  )
  idx <- function(row, col) (col - 1L) * (n_rows + 1L) + row
  .check_coordinates(vertices)
  facets <- vector("list", 2L * n_rows * n_cols)
  k <- 0L
  for (row in seq_len(n_rows)) {
    for (col in seq_len(n_cols)) {
      q <- c(idx(row, col), idx(row, col + 1L), idx(row + 1L, col + 1L), idx(row + 1L, col))
      triangles <- if (row %% 2L == 1L) {
        list(q[c(1, 2, 4)], q[c(2, 3, 4)])
      } else {
        list(q[c(1, 2, 3)], q[c(1, 3, 4)])
      }
      facets[k + 1:2] <- triangles
      k <- k + 2L
    }
  }
  creases <- .triangle_creases(vertices, facets)
  structure(
    list(
      vertices = vertices, facets = facets, creases = creases,
      grid = grid, family = "yoshimura",
      params = list(n_rows = n_rows, n_cols = n_cols, a = a, b = b)
    ),
    class = "crease_pattern"
  )
}

#' Construct an open waterbomb tessellation
#'
#' Corner rows alternate with shorter rows of cell centres. The default
#' square cell has 45, 90, 45, 45, 90 and 45 degree sectors at each
#' interior vertex. Unequal pitches give a rectangular extension.
#' [fold()] selects a symmetric open branch shared with [yoshimura()].
#' It does not model a closed tube or a spherical waterbomb.
#'
#' @param n_rows,n_cols Positive integer cell counts. At least two columns
#'   are required to connect adjacent half-rows along an edge.
#' @param a,b Positive horizontal and vertical cell pitches. The layer
#'   height is `b / 2`.
#' @return A `crease_pattern` with triangular facets and a one-based
#'   `grid` whose cell centres have half-integer indices.
#' @family pattern constructors
#' @examples
#' p <- waterbomb(5, 5)
#' plot_crease(p)
#' plot_fold(fold(p, 0.7))
#' @export
waterbomb <- function(n_rows = 4, n_cols = 4, a = 1, b = a) {
  .check_grid(n_rows, n_cols, a, b)
  if (n_cols < 2) .abort("Waterbomb requires at least two columns.")
  if ((n_rows + 1) * (n_cols + 1) + n_rows * n_cols > 1e6) {
    .abort("Pattern exceeds the supported limit of one million vertices.")
  }
  a <- as.double(a)
  b <- as.double(b)
  .check_diamond(a, b / 2)
  mesh <- .waterbomb_mesh(as.integer(n_cols), as.integer(n_rows), a, b)
  .check_coordinates(mesh$vertices)
  mesh$creases <- .triangle_creases(mesh$vertices, mesh$facets)
  mesh$family <- "waterbomb"
  mesh$params <- list(n_rows = n_rows, n_cols = n_cols, a = a, b = b)
  structure(mesh, class = "crease_pattern")
}

#' @export
print.crease_pattern <- function(x, ...) {
  cat("<crease_pattern>", x$family, "\n")
  cat("  vertices:", nrow(x$vertices), " facets:", length(x$facets), "\n")
  print(table(x$creases$assignment))
  invisible(x)
}
