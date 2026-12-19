# A row of nx centres spans nx - 1 horizontal edges. Leave the two
# outside half-cells open so that no vertical crease is introduced.
.waterbomb_mesh <- function(nx, ny, a, b) {
  corners <- expand.grid(col = 0:nx, row = 0:ny)
  centres <- expand.grid(col = seq_len(nx) - 0.5, row = seq_len(ny) - 0.5)
  grid <- rbind(corners, centres)
  vertices <- cbind(x = grid$col * a, y = grid$row * b)
  left <- seq_len(nx * ny)
  i <- (left - 1L) %% nx
  corner <- left + (left - 1L) %/% nx
  mid <- nrow(corners) + left
  inside <- i < nx - 1L
  m <- mid[inside]
  c0 <- corner[inside]
  triangles <- rbind(
    cbind(corner, corner + 1L, mid),
    cbind(corner + nx + 2L, corner + nx + 1L, mid),
    cbind(m, m + 1L, c0 + nx + 2L),
    cbind(m + 1L, m, c0 + 1L)
  )
  facets <- lapply(seq_len(nrow(triangles)), function(k) unname(triangles[k, ]))
  list(vertices = vertices, facets = facets, grid = grid + 1)
}

.triangle_creases <- function(vertices, facets) {
  f <- do.call(rbind, facets)
  i <- as.vector(t(f))
  j <- as.vector(t(f[, c(2, 3, 1)]))
  lo <- pmin(i, j)
  hi <- pmax(i, j)
  key <- lo + as.double(nrow(vertices)) * (hi - 1)
  first <- !duplicated(key)
  shared <- duplicated(key, fromLast = TRUE)[first]
  horizontal <- vertices[lo[first], 2] == vertices[hi[first], 2]
  data.frame(
    from = lo[first], to = hi[first],
    assignment = ifelse(shared, ifelse(horizontal, "V", "M"), "B")
  )
}

.check_diamond <- function(a, h) {
  if (a / 2 == 0 || h == 0 || h + a == a || h + a == h) {
    .abort("Triangle dimensions exceed the representable range. Rescale the pitches.")
  }
}

# Half the turning angle between successive horizontal chords. The
# three bounds keep the seam open, the rise positive and chords minor.
.diamond_geometry <- function(pattern, theta) {
  p <- pattern$params
  centres <- pattern$family == "waterbomb"
  h <- if (centres) p$b / 2 else p$b
  span <- p$n_cols + if (centres) 0 else 0.5
  beta <- theta * 0.9 * min(pi / span, 2 * atan2(h, p$a / 2), pi / 2)
  ratio <- (p$a / 2 * tan(beta / 2)) / h
  rise <- h * sqrt((1 - ratio) * (1 + ratio))
  list(a = p$a, h = h, span = span, beta = beta, rise = rise)
}

# Half-angle form of R * (cos(angle) - 1) avoids cancellation near flat.
.arc <- function(q, g) {
  if (g$beta == 0) return(cbind(x = q * g$a, z = 0))
  u <- (q - g$span / 2) * g$beta
  cbind(
    x = g$a * (g$span / 2 + sin(2 * u) / (2 * sin(g$beta))),
    z = -g$a * (sin(u) / sin(g$beta)) * sin(u)
  )
}

.diamond_vertices <- function(v, g) {
  if (g$beta == 0) return(cbind(v, z = 0))
  arc <- .arc(v[, 1] / g$a, g)
  cbind(x = arc[, 1], y = (v[, 2] / g$h) * g$rise, z = arc[, 2])
}

.triangle_sample <- function(pattern, n) {
  ids <- sample.int(length(pattern$facets), n, replace = TRUE)
  f <- do.call(rbind, pattern$facets[ids])
  s <- sqrt(stats::runif(n))
  t <- stats::runif(n)
  v <- pattern$vertices
  v[f[, 1], , drop = FALSE] * (1 - s) +
    v[f[, 2], , drop = FALSE] * (s * (1 - t)) +
    v[f[, 3], , drop = FALSE] * (s * t)
}

# v is the weight of the half-offset row. In the sheared cell (r, v)
# the diagonal r + v = 1 separates the two affine triangles. The last
# waterbomb cell has only the lower triangle in these coordinates.
.map_triangles <- function(pattern, truth, theta) {
  g <- .diamond_geometry(pattern, theta)
  t <- truth[, 2] / g$h
  v <- 1 - abs(t %% 2 - 1)
  u <- truth[, 1] / g$a - v / 2
  nx <- pattern$params$n_cols
  i <- pmin(pmax(floor(u), 0), nx - 1)
  r <- u - i
  k <- pmax(0, r + v - 1)
  if (pattern$family == "waterbomb") k[i == nx - 1] <- 0
  arc <- .arc(seq(0, nx + 0.5, by = 0.5), g)
  j <- 2 * i + 1
  pos <- arc[j, , drop = FALSE] * (1 - v - r + k) +
    arc[j + 2, , drop = FALSE] * (r - k) +
    arc[j + 1, , drop = FALSE] * (v - k) +
    arc[j + 3, , drop = FALSE] * k
  cbind(x = pos[, 1], y = t * g$rise, z = pos[, 2])
}
