#' Plot a crease pattern
#'
#' Colour and line type identify mountain and valley creases. Boundaries
#' enclose the sheet and unassigned edges appear as dotted lines.
#' @param pattern A `crease_pattern`.
#' @return A `ggplot` object.
#' @family plotting
#' @examples
#' plot_crease(miura_ori(3, 3))
#' @export
plot_crease <- function(pattern) {
  .check_pattern(pattern)
  edges <- pattern$creases
  labels <- c(B = "Boundary", M = "Mountain", V = "Valley", U = "Unassigned")
  seg <- data.frame(
    x = pattern$vertices[edges$from, 1], y = pattern$vertices[edges$from, 2],
    xend = pattern$vertices[edges$to, 1], yend = pattern$vertices[edges$to, 2],
    assignment = edges$assignment
  )
  ggplot2::ggplot(seg) +
    ggplot2::geom_segment(
      ggplot2::aes(
        x = .data$x, y = .data$y, xend = .data$xend,
        yend = .data$yend, colour = .data$assignment,
        linetype = .data$assignment
      ),
      linewidth = 0.75
    ) +
    ggplot2::scale_colour_manual(
      values = c(M = "#1565C0", V = "#B64B09", B = "#223548", U = "#52677D"),
      labels = labels
    ) +
    ggplot2::scale_linetype_manual(
      values = c(M = "solid", V = "dashed", B = "solid", U = "dotted"), labels = labels
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(colour = NULL, linetype = NULL, x = NULL, y = NULL) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(
      legend.position = "bottom",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA)
    )
}

#' Plot a folded manifold
#'
#' A method for [ggplot2::autoplot()]. It shows all crease segments projected
#' onto the x-z plane. Several rows can coincide in this view.
#' @param object A `fold_manifold` from [fold()].
#' @param ... Ignored.
#' @return A `ggplot` object showing the x-z profile of the fold.
#' @family plotting
#' @examples
#' ggplot2::autoplot(fold(miura_ori(3, 3), theta = 0.5))
#' @exportS3Method ggplot2::autoplot
#' @rawNamespace export(autoplot.fold_manifold)
autoplot.fold_manifold <- function(object, ...) {
  v <- object$coords
  edges <- object$pattern$creases
  d <- data.frame(
    x = v[edges$from, 1], z = v[edges$from, 3],
    xend = v[edges$to, 1], zend = v[edges$to, 3]
  )
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$z)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$xend, yend = .data$zend),
      colour = "#1565C0", linewidth = 0.65
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "x", y = "z", subtitle = sprintf("theta = %.3f", object$theta)) +
    ggplot2::theme_minimal()
}

.check_fold <- function(object) {
  if (!inherits(object, "fold_manifold")) {
    .abort("`object` must be a fold_manifold from fold().")
  }
}

.facet_light <- function(object, faces) {
  v <- object$coords
  # The light source is fixed in world coordinates. Unit side vectors
  # avoid taking cross products of very large material coordinates.
  side <- function(j, len) {
    (v[faces[, j], , drop = FALSE] -
       v[faces[, 1], , drop = FALSE]) / len
  }
  p <- object$pattern$params
  a <- side(2, p$a)
  b <- side(ncol(faces), p$b)
  normal <- a[, c(2, 3, 1), drop = FALSE] * b[, c(3, 1, 2), drop = FALSE] -
    a[, c(3, 1, 2), drop = FALSE] * b[, c(2, 3, 1), drop = FALSE]
  light <- as.vector(normal %*% c(-0.57, -0.42, 0.70)) / sqrt(rowSums(normal^2))
  pmax(-1, pmin(1, light))
}

#' Inspect the folded facets in three dimensions
#'
#' `plot_fold()` draws an orthographic illustration, with facets shaded by
#' orientation. Triangles are ordered by depth. Occlusion is
#' approximate for steep folds. `plot_fold_3d()` uses the optional package
#' 'plotly' for a rotatable mesh with equal axis units. Both views use the
#' original facet indices. Neither detects collisions.
#'
#' @inheritParams autoplot.fold_manifold
#' @return A `ggplot` for `plot_fold()` or a 'plotly' HTML widget for `plot_fold_3d()`.
#' @family plotting
#' @examples
#' sheet <- fold(miura_ori(4, 6), theta = 0.7)
#' plot_fold(sheet)
#' if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
#'   plot_fold_3d(sheet)
#' }
#' @export
plot_fold <- function(object) {
  .check_fold(object)
  faces <- do.call(rbind, rev(object$pattern$facets))
  v <- object$coords
  angle <- pi / 10
  elevation <- pi / 4
  distance <- (v[, 2] * cos(angle) - v[, 1] * sin(angle)) * cos(elevation) -
    v[, 3] * sin(elevation)
  if (ncol(faces) == 3L) {
    order_far <- order(rowMeans(matrix(distance[faces], nrow(faces))), decreasing = TRUE)
    faces <- faces[order_far, , drop = FALSE]
  }
  light <- .facet_light(object, faces)
  u <- v[as.vector(t(faces)), , drop = FALSE]
  depth <- u[, 2] * cos(angle) - u[, 1] * sin(angle)
  panels <- data.frame(
    x = u[, 1] * cos(angle) + u[, 2] * sin(angle),
    y = depth * sin(elevation) + u[, 3] * cos(elevation),
    facet = rep(seq_len(nrow(faces)), each = ncol(faces)),
    shade = rep(light, each = ncol(faces))
  )
  ggplot2::ggplot(panels, ggplot2::aes(
    x = .data$x, y = .data$y,
    group = .data$facet, fill = .data$shade
  )) +
    ggplot2::geom_polygon(colour = "#153957", linewidth = 0.38, linejoin = "round") +
    ggplot2::scale_fill_gradientn(
      colours = c("#103454", "#1565A8", "#50ADE0", "#CEF1FF"),
      limits = c(-1, 1), guide = "none"
    ) +
    ggplot2::coord_equal() +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

#' @rdname plot_fold
#' @export
plot_fold_3d <- function(object) {
  .check_fold(object)
  if (!requireNamespace("plotly", quietly = TRUE)) {
    .abort("Install 'plotly' to use plot_fold_3d().")
  }
  v <- object$coords
  faces <- do.call(rbind, object$pattern$facets)
  triangles <- faces
  if (ncol(faces) == 4L) triangles <- rbind(faces[, 1:3], faces[, c(1, 3, 4)])
  triangles <- triangles - 1L
  edges <- object$pattern$creases
  lines <- v[as.vector(rbind(edges$from, edges$to, NA_integer_)), , drop = FALSE]
  # Keep the longest axis bounded as the height approaches zero.
  # Padding is common to all axes and preserves equal physical units.
  span <- apply(v, 2, function(x) diff(range(x)))
  pad <- max(span) * 0.045
  axes <- lapply(seq_len(3L), function(j) {
    list(range = range(v[, j]) + c(-pad, pad), nticks = 4, title = colnames(v)[j])
  })
  ratio <- as.list(1.45 * (span + 2 * pad) / (max(span) + 2 * pad))
  light <- .facet_light(object, faces)
  shades <- c("#103454", "#1565A8", "#50ADE0", "#CEF1FF")
  face_colour <- shades[cut(light, c(-Inf, -0.3, 0.2, 0.65, Inf), labels = FALSE)]
  mesh <- plotly::plot_ly(
    x = v[, 1], y = v[, 2], z = v[, 3], type = "mesh3d",
    i = triangles[, 1], j = triangles[, 2], k = triangles[, 3],
    facecolor = rep(face_colour, ncol(faces) - 2L), flatshading = TRUE, hoverinfo = "x+y+z",
    lighting = list(ambient = 0.86, diffuse = 0.22, specular = 0.03),
    lightposition = list(x = -100, y = -200, z = 300)
  )
  mesh <- plotly::add_trace(
    mesh,
    inherit = FALSE, type = "scatter3d", mode = "lines",
    x = lines[, 1], y = lines[, 2], z = lines[, 3],
    line = list(color = "#153957", width = 3), hoverinfo = "skip"
  )
  plotly::layout(mesh,
    showlegend = FALSE, margin = list(l = 0, r = 0, b = 0, t = 0),
    scene = list(
      aspectmode = "manual", aspectratio = ratio,
      xaxis = axes[[1]], yaxis = axes[[2]], zaxis = axes[[3]],
      camera = list(eye = list(x = 0.8, y = -1.6, z = 1.15))
    )
  )
}
