#' Procrustes-aligned reconstruction error
#'
#' Root mean squared distance between an embedding and the known truth, after
#' removing the similarity transform (translation, rotation, reflection,
#' uniform scale). The result is expressed in the units of the material
#' coordinates. Scaling the truth changes the units of the score. The
#' transformation is fitted to every row, including outliers.
#'
#' @param embedding An `n x d` matrix produced by a dimension-reduction method.
#' @param truth An `n x d` matrix of true coordinates, from [unfold()].
#' @return A single non-negative number. Zero for an embedding that differs
#'   from the truth only by a similarity transform.
#' @family evaluation
#' @examples
#' p <- miura_ori(3, 3)
#' reconstruction_error(unfold(p), unfold(p))
#' @export
reconstruction_error <- function(embedding, truth) {
  embedding <- .as_matrix(embedding, "embedding")
  truth <- .as_matrix(truth, "truth")
  if (!identical(dim(embedding), dim(truth))) {
    .abort("`embedding` and `truth` must have matching dimensions.")
  }
  target <- .prepare_coords(truth)
  estimate <- .prepare_coords(embedding)
  if (target$constant || estimate$constant) {
    .abort("Reconstruction requires non-constant embedding and truth.")
  }
  fit <- vegan::procrustes(target$x, estimate$x, symmetric = FALSE)
  sqrt(mean(rowSums((fit$Yrot - fit$X)^2))) * target$unit
}


#' Trustworthiness of an embedding
#'
#' Penalises points that are close in the embedding but far apart in the
#' reference space. All three neighbourhood scores exclude the query
#' itself and break Euclidean distance ties by original row position.
#' Coordinates are matched by row, regardless of row names. Use material
#' coordinates as `X` when the target is recovery of the flat sheet.
#' See [score_embedding()] for the normalisation and computational cost.
#'
#' @param X Original coordinates, `n x p`.
#' @param Y Embedding, `n x d`.
#' @param k Positive integer neighbourhood size, less than half the number of
#'   points for trustworthiness and continuity, or less than the number of
#'   points for kNN preservation.
#' @return A number in `[0, 1]`; 1 is perfect.
#' @family evaluation
#' @examples
#' m <- sample_manifold(miura_ori(3, 3), pi / 8, 60, seed = 1)
#' trustworthiness(m$X, m$truth, k = 5)
#' @export
trustworthiness <- function(X, Y, k = 10) {
  .neighbour_scores(X, Y, k)[["trustworthiness"]]
}


#' Continuity of an embedding
#'
#' The dual of [trustworthiness()]: penalises points that are close in the
#' original space but pushed apart in the embedding.
#'
#' @inheritParams trustworthiness
#' @return A number in `[0, 1]`; 1 is perfect.
#' @family evaluation
#' @examples
#' m <- sample_manifold(miura_ori(3, 3), pi / 8, 60, seed = 1)
#' continuity(m$X, m$truth, k = 5)
#' @export
continuity <- function(X, Y, k = 10) {
  .neighbour_scores(X, Y, k)[["continuity"]]
}


#' k-nearest-neighbour preservation
#'
#' Mean overlap between the `k` nearest neighbours in the original space and in
#' the embedding.
#'
#' @inheritParams trustworthiness
#' @return A number in `[0, 1]`.
#' @family evaluation
#' @examples
#' m <- sample_manifold(miura_ori(3, 3), pi / 8, 60, seed = 1)
#' knn_preservation(m$X, m$truth, k = 5)
#' @export
knn_preservation <- function(X, Y, k = 10) {
  .neighbour_scores(X, Y, k, ranked = FALSE)
}


#' First folding parameter meeting a neighbourhood shortcut heuristic
#'
#' Uses one fixed material sample across the supplied parameter grid. A shortcut
#' is an ambient kNN edge whose flat Euclidean length exceeds the median of all
#' sampled pairwise flat distances. This is a sample- and k-dependent diagnostic,
#' not a theorem about failure of a dimension-reduction method. It may already
#' trigger at zero for sparse samples or large k.
#' @param pattern A Miura `crease_pattern`.
#' @param k Positive integer neighbourhood size less than `n`.
#' @param n Number of sampled material points.
#' @param grid Candidate normalised parameters in `[0, 1]`, sorted internally.
#' @param seed Optional integer seed.
#' @return First matching parameter or `NA_real_` when no grid value matches.
#' @family evaluation
#' @examples
#' short_circuit_theta(miura_ori(3, 3),
#'   k = 5, n = 60,
#'   grid = seq(0, 0.95, length.out = 5), seed = 1
#' )
#' @export
short_circuit_theta <- function(pattern, k = 10, n = 300,
                                grid = seq(0, 0.95, length.out = 25), seed = NULL) {
  .check_pattern(pattern)
  .check_count(n, "n")
  .check_count(k, "k")
  if (k >= n) .abort("`k` must be smaller than `n`.")
  .check_parameters(grid)
  material <- sample_manifold(pattern, theta = 0, n = n, seed = seed)$truth
  distances <- stats::dist(.prepare_coords(material)$x)
  threshold <- stats::median(distances)
  d_true <- as.matrix(distances)
  for (theta in sort(unique(grid))) {
    x <- .map_flat(pattern, material, theta)
    x <- .prepare_coords(x)$x
    for (i in seq_len(n)) {
      nb <- .neighbour_order(x, i)[seq_len(k)]
      if (any(d_true[i, nb] > threshold)) {
        return(theta)
      }
    }
  }
  NA_real_
}
