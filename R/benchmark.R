#' Score an embedding against its material coordinates
#'
#' Calculate one aligned reconstruction error and all three neighbourhood
#' scores. Rows must be in the same order. The reference neighbourhoods
#' come from `truth`. Passing the folded observations as the reference would
#' answer a different question.
#'
#' For each row, let `r` be the rank of an embedded neighbour in the
#' reference space, excluding self. Trustworthiness subtracts the sum of
#' `max(r - k, 0)` over all directed embedded neighbour edges, divided by
#' `n * k * (2 * n - 3 * k - 1) / 2`, from one. Continuity reverses the two
#' spaces. Overlap is the fraction of edges shared. Equal distances are
#' resolved by row order. All three use a single pass through the rows,
#' with linear working space at fixed dimension and quadratic distance work.
#' See [reconstruction_error()] for the alignment and units.
#'
#' @inheritParams reconstruction_error
#' @param k Positive integer smaller than half the sample size.
#' @return One-row data frame with `rmse` (lower is better), `trustworthiness`,
#'   `continuity` and `knn_preservation` (higher is better, from zero to one).
#' @references Venna and Kaski (2007),
#'   [A retrieval view of dimension reduction](https://proceedings.mlr.press/v2/venna07a.html).
#' @family evaluation
#' @examples
#' s <- sample_manifold(miura_ori(), 0.7, 60, seed = 1)
#' score_embedding(stats::prcomp(s$X)$x[, 1:2], s$truth, k = 5)
#' @export
score_embedding <- function(embedding, truth, k = 10) {
  error <- reconstruction_error(embedding, truth)
  scores <- .neighbour_scores(truth, embedding, k)
  data.frame(rmse = error, as.list(scores))
}

#' Compare embeddings across a paired fold sweep
#'
#' Draw one material sample. At every fold, give the embedding function
#' only the observed three-dimensional matrix and score its output against
#' the same flat coordinates. Material perturbations, outlier rows and
#' ambient displacements are held fixed across the sweep. The default is
#' a linear baseline using the first two principal components.
#'
#' @inheritParams sample_manifold
#' @inheritParams score_embedding
#' @param grid Numeric vector of normalised fold parameters in `[0, 1]`.
#'   Order and repeats are preserved. Prefer values below one for benchmarks.
#' @param embed Function of one `n x 3` matrix, returning a finite numeric
#'   `n x 2` matrix in the same row order. `NULL` uses [stats::prcomp()].
#'   One random stream covers sampling followed by successive function calls.
#'   A supplied seed restores the caller's stream even if a call fails.
#' @return Data frame with `theta`, `n`, `k` and the columns from
#'   [score_embedding()], one row per supplied fold.
#' @family evaluation
#' @examples
#' p <- miura_ori(3, 4)
#' benchmark_folds(p, c(0, 0.5, 0.9), n = 60, k = 5, seed = 42)
#' benchmark_folds(p, c(0, 0.5, 0.9),
#'   n = 60, k = 5, seed = 42,
#'   embed = function(x) x[, 1:2]
#' )
#' @export
benchmark_folds <- function(pattern, grid = c(0, 0.3, 0.6, 0.9),
                            n = 200, k = 10, seed = NULL, embed = NULL,
                            noise = list(type = "none", sd = 0)) {
  .check_parameters(grid)
  .check_count(n, "n")
  .check_k(n, k)
  if (is.null(embed)) {
    embed <- function(x) stats::prcomp(x)$x[, 1:2, drop = FALSE]
  }
  if (!is.function(embed)) .abort("`embed` must be a function or NULL.")
  if (!is.null(seed)) .local_seed(seed)
  design <- .draw_sample(pattern, n, noise)
  results <- lapply(unname(grid), function(theta) {
    tryCatch(
      {
        x <- .observe(pattern, design, theta)
        data.frame(theta = theta, n = n, k = k, score_embedding(embed(x), design$truth, k))
      },
      error = function(e) {
        cli::cli_abort("Benchmark failed at theta = {theta}.",
                       class = "foldbench_benchmark_error", parent = e, call = NULL)
      }
    )
  })
  do.call(rbind, results)
}
