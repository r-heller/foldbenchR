.abort <- function(message) {
  cli::cli_abort("{message}", class = "foldbench_input_error", call = rlang::caller_env())
}

# Set `seed` for the rest of the calling function and restore the caller's
# random-number state when that function exits.
.local_seed <- function(seed, envir = parent.frame()) {
  if (!.scalar(seed) || abs(seed) > .Machine$integer.max || seed != trunc(seed)) {
    .abort("`seed` must be a single representable integer or NULL.")
  }
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  restore <- function() {
    if (had) {
      assign(".Random.seed", old, envir = genv)
    } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
      rm(".Random.seed", envir = genv)
    }
  }
  do.call(base::on.exit, list(as.call(list(restore)), add = TRUE), envir = envir)
  set.seed(seed)
  invisible(NULL)
}

.check_pattern <- function(x) {
  if (!inherits(x, "crease_pattern")) {
    .abort("`pattern` must be a crease_pattern from miura_ori(), yoshimura() or waterbomb().")
  }
  invisible(TRUE)
}

.scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

.check_count <- function(x, nm) {
  if (!.scalar(x) || x < 1 || x != floor(x) || x > .Machine$integer.max) {
    .abort(sprintf("`%s` must be a finite positive integer.", nm))
  }
  invisible(TRUE)
}

.check_positive <- function(x, nm) {
  if (!.scalar(x) || x <= 0) {
    .abort(sprintf("`%s` must be a single positive number.", nm))
  }
  invisible(TRUE)
}

.as_matrix <- function(x, nm, min_rows = 2L) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x) || !all(is.finite(x)) ||
        nrow(x) < min_rows || ncol(x) < 1L) {
    msg <- "`%s` must be a finite numeric matrix with at least %d rows and one column."
    .abort(sprintf(msg, nm, min_rows))
  }
  x
}

.check_grid <- function(n_rows, n_cols, a, b) {
  .check_count(n_rows, "n_rows")
  .check_count(n_cols, "n_cols")
  .check_positive(a, "a")
  .check_positive(b, "b")
  if ((n_rows + 1) * (n_cols + 1) > 1e6) {
    .abort("Pattern exceeds the supported limit of one million vertices.")
  }
}

.check_theta <- function(theta) {
  if (!.scalar(theta) || theta < 0 || theta > 1) {
    .abort("`theta` must be a normalised folding parameter in [0, 1].")
  }
}

.check_sample <- function(x) {
  if (!is.list(x)) .abort("A manifold must contain X and truth matrices.")
  x$X <- .as_matrix(x[["X"]], "X", 1L)
  x$truth <- .as_matrix(x[["truth"]], "truth", 1L)
  if (nrow(x$X) != nrow(x$truth)) .abort("X and truth must have matching rows.")
  x
}

.check_noise <- function(noise) {
  keys <- names(noise)
  bad_keys <- is.null(keys) || anyDuplicated(keys) > 0L || !all(keys %in% c("type", "sd"))
  if (!is.list(noise) || is.data.frame(noise) || (length(noise) > 0L && bad_keys)) {
    .abort("`noise` must be a named list with only type and sd.")
  }
  type <- if ("type" %in% names(noise)) noise$type else "none"
  sd <- if ("sd" %in% names(noise)) noise$sd else 0
  if (!is.character(type) || length(type) != 1L || !is.null(dim(type)) ||
        !type %in% c("none", "ambient", "manifold", "outlier")) {
    .abort("Unknown noise type. Use none, ambient, manifold or outlier.")
  }
  if (!.scalar(sd) || sd < 0 || (type == "outlier" && !is.finite(10 * sd))) {
    .abort("noise `sd` must give a finite non-negative standard deviation.")
  }
  list(type = type, sd = sd)
}

.check_parameters <- function(grid) {
  if (!is.numeric(grid) || !is.null(dim(grid)) || !length(grid) ||
        any(!is.finite(grid)) || any(grid < 0 | grid > 1)) {
    .abort("`grid` must be a vector of normalised parameters in [0, 1].")
  }
}

.check_coordinates <- function(x) {
  if (any(!is.finite(x))) {
    .abort("Coordinates exceed the numeric range. Change the length units.")
  }
  invisible(TRUE)
}

.check_family <- function(pattern) {
  .check_pattern(pattern)
  if (!isTRUE(pattern$family %in% c("miura", "yoshimura", "waterbomb"))) {
    .abort("Unknown folding family.")
  }
}
