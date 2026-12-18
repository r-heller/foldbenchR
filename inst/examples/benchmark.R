library(foldbenchR)
pattern <- miura_ori(4, 6)
results <- benchmark_folds(pattern, grid = c(0, 0.3, 0.6, 0.9),
                           n = 200, k = 10, seed = 42)
if (any(!is.finite(as.matrix(results))) || results$rmse[1] >= 1e-10 ||
      results$knn_preservation[1] != 1) {
  cli::cli_abort("The flat PCA control or a finite-score check failed.")
}
print(results, row.names = FALSE)
