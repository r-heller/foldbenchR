# From the repository root with the package dependencies, pkgload and ragg installed.
pkgload::load_all(".", quiet = TRUE)
library(ggplot2)
source("inst/examples/figures.R")
p <- miura_ori(4, 6)
results <- do.call(rbind, lapply(41:45, function(seed) {
  data.frame(seed, benchmark_folds(p, c(seq(0, 0.9, 0.1), 0.95, 0.98),
                                   n = 200, k = 10, seed = seed))
}))
save_plot <- function(plot, path, height) {
  ggsave(file.path("man/figures", path), plot, width = 9, height = height,
         units = "in", device = ragg::agg_png, dpi = 180, bg = "white")
}
save_plot(fold_gallery(p), "miura.png", 2.45)
save_plot(pca_curves(results), "benchmark.png", 3.25)
save_plot(open_gallery(), "open-sheets.png", 5.2)
