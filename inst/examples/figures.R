# Source after loading foldbenchR and ggplot2.
fold_gallery <- function(pattern, grid = c(0, 0.55, 0.9)) {
  views <- lapply(grid, function(theta) {
    panel <- foldbenchR::plot_fold(foldbenchR::fold(pattern, theta))
    panel$data$view <- sprintf("theta = %.2f", theta)
    panel
  })
  g <- views[[1]]
  g$data <- do.call(rbind, lapply(views, function(p) p$data))
  g$data$view <- factor(g$data$view, levels = unique(g$data$view))
  g + ggplot2::facet_wrap(~view, nrow = 1, strip.position = "bottom") +
    ggplot2::theme(
      strip.text = ggplot2::element_text(colour = "#153957", size = 12, face = "bold"),
      plot.margin = ggplot2::margin(6, 8, 12, 8)
    )
}

pca_curves <- function(results) {
  scores <- rbind(
    data.frame(results[c("seed", "theta")], metric = "Aligned RMSE", value = results$rmse),
    data.frame(results[c("seed", "theta")],
      metric = "Neighbour overlap",
      value = results$knn_preservation
    )
  )
  .data <- rlang::.data
  mapping <- ggplot2::aes(.data$theta, .data$value, colour = .data$metric)
  ggplot2::ggplot(scores, mapping) +
    ggplot2::geom_line(ggplot2::aes(group = .data$seed), linewidth = 0.45, alpha = 0.4) +
    ggplot2::stat_summary(fun = median, geom = "line", linewidth = 1.15) +
    ggplot2::stat_summary(fun = median, geom = "point", size = 1.9) +
    ggplot2::facet_wrap(~metric, scales = "free_y", nrow = 1) +
    ggplot2::scale_colour_manual(values = c("#1565C0", "#AE4507"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Fold parameter (theta)", y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank(),
      panel.spacing = grid::unit(2, "lines"),
      strip.text = ggplot2::element_text(face = "bold", colour = "#153957"),
      axis.text = ggplot2::element_text(colour = "#364B5F"),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(10, 15, 8, 10)
    )
}

open_gallery <- function() {
  sheets <- list(Yoshimura = foldbenchR::yoshimura(6, 5, b = sqrt(3) / 2),
                 Waterbomb = foldbenchR::waterbomb(5, 5))
  grid <- c(0, 0.35, 0.65)
  g <- fold_gallery(sheets[[1]], grid)
  g$data <- do.call(rbind, lapply(names(sheets), function(name) {
    data.frame(fold_gallery(sheets[[name]], grid)$data, cut = name)
  }))
  g$data$cut <- factor(g$data$cut, levels = names(sheets))
  g + ggplot2::facet_grid(cut ~ view)
}
