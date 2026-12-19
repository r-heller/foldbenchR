# foldbenchR <picture class="cttir-readme-logo"><source class="cttir-logo-dark-source" media="(prefers-color-scheme: dark)" srcset="man/figures/logo-dark.png" /><img src="man/figures/logo.png" align="right" alt="foldbenchR logo" width="120" height="139" /></picture>

<!-- badges: start -->
[![R package checks](https://github.com/r-heller/foldbenchR/actions/workflows/check.yaml/badge.svg)](https://github.com/r-heller/foldbenchR/actions/workflows/check.yaml)
[![License MIT](https://img.shields.io/badge/license-MIT-1565C0.svg)](https://opensource.org/license/mit)
[![Lifecycle experimental](https://img.shields.io/badge/lifecycle-experimental-E69F00.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

How much of a folded sheet can an embedding recover? **foldbenchR** gives
each observed 3D point a known position on the flat sheet. Fit your method
to the observations, then measure how well it recovers the original
positions and neighbours.

![The same finite Miura sheet at fold parameters 0, 0.55 and 0.90. Shading follows facet orientation.](man/figures/miura.png)

## Install

Use R 4.1 or later. To build the tutorials, install **knitr** and
**rmarkdown** and make sure Pandoc is available.

```r
install.packages(c("remotes", "knitr", "rmarkdown"))
remotes::install_github("r-heller/foldbenchR", build_vignettes = TRUE)
```

For a local development checkout use `remotes::install_local(".", build_vignettes = TRUE)`.
Install **plotly** separately for the optional interactive view.

## A benchmark in three lines

```r
library(foldbenchR)
p <- miura_ori(n_rows = 4, n_cols = 6)
benchmark_folds(p, grid = c(0, 0.3, 0.6, 0.9), n = 200, k = 10, seed = 42)
```

The default baseline is principal component analysis (PCA). Each row uses
the same material points. The flat control should reconstruct to numerical
precision.

| Fold | Aligned RMSE | Trustworthiness | Continuity | Neighbour overlap |
|---:|---:|---:|---:|---:|
| 0.0 | < 0.0001 | 1.0000 | 1.0000 | 1.0000 |
| 0.3 | 0.0319 | 0.9999 | 0.9999 | 0.9845 |
| 0.6 | 0.1251 | 0.9991 | 0.9992 | 0.9275 |
| 0.9 | 0.2609 | 0.9923 | 0.9930 | 0.7695 |

At 0.9, PCA retains about 77% of the directed neighbour pairs. The
trustworthiness score stays above 0.99 because a nearby replacement incurs
only a small rank penalty. The RMSE measures the remaining positional
error in material units after fitting a similarity transformation.

![PCA across five samples. Reconstruction error increases and overlap falls as the fold tightens.](man/figures/benchmark.png)

Thin lines show seeds 41–45. The points and thick lines show the median
at each fold. These are synthetic controls for one geometry. The example
does not establish performance on other manifolds.

## Try another embedding

```r
s <- sample_manifold(p, theta = 0.7, n = 200, seed = 42)
xy <- function(x) x[, 1:2, drop = FALSE]
score_embedding(xy(s$X), s$truth, k = 10)
benchmark_folds(p, seed = 42, embed = xy)

plot_crease(p)
sheet <- fold(p, theta = 0.7)
plot_fold(sheet)
if (interactive() && requireNamespace("plotly", quietly = TRUE)) {
  plot_fold_3d(sheet)
}
```

Supply a function that takes the observed matrix and returns one pair
of coordinates per row in the same order. Keep the reference coordinates
out of model fitting. Choose `k < n/2` for joint scoring. Rank scores break
ties by row order and use linear working memory at fixed dimension.
They still compare all pairs. Start with a few hundred points.

## Bend a triangular sheet

![Yoshimura and waterbomb sheets at three stages of the open path. The rows have different outlines and triangular facets.](man/figures/open-sheets.png)

```r
y <- yoshimura(n_rows = 6, n_cols = 5, b = sqrt(3) / 2)
w <- waterbomb(5, 5)
plot_crease(w)
plot_fold(fold(y, theta = 0.6))
benchmark_folds(w, c(0, 0.5, 1), seed = 41)
```

The [worked comparison in Folding in R](https://github.com/r-heller/folding-in-r/blob/main/08-building-benchmarks.Rmd)
follows both cuts across 20 seeds. The book uses column counts first
and normalises its reconstruction error by the spread of the chart.
The package uses rows first and reports RMSE in material units.

## Tutorials

* `vignette("foldbenchR", package = "foldbenchR")` walks through the
  geometry, sampling, alignment and the four scores.
* `vignette("paired-benchmarks", package = "foldbenchR")` covers matched
  seeds, noise, neighbourhood size, product sheets and orthonormal lifts.
* `vignette("open-sheets", package = "foldbenchR")` explains the two
  triangular cuts and checks the fold with the original edge lengths.
* The installed files `system.file("examples", package = "foldbenchR")`
  include a runnable benchmark and both plotting helpers. Run
  `Rscript tools/render-figures.R` from the repository root with **pkgload**
  and **ragg** installed to reproduce the figures.

## Scope and migration

The [geometry notes](https://github.com/r-heller/foldbenchR/blob/main/GEOMETRY.md)
give the rigid-panel maps and provenance. All paths start flat.
Miura reaches collapse at `theta = 1`, so use smaller values for
Miura experiments. For Yoshimura and waterbomb, one marks the end
of an open arc with a gap between the ends. Equal fractions need
not give equal curvature. The model omits thickness and contact.
The target is flat Euclidean position. Distances can differ from
shortest paths confined to the sheet. The shortcut heuristic retains
a quadratic distance matrix and depends on the sample, grid and `k`.

Recompute version 0.1 results. Version 0.2 replaced the accordion map and
introduced normalised `theta`. The Miura parameter `b` is a side length
(old flat row height `h` corresponds to `b = h / sin(alpha)`). Vertex
ordering is preserved. Boundaries are labelled `B`. Version 0.5 assigns
`M` and `V` to the formerly unassigned interior Yoshimura creases. Version 0.4 checks seeds and noise
fields strictly. Spell out each noise type and use integer seeds.

## Citation

Use `citation("foldbenchR")` for the installed software version. For the
rigid-panel model see [Schenk and Guest (2013)](https://doi.org/10.1073/pnas.1217998110).
The angle convention is specific to this package.
