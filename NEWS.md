# foldbenchR 0.5.0

* Add open Yoshimura and waterbomb sheets with a bounded symmetric path.
  Interior Yoshimura creases now carry mountain and valley labels. Waterbomb
  defaults to square cells and requires at least two columns.
* Support triangular facets in sampling, reflected material noise, paired
  benchmarks, static projections and rotatable 3D views.
* Document geometry, endpoint conventions and independent checks in
  `vignette("open-sheets")`. Miura indexing and fold parameters are unchanged.

# foldbenchR 0.4.0

* Add `benchmark_folds()` for paired sweeps with fixed material points,
  repeatable noise and a user-defined embedding function. Add
  `score_embedding()` for joint reconstruction and neighbourhood scoring.
* Stream exact neighbour ranks one row at a time. Stabilise metric
  calculations at extreme coordinate scales and Miura lengths near full
  folding. Retain the original asymmetric Procrustes error in material units.
* Speed up mesh construction while retaining vertex, crease and face order.
  Allow single-row samples in products and lifts.
* Reject fractional seeds, partial noise names, unknown fields and
  non-scalar parameters. Use the full noise names in existing scripts.
* Add `plot_fold()`, an optional interactive `plot_fold_3d()` mesh,
  two executable tutorials, figure scripts and a grouped reference site.

# foldbenchR 0.3.0

* Prepare the package for CRAN: maintainer address at Ulm University, `URL`,
  `BugReports` and `Language` fields, a reference for the Miura model in the
  description, a spelling word list and `cran-comments.md`.
* Add an introductory vignette, `vignette("foldbenchR")`.
* `sample_manifold()` and `lift()` restore the caller's random-number state
  after using a supplied `seed`; results for a given seed are unchanged.
* Register `autoplot.fold_manifold()` as a method for `ggplot2::autoplot()`.
  The function remains exported and can still be called directly.
* Add an example to `waterbomb()`, and link README documents absolutely so
  they resolve outside the repository.
* Run `R CMD check` on a CRAN-like GitHub Actions matrix (macOS, Windows,
  and Ubuntu with R devel, release and oldrel-1).

# foldbenchR 0.2.0

* Revive standalone Miura benchmarks with a rigid facet map, explicit faces and
  boundary labels. Normalise theta to [0,1]; interpret Miura b as side length.
* Replace the placeholder Yoshimura mesh with triangles, limit it to flat
  inspection, and refuse the unsupported waterbomb and Yoshimura folds.
* Sample finite facets uniformly; reflect material noise at sheet boundaries.
* Reuse material samples during shortcut sweeps and describe the diagnostic's
  dependence on the sample and neighbourhood threshold.
* Correct one-neighbour metric shape handling, rank-normalisation domains,
  reconstruction validation, and product input checks.
* Add installed examples, geometry evidence, migration instructions and CI.
