# Contributing to foldbenchR

For a numerical issue, include the smallest pattern, fold, sample size,
noise, seed and neighbourhood size that reproduce it. Report the observed
and expected values, the reference geometry and `sessionInfo()`.

Run the following checks from the package root after installing the
dependencies listed in DESCRIPTION. Use a TeX installation for the manual.

```sh
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'testthat::test_local(stop_on_failure = TRUE)'
R CMD build .
R CMD check --as-cran foldbenchR_0.4.0.tar.gz
```

For a changed folding map, test all six pairwise distances on each face,
the signs of creases and the flat and fully folded endpoints. For a metric,
include a small independently computed example and a test with tied rows.
Keep numerical fixtures separate from any claims about a method.

The site uses the **themakR** template. Install the packages in
`Config/Needs/website` and **plotly**, then run `pkgdown::build_site()`.
The interactive article stays outside the source archive. Both packaged
tutorials must build without a network connection.
