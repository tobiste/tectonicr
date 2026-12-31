# Changelog

## tectonicr (development version)

- Proper reference added to ART in
  [`ar_test()`](https://tobiste.github.io/tectonicr/reference/ar_test.md)

## tectonicr 0.4.10.9001 *2026-11-02*

### NEW implementations

- Moore (1980) rank-weighted Rayleigh test:
  [`weighted_rayleigh_moore()`](https://tobiste.github.io/tectonicr/reference/weighted_rayleigh_moore.md),
  [`weighted_rayleigh_moore_perm()`](https://tobiste.github.io/tectonicr/reference/weighted_rayleigh_moore.md)
- Hansen & Mount (1990) / Müller et al. (2003) spatial algorithm for
  stress field:
  [`circular_smooth()`](https://tobiste.github.io/tectonicr/reference/smooth.md)
- `circular_krige` function to perform spatial interpolation of circular
  data using kriging after van den Boogaart, K.G. and Schaeben, H.
  (2002).
- Cardioid distribution functions:
  [`dcard()`](https://tobiste.github.io/tectonicr/reference/cardioid.md),
  [`pcard()`](https://tobiste.github.io/tectonicr/reference/cardioid.md),
  [`qcard()`](https://tobiste.github.io/tectonicr/reference/cardioid.md),
  and
  [`rcard()`](https://tobiste.github.io/tectonicr/reference/cardioid.md)
- Plotting oriented ellipses using
  [`ellipse_points()`](https://tobiste.github.io/tectonicr/reference/ellipse_points.md)
  and
  [`geom_ellipse2()`](https://tobiste.github.io/tectonicr/reference/geom_ellipse2.md)

### Changes

- [`stress2grid()`](https://tobiste.github.io/tectonicr/reference/idw.md)
  and
  [`stress2grid_stats()`](https://tobiste.github.io/tectonicr/reference/idw.md)
  renamed to
  [`circular_idw()`](https://tobiste.github.io/tectonicr/reference/idw.md)
  and
  [`circular_idw_stats()`](https://tobiste.github.io/tectonicr/reference/idw.md)
- [`PoR_stress2grid()`](https://tobiste.github.io/tectonicr/reference/PoR_idw.md)
  and
  [`PoR_stress2grid_stats()`](https://tobiste.github.io/tectonicr/reference/PoR_idw.md)
  renamed to
  [`PoR_circular_idw()`](https://tobiste.github.io/tectonicr/reference/PoR_idw.md)
  and
  [`PoR_circular_idw_stats()`](https://tobiste.github.io/tectonicr/reference/PoR_idw.md)

### Superseded

- `dispersion_grid()` was removed (use
  [`kernel_dispersion()`](https://tobiste.github.io/tectonicr/reference/kernel_dispersion.md)
  instead)
- `quantise_wsm_quality()` (use `parse_wm_quality()` instead)
- `distroll_circstats()`, `distroll_confidence()`,
  `distroll_dispersion()`, `distroll_dispersion_sde()`

## tectonicr 0.4.9002 *2026-11-02*

### NEW implementations

- added circular tests:
  [`hodges_ajne_test()`](https://tobiste.github.io/tectonicr/reference/hodges_ajne_test.md),
  [`rao_spacing_test()`](https://tobiste.github.io/tectonicr/reference/rao_spacing_test.md),
  [`watson_williams_test()`](https://tobiste.github.io/tectonicr/reference/watson_williams_test.md),
  [`uniform_scores_test()`](https://tobiste.github.io/tectonicr/reference/uniform_scores_test.md),
  [`equal_kappa_test()`](https://tobiste.github.io/tectonicr/reference/equal_kappa_test.md),
  and
  [`walraff_test()`](https://tobiste.github.io/tectonicr/reference/walraff_test.md),

### Breaking changes

- [`weighted_rayleigh_perm()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)
  now returns an `"htest"` object, like
  [`rayleigh_test_perm()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md).
- [`weighted_rayleigh()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)
  with `mu = NULL` now performs a weighted Rayleigh test instead of a
  V-test around the estimated mean direction, and gains an `alpha`
  argument.
- `watson_test(dist = "vonmises")` no longer returns a p-value, because
  only tabulated critical values are available. The p-value range is
  shown in the printed output and returned as `p.range`.
- Test statistics are relabelled: `U2` for
  [`watson_two_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md)
  (was `G`) and `R*` for
  [`watson_wheeler_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_wheeler_test_perm.md)
  (was `G`).
  [`rayleigh_test_perm()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md)
  now labels the mean resultant length `Rbar` (was `R`).

### Bug fixes

- [`weighted_rayleigh()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)
  used the sample size instead of the effective sample size for unequal
  weights, which made the test anti-conservative. Its decision message
  compared the statistic with the p-value.
- [`weighted_rayleigh_perm()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)
  simulated the null distribution without the weights, so it rejected
  almost always when `mu = NULL`.
- `watson_test(dist = "uniform")` ignored `axial = TRUE`.
- [`watson_two_test()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md)
  and
  [`watson_two_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md)
  are now corrected for ties, e.g. azimuths rounded to whole degrees.
  Identical samples previously gave a non-zero U².
- [`watson_two_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md)
  and
  [`watson_wheeler_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_wheeler_test_perm.md)
  did not wrap doubled axial angles because of operator precedence.
- The Wilkie (1983) p-value for the Rayleigh test used the wrong
  resultant length.
- [`watson_test()`](https://tobiste.github.io/tectonicr/reference/watson_test.md)
  no longer fails with `alpha = NULL`.

### Improvements

- Permutation and Monte Carlo tests are much faster:
  [`ar_test()`](https://tobiste.github.io/tectonicr/reference/ar_test.md),
  [`watson_two_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md),
  [`watson_wheeler_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_wheeler_test_perm.md),
  [`rayleigh_test_perm()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md),
  [`weighted_rayleigh_perm()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)
  and
  [`rao_spacing_test()`](https://tobiste.github.io/tectonicr/reference/rao_spacing_test.md)
  are vectorised and run their simulations in chunks to limit memory
  use.
- [`kuiper_test()`](https://tobiste.github.io/tectonicr/reference/kuiper_test.md)
  now returns `alpha` and `reject`, as documented.
- [`watson_two_test()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md)
  warns for combined sample sizes below 18.
- [`watson_wheeler_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_wheeler_test_perm.md)
  gives tied values their average rank, so its result is reproducible.
- Monte Carlo p-values count simulated values equal to the observed
  statistic, allowing for floating-point rounding.

### Documentation

- Corrected the interpretation of the Rayleigh test: large values of R̄
  reject uniformity, and the V-test is one-sided.
- [`rayleigh_test_perm()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md)
  and
  [`weighted_rayleigh_perm()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)
  are described as Monte Carlo tests rather than permutation tests.
- [`watson_wheeler_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_wheeler_test_perm.md)
  is described as a test of equal distributions, not equal means.

## tectonicr 0.4.9 *2026-08-28*

CRAN release: 2026-08-29

- NEW: Added additional distribution functions (Circular Uniform,
  Wrapped Normal, Wrapped Cauchy) for density estimation. The functions
  are also available for kernel density estimation and calculating the
  circular mode.
- NEW: Statistical tests: Angular Randomisation Test of Homogeneity
  ([`ar_test()`](https://tobiste.github.io/tectonicr/reference/ar_test.md)),
  Watson-Wheeler permutation test (`waton_wheeler_test_perm()`), Watson
  2-sample permutation test
  [`watson_two_test_perm()`](https://tobiste.github.io/tectonicr/reference/watson_two_sample.md),
  and permutation Rayleigh test
  ([`rayleigh_test_perm()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md).
- NEW: Kernel density estimation in circular plot can be plotted as
  filled polygon through option `fill`
- NEW: 2 example files datasets (`homing` and `striae`) added for
  testing directional data
- Many functions have been optimized and debugged using Claude.AI
  (including
  [`stress2grid()`](https://tobiste.github.io/tectonicr/reference/idw.md),
  [`rayleigh_test()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md),
  [`kuiper_test()`](https://tobiste.github.io/tectonicr/reference/kuiper_test.md)
  and
  [`watson_test()`](https://tobiste.github.io/tectonicr/reference/watson_test.md)
- North label “N” in
  [`circular_plot()`](https://tobiste.github.io/tectonicr/reference/circular_plot.md)
  (and thus in
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)) now
  a placed `text` instead of `mtext`.

## tectonicr 0.4.8 *2025-12-11*

CRAN release: 2025-12-12

- NEW:
  [`ortensor2d()`](https://tobiste.github.io/tectonicr/reference/ortensor2d.md)
  to calculate summary statistics for axial data
- NEW:
  [`data2PoR()`](https://tobiste.github.io/tectonicr/reference/data2PoR.md):
  Convenience function to add PoR coordinates and PoR azimuths to data
- NEW:
  [`geom_azimuth()`](https://tobiste.github.io/tectonicr/reference/geom_azimuth.md)
  and
  [`geom_azimuthpoint()`](https://tobiste.github.io/tectonicr/reference/geom_azimuthpoint.md):
  convenience functions to plot directions as bars in ggplot2
- NEW:
  [`weighting()`](https://tobiste.github.io/tectonicr/reference/weighting.md)
  convenience function to assign weightings for angles based on optional
  algorithms
- “N” in rose diagram now in bold
- stacked dot and density function in rose plots are visualized in
  expended plotting windows
- Deviation is now positive for counterclockwise deviation of observed
  azimuth wrt. predicted azimuth
- [`est.kappa()`](https://tobiste.github.io/tectonicr/reference/estimate-kappa.md)
  now uses approximation (as precise as original but faster). Original
  algorithm now in
  [`est.kappa.MLE()`](https://tobiste.github.io/tectonicr/reference/estimate-kappa.md)
- minor bug fix in
  [`relative_rotation()`](https://tobiste.github.io/tectonicr/reference/relative_rotation.md)
- safe condition checks with `isTRUE` or `isFALSE`

## tectonicr 0.4.7 *2025-05-22*

CRAN release: 2025-05-22

- NEW: compatibility for World Stress Map Database 2025.
- [`download_WSM()`](https://tobiste.github.io/tectonicr/reference/import_WSM.md)
  has option `"version"` for the user to decide which WSM version should
  be downloaded. The most recent 2025 version is the default.
- `parse_quality()` assigns an uncertainty of 90 degrees to X-ranked
  stress data in the 2025 WSM version.
- NEW: calculate shortest distance to plate boundary (which is not
  always the best choice! see function description for details.)
- major bug fix in
  [`est.kappa()`](https://tobiste.github.io/tectonicr/reference/estimate-kappa.md):
  converts to directional data by doubling the angles
- calculating circular mode in
  [`circular_summary()`](https://tobiste.github.io/tectonicr/reference/circular_summary.md)
  now optional due to performance issues
- some weighting parameters in
  [`stress2grid()`](https://tobiste.github.io/tectonicr/reference/idw.md)
  have been renamed to me more alike with {gstat}
- choice of algorithm to calculate confidence interval now optional in
  [`circular_summary()`](https://tobiste.github.io/tectonicr/reference/circular_summary.md)
- minor bug fixes

## tectonicr 0.4.6 *2025-02-27*

CRAN release: 2025-03-01

- performance boost for
  [`stress2grid()`](https://tobiste.github.io/tectonicr/reference/idw.md)
  and friends

## tectonicr 0.4.5 *2025-02-26*

CRAN release: 2025-02-26

- new function
  [`distance_binned_stats()`](https://tobiste.github.io/tectonicr/reference/distance_binned_stats.md)
  to calculate summary statistics along distance intervals: The function
  supersedes `distroll_circstats()` and friends because it is faster and
  more flexible
- [`PoR_to_geographical()`](https://tobiste.github.io/tectonicr/reference/por_transformation.md)
  and
  [`geographical_to_PoR()`](https://tobiste.github.io/tectonicr/reference/por_transformation.md)
  now accept `data.frame`, `sf` or raster as input
- new
  [`PoR_azimuth()`](https://tobiste.github.io/tectonicr/reference/PoR_azi.md)
  function to transform directions in the PoR coordinate system /
  doesn’t need to be Shmax data
- bug fix in
  [`circular_distance()`](https://tobiste.github.io/tectonicr/reference/dispersion.md)
  and
  [`circular_dispersion()`](https://tobiste.github.io/tectonicr/reference/dispersion.md)
  when using `axial=FALSE`
- bug fix in
  [`dvm()`](https://tobiste.github.io/tectonicr/reference/vonmises.md)
  when using `axial=FALSE`

## tectonicr 0.4.4

CRAN release: 2024-12-11

- additional plate motion models available in `cpm_models`
- Use of {circular} package in
  [`dvm()`](https://tobiste.github.io/tectonicr/reference/vonmises.md),
  [`pvm()`](https://tobiste.github.io/tectonicr/reference/vonmises.md),
  [`qvm()`](https://tobiste.github.io/tectonicr/reference/vonmises.md)
  and
  [`rvm()`](https://tobiste.github.io/tectonicr/reference/vonmises.md)

## tectonicr 0.4.3.92

- [`PoR_distance()`](https://tobiste.github.io/tectonicr/reference/PoR_distance.md):
  function to calculate distance to PoR

## tectonicr 0.4.3

- performance upgrade on spatial interpolation
- spatial interpolation of more summary statistics
- new vignette on spatial analysis
- optional grid lines added to rose

## tectonicr 0.4.0.9001 *2024-09-12*

- bug fix in `load_wsm()`
- CI now double when axial data

## tectonicr 0.4.0 *2024-08-08*

CRAN release: 2024-08-21

- minor performance upgrade
- CRAN submission

## tectonicr 0.3.11 *2024-07-26*

- bug fixes
- minor performance upgrade
- QQ plot for circular data

## tectonicr 0.3.10 *2024-07-13*

- more statistical estimators
- jittered circular dot plot

## tectonicr 0.3.9 *2024-06-20*

- stacked dots for
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)
  diagram
- density as multiples of a von Mises distribution added for circular
  plots

## tectonicr 0.3.8 *2024-06-17*

- [`superimposed_shmax()`](https://tobiste.github.io/tectonicr/reference/superimposed_shmax.md)
  and
  [`superimposed_shmax_PB()`](https://tobiste.github.io/tectonicr/reference/superimposed_shmax_PB.md)
  to model the stress orientation using multiple plate boundaries

## tectonicr 0.3.7 *2024-06-09*

- download WSM2016 data from GFZ server using
  [`download_WSM2016()`](https://tobiste.github.io/tectonicr/reference/import_WSM.md)

## tectonicr 0.3.6

- bug fixes in
  [`weighted_rayleigh()`](https://tobiste.github.io/tectonicr/reference/weighted-rayleigh-test.md)

## tectonicr 0.3.2 *2024-05-27*

CRAN release: 2024-05-27

- adjusted due to functions’ move from `spatstat.geom` to
  `spatstat.univar`

## tectonicr 0.3.0 *2024-05-14*

- weighting powers added to spatial interpolation
  [`stress2grid()`](https://tobiste.github.io/tectonicr/reference/idw.md)
- [`deviation_norm()`](https://tobiste.github.io/tectonicr/reference/deviation_norm.md)
  accepts two arguments

## tectonicr 0.2.98 *2024-04-07*

- minor fixes

## tectonicr 0.2.97 *2024-04-07*

- `dispersion_grid()` deprecated and replaced by
  [`kernel_dispersion()`](https://tobiste.github.io/tectonicr/reference/kernel_dispersion.md)
  (details in vignette E)

## tectonicr 0.2.96 *2023-10-15*

- cran update

## tectonicr 0.2.95 *2023-10-15*

CRAN release: 2023-11-02

- bug fixes in
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)
  (e.g. symmetrical fans when axial data is plotted)
- weighted rose diagram enabled
- add single line and fans to
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)
- add mean and confidence interval to
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)
- corrected typos in manual
- estimate kappa of a von Mises distribution:`est.kapp()`
- no doubling of angles when testing Watson distribution
  [`watson_test()`](https://tobiste.github.io/tectonicr/reference/watson_test.md)

## tectonicr 0.2.94 *2023-09-25*

- mean direction and spread on
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)
  diagram

## tectonicr 0.2.93 *2023-09-10*

CRAN release: 2023-09-22

- prepared for CRAN submission
- bootstrap statistics of circular dispersion
- multiple angles as input for circular dispersion and daughter
  functions
- spatial distribution of the dispersion

## tectonicr 0.2.92 *2023-05-16*

- statistical tests for circular uniformity and goodness-of-fit, e.g. 
  [`rayleigh_test()`](https://tobiste.github.io/tectonicr/reference/rayleigh-test.md)
- bug fixes

## tectonicr 0.2.8 *2023-03-01*

- estimator for the error of predictions:
  [`prd_err()`](https://tobiste.github.io/tectonicr/reference/prd_err.md)
- area-weighted
  [`rose()`](https://tobiste.github.io/tectonicr/reference/rose.md)
  diagrams

## tectonicr 0.2.7 *2023-01-25*

- optimized some functions for better performance
- bug fixes

## tectonicr 0.2.6 *2023-01-06*

- distance to plate boundary in km
- coordinate transformation using quaternions
- plot the transformed azimuth vs. distance to plate boundary
- quick plotting:
  [`quick_plot()`](https://tobiste.github.io/tectonicr/reference/quick_plot.md)

## tectonicr 0.2.5

- Calculation of rotation replaced by quaternions to boost performance
- `sp` class output for small circles, great circles and loxodromes
  deprecated
- new functions added to calculate mean/median stress direction, e.g. 
  [`circular_mean()`](https://tobiste.github.io/tectonicr/reference/circle_stats.md),
  [`circular_median()`](https://tobiste.github.io/tectonicr/reference/circle_stats.md)

## tectonicr 0.1

- new functions to rotate stress directions and data points into PoR
  coordinate system
- calculate distance of data point from plate boundaries
- Added functions to calculate relative plate motions from a set of
  absolute plate motions or different relative plate motions
