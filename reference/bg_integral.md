# Integral of each event's isotropic Gaussian kernel over the study region

For every event, its background kernel (an isotropic Gaussian centred on
the event with standard deviation `bandwidth[i]`) generally has some of
its mass falling outside the study region boundary. This computes the
fraction of that mass that falls *inside* `region`. It is used to
edge-correct the background-density kernel estimate: each event's kernel
is divided by this value in
[`background_spatial()`](https://henriquescadbylab.github.io/spHawkes/reference/background_spatial.md).

## Usage

``` r
bg_integral(
  coorx,
  coory,
  bandwidth,
  region,
  method = c("grid", "mc"),
  eps = NULL,
  n_mc = 3000,
  cap = 0.99,
  seed = NULL,
  restore_rng = TRUE
)
```

## Arguments

- coorx, coory:

  Numeric vectors of projected event coordinates.

- bandwidth:

  Numeric vector (same length), the per-event standard deviation from
  e.g.
  [`adaptive_bandwidth()`](https://henriquescadbylab.github.io/spHawkes/reference/adaptive_bandwidth.md).

- region:

  An `sf`/`sfc` polygon (already in the same projected CRS as the
  coordinates).

- method:

  `"grid"` (default; deterministic) or `"mc"` (Monte Carlo, as in
  earlier versions). See *Methods*.

- eps:

  For `method = "grid"`: pixel side, in the units of the CRS. Default
  `NULL`, meaning a tenth of the smallest bandwidth.

- n_mc:

  For `method = "mc"`: number of Monte Carlo points drawn in `region`;
  default `3000`, matching the original script. `n_mc`, `cap` and `seed`
  are ignored, with a warning, by `method = "grid"`.

- cap:

  For `method = "mc"`: values above `cap` are set to `1` (default
  `0.99`), since a fully-interior kernel should integrate to ~1 and
  larger Monte Carlo noise is expected near that ceiling.

- seed:

  For `method = "mc"`: optional random seed, making the Monte Carlo draw
  reproducible. Ignored by `method = "grid"`, which uses no random
  numbers.

- restore_rng:

  For `method = "mc"`, and only used when `seed` is supplied. If `TRUE`
  (the default), the global random-number state is put back as it was
  before the call, so the seed affects only this call. If `FALSE`, the
  call leaves the generator in the state `set.seed(seed)` and its own
  draws produce, as earlier versions of the package did – useful for
  reproducing results from scripts that relied on that.

## Value

A numeric vector (same length as `coorx`) with each event's in-region
kernel mass, in `[0, 1]` (in `(0, 1]` for events inside the region).

## Methods

`method = "grid"` (the default) is deterministic. The region is
rasterised once into square pixels of side `eps` (a pixel counts as
inside when its centre is), and for each event the Gaussian mass of
every pixel within `6 * bandwidth[i]` is computed exactly, as a product
of normal probabilities along `x` and `y`, and summed over the inside
pixels. The only error is the rasterisation of the boundary, which
shrinks with `eps`; the mass beyond 6 standard deviations (below 10^-8)
is ignored. For an event far from the boundary the value is 1 up to
rounding.

`method = "mc"` is the Monte Carlo estimate used by earlier versions:
the mean kernel density at `n_mc` points drawn uniformly in the region,
times the region's area. Unless the kernels are wide compared with the
region, few of those points fall near any one event, so the estimate is
very noisy: with the default 3000 points, a 250 m kernel and a 440 km²
region (about three points within its reach), its standard deviation
across seeds is about 0.2 per event, and values above `cap` being set to
1 makes the error one-sided. Keep it only to reproduce earlier results.

## Examples

``` r
xy <- sf::st_coordinates(sim_events)[1:5, ]
# Share of a 300 m Gaussian kernel around each event that lies in the region
bg_integral(xy[, 1], xy[, 2], bandwidth = rep(300, 5), region = sim_region)
#> [1] 0.9999993 1.0000000 1.0000000 1.0000000 1.0000000
# The Monte Carlo estimate of earlier versions
bg_integral(xy[, 1], xy[, 2], bandwidth = rep(300, 5), region = sim_region,
            method = "mc", n_mc = 500, seed = 1)
#> [1] 0.6363517 1.0000000 1.0000000 1.0000000 0.5050622
```
