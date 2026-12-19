#' Integral of each event's isotropic Gaussian kernel over the study region
#'
#' For every event, its background kernel (an isotropic Gaussian centred on
#' the event with standard deviation `bandwidth[i]`) generally has some of
#' its mass falling outside the study region boundary. This computes the
#' fraction of that mass that falls *inside* `region`. It is used to
#' edge-correct the background-density kernel estimate: each event's kernel
#' is divided by this value in [background_spatial()].
#'
#' @section Methods:
#' `method = "grid"` (the default) is deterministic. The region is
#' rasterised once into square pixels of side `eps` (a pixel counts as inside
#' when its centre is), and for each event the Gaussian mass of every pixel
#' within `6 * bandwidth[i]` is computed exactly, as a product of normal
#' probabilities along `x` and `y`, and summed over the inside pixels. The
#' only error is the rasterisation of the boundary, which shrinks with `eps`;
#' the mass beyond 6 standard deviations (below 10^-8) is ignored. For an
#' event far from the boundary the value is 1 up to rounding.
#'
#' `method = "mc"` is the Monte Carlo estimate used by earlier versions: the
#' mean kernel density at `n_mc` points drawn uniformly in the region, times
#' the region's area. Unless the kernels are wide compared with the region,
#' few of those points fall near any one event, so the estimate is very
#' noisy: with the default 3000 points, a 250 m kernel and a 440 km² region
#' (about three points within its reach), its standard deviation across
#' seeds is about 0.2 per event, and values above `cap` being set to 1 makes
#' the error one-sided. Keep it only to reproduce earlier results.
#'
#' @param coorx,coory Numeric vectors of projected event coordinates.
#' @param bandwidth Numeric vector (same length), the per-event standard
#'   deviation from e.g. [adaptive_bandwidth()].
#' @param region An `sf`/`sfc` polygon (already in the same projected CRS as
#'   the coordinates).
#' @param method `"grid"` (default; deterministic) or `"mc"` (Monte Carlo,
#'   as in earlier versions). See *Methods*.
#' @param eps For `method = "grid"`: pixel side, in the units of the CRS.
#'   Default `NULL`, meaning a tenth of the smallest bandwidth.
#' @param n_mc For `method = "mc"`: number of Monte Carlo points drawn in
#'   `region`; default `3000`, matching the original script. `n_mc`, `cap`
#'   and `seed` are ignored, with a warning, by `method = "grid"`.
#' @param cap For `method = "mc"`: values above `cap` are set to `1`
#'   (default `0.99`), since a fully-interior kernel should integrate to ~1
#'   and larger Monte Carlo noise is expected near that ceiling.
#' @param seed For `method = "mc"`: optional random seed, making the Monte
#'   Carlo draw reproducible. Ignored by `method = "grid"`, which uses no
#'   random numbers.
#' @param restore_rng For `method = "mc"`, and only used when `seed` is
#'   supplied. If `TRUE` (the default), the global random-number state is put
#'   back as it was before the call, so the seed affects only this call. If
#'   `FALSE`, the call leaves the generator in the state `set.seed(seed)` and
#'   its own draws produce, as earlier versions of the package did -- useful
#'   for reproducing results from scripts that relied on that.
#'
#' @return A numeric vector (same length as `coorx`) with each event's
#'   in-region kernel mass, in `[0, 1]` (in `(0, 1]` for events inside the
#'   region).
#' @examples
#' xy <- sf::st_coordinates(sim_events)[1:5, ]
#' # Share of a 300 m Gaussian kernel around each event that lies in the region
#' bg_integral(xy[, 1], xy[, 2], bandwidth = rep(300, 5), region = sim_region)
#' # The Monte Carlo estimate of earlier versions
#' bg_integral(xy[, 1], xy[, 2], bandwidth = rep(300, 5), region = sim_region,
#'             method = "mc", n_mc = 500, seed = 1)
#' @export
bg_integral <- function(coorx, coory, bandwidth, region,
                        method = c("grid", "mc"), eps = NULL, n_mc = 3000,
                        cap = 0.99, seed = NULL, restore_rng = TRUE) {
  n <- length(coorx)
  if (length(coory) != n || length(bandwidth) != n) {
    stop("`coorx`, `coory` and `bandwidth` must have the same length.",
         call. = FALSE)
  }
  .check_sf_polygon(region, "region")
  method <- match.arg(method)

  if (method == "grid") {
    mc_args <- c("n_mc", "cap", "seed")[c(!missing(n_mc), !missing(cap), !is.null(seed))]
    if (length(mc_args)) {
      warning("`", paste(mc_args, collapse = "`, `"), "` ", if (length(mc_args) == 1) "is" else "are",
              " used only with `method = \"mc\"` and ignored by the grid integral.",
              call. = FALSE)
    }
    if (n == 0) return(numeric(0))
    if (!is.numeric(bandwidth) || any(!is.finite(bandwidth)) ||
        any(bandwidth <= 0)) {
      stop("`bandwidth` must be positive and finite.", call. = FALSE)
    }
    if (is.null(eps)) eps <- min(bandwidth) / 10
    if (!is.numeric(eps) || length(eps) != 1 || !is.finite(eps) || eps <= 0) {
      stop("`eps` must be a single positive number.", call. = FALSE)
    }
    return(.bg_integral_grid(coorx, coory, bandwidth, region, eps))
  }

  .check_flag(restore_rng, "restore_rng")
  if (!is.null(seed)) {
    if (restore_rng) {
      old_rng <- .get_rng_state()
      on.exit(.restore_rng_state(old_rng), add = TRUE)
    }
    set.seed(seed)
  }

  w <- spatstat.geom::as.owin(region)
  pts <- spatstat.random::rpoint(n_mc, win = w)
  mc_coords <- cbind(pts$x, pts$y)
  area_w <- spatstat.geom::area.owin(w)

  gaussian_density <- function(coords, mean, sigma_diag) {
    diffs <- coords
    diffs[, 1] <- diffs[, 1] - mean[1]
    diffs[, 2] <- diffs[, 2] - mean[2]
    exp_term <- rowSums(diffs^2) / sigma_diag
    (1 / (2 * pi * sigma_diag)) * exp(-0.5 * exp_term)
  }

  out <- vapply(seq_len(n), function(i) {
    mean_i <- c(coorx[i], coory[i])
    sigma_diag <- bandwidth[i]^2
    mean(gaussian_density(mc_coords, mean = mean_i, sigma_diag = sigma_diag)) * area_w
  }, numeric(1))

  ifelse(out > cap, 1, out)
}

# Deterministic in-region Gaussian mass on a pixel mask of the region (see
# ?bg_integral, "Methods"). The kernel is separable, so the mass of pixel
# (row r, column c) is wy[r] * wx[c], with wx and wy differences of pnorm()
# at the pixel edges; the in-region mass is wy' M wx over the pixels within
# `reach` standard deviations, M being the 0/1 inside matrix.
.bg_integral_grid <- function(coorx, coory, bandwidth, region, eps,
                              reach = 6) {
  mask <- spatstat.geom::as.mask(spatstat.geom::as.owin(region), eps = eps)
  m  <- mask$m * 1                       # rows follow y, columns follow x
  xc <- mask$xcol
  yr <- mask$yrow
  hx <- mask$xstep / 2
  hy <- mask$ystep / 2

  out <- vapply(seq_along(coorx), function(i) {
    s  <- bandwidth[i]
    jx <- which(abs(xc - coorx[i]) <= reach * s + hx)
    iy <- which(abs(yr - coory[i]) <= reach * s + hy)
    if (length(jx) == 0 || length(iy) == 0) return(0)
    wx <- stats::pnorm((xc[jx] + hx - coorx[i]) / s) -
      stats::pnorm((xc[jx] - hx - coorx[i]) / s)
    wy <- stats::pnorm((yr[iy] + hy - coory[i]) / s) -
      stats::pnorm((yr[iy] - hy - coory[i]) / s)
    sum(wy * (m[iy, jx, drop = FALSE] %*% wx))
  }, numeric(1))
  pmin(out, 1)
}

#' Add the background-kernel edge-correction integral to a
#' `semihawkes_events` object
#'
#' Convenience wrapper around [bg_integral()]. Requires `x$events$bandwidth`
#' to already exist (see [add_adaptive_bandwidth()]), and additionally drops
#' any event that falls outside `x$region` after re-checking containment.
#'
#' @param x A `semihawkes_events` object with a `bandwidth` column already
#'   added.
#' @param ... Passed on to [bg_integral()] (`method`, `eps`, `n_mc`, `cap`,
#'   `seed`, `restore_rng`).
#' @return `x`, with a `bg.integral` column added to `x$events`.
#' @examples
#' ev <- prepare_events(sim_events, sim_region, date_col = "date")
#' ev <- add_adaptive_bandwidth(ev, k = 5, min_dist = 150, min_bandwidth = 300)
#' ev <- add_bg_integral(ev)
#' summary(ev$events$bg.integral)
#' @export
add_bg_integral <- function(x, ...) {
  if (!inherits(x, "semihawkes_events")) {
    stop("`x` must be a `semihawkes_events` object (see `prepare_events()`).",
         call. = FALSE)
  }
  if (is.null(x$events$bandwidth)) {
    stop("`x$events$bandwidth` is missing; call `add_adaptive_bandwidth()` first.",
         call. = FALSE)
  }
  x$events$bg.integral <- bg_integral(x$events$coorx, x$events$coory,
                                      x$events$bandwidth, x$region, ...)

  w <- spatstat.geom::as.owin(x$region)
  inside <- spatstat.geom::inside.owin(x = x$events$coorx, y = x$events$coory, w = w)
  if (any(!inside)) {
    x$events <- x$events[inside, ]
    x$n_kept <- nrow(x$events)
  }
  x
}
