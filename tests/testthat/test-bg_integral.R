test_that("bg_integral returns values in (0, 1]", {
  d <- make_synthetic_data(n = 100)
  ev <- prepare_events(d$points, d$region, "event_date")
  ev <- add_adaptive_bandwidth(ev, k = 5, min_dist = 150, min_bandwidth = 50)

  vals <- bg_integral(ev$events$coorx, ev$events$coory, ev$events$bandwidth,
                       ev$region)
  expect_length(vals, nrow(ev$events))
  expect_true(all(vals > 0 & vals <= 1))
})

test_that("bg_integral gives values near 1 for points well inside a moderate region", {
  # Region-to-kernel area ratio comparable to the original city/bandwidth
  # scale (~1000x), so the Monte Carlo estimator has enough samples near
  # the event to be stable.
  square <- sf::st_polygon(list(matrix(
    c(-1500, -1500, 1500, -1500, 1500, 1500, -1500, 1500, -1500, -1500),
    ncol = 2, byrow = TRUE
  )))
  region <- sf::st_sf(id = 1, geometry = sf::st_sfc(square, crs = 32717))
  expect_gt(bg_integral(0, 0, 100, region), 0.999)
  val <- bg_integral(0, 0, 100, region, method = "mc", n_mc = 5000, seed = 1)
  expect_gt(val, 0.85)
})

test_that("add_bg_integral requires bandwidth to already be present", {
  d <- make_synthetic_data(n = 50)
  ev <- prepare_events(d$points, d$region, "event_date")
  expect_error(add_bg_integral(ev), "bandwidth")
})

test_that("add_bg_integral adds bg.integral and keeps row count consistent", {
  d <- make_synthetic_data(n = 100)
  ev <- prepare_events(d$points, d$region, "event_date")
  ev <- add_adaptive_bandwidth(ev, k = 5, min_dist = 150, min_bandwidth = 50)
  ev <- add_bg_integral(ev)

  expect_true("bg.integral" %in% names(ev$events))
  expect_equal(ev$n_kept, nrow(ev$events))
  expect_true(all(ev$events$bg.integral > 0 & ev$events$bg.integral <= 1))
})

test_that("a seeded Monte Carlo bg_integral() is reproducible and leaves the caller's RNG state alone", {
  square <- sf::st_polygon(list(matrix(
    c(0, 0, 1000, 0, 1000, 1000, 0, 1000, 0, 0),
    ncol = 2, byrow = TRUE
  )))
  region <- sf::st_sf(id = 1, geometry = sf::st_sfc(square, crs = 32717))

  a <- bg_integral(c(100, 500), c(100, 500), c(200, 200), region,
                   method = "mc", n_mc = 500, seed = 3)
  b <- bg_integral(c(100, 500), c(100, 500), c(200, 200), region,
                   method = "mc", n_mc = 500, seed = 3)
  expect_identical(a, b)

  set.seed(42)
  expected_next <- stats::runif(3)
  set.seed(42)
  bg_integral(100, 100, 200, region, method = "mc", n_mc = 500, seed = 3)
  expect_identical(stats::runif(3), expected_next)
})

test_that("bg_integral(method = \"mc\", restore_rng = FALSE) leaves the generator in the seeded state", {
  square <- sf::st_polygon(list(matrix(
    c(0, 0, 1000, 0, 1000, 1000, 0, 1000, 0, 0),
    ncol = 2, byrow = TRUE
  )))
  region <- sf::st_sf(id = 1, geometry = sf::st_sfc(square, crs = 32717))

  set.seed(42)
  restored_next <- stats::runif(3)

  # Whatever the state beforehand, the state afterwards is fixed by `seed`
  set.seed(42)
  bg_integral(100, 100, 200, region, method = "mc", n_mc = 500, seed = 3, restore_rng = FALSE)
  after_a <- stats::runif(3)
  set.seed(7)
  bg_integral(100, 100, 200, region, method = "mc", n_mc = 500, seed = 3, restore_rng = FALSE)
  after_b <- stats::runif(3)

  expect_identical(after_a, after_b)
  expect_false(identical(after_a, restored_next))

  # The integral itself does not depend on restore_rng
  expect_identical(
    bg_integral(100, 100, 200, region, method = "mc", n_mc = 500, seed = 3, restore_rng = FALSE),
    bg_integral(100, 100, 200, region, method = "mc", n_mc = 500, seed = 3)
  )
  expect_error(
    bg_integral(100, 100, 200, region, method = "mc", n_mc = 500, seed = 3, restore_rng = NA),
    "restore_rng"
  )
})

## --- Deterministic grid integral (the default) ----------------------------

test_that("the grid integral gives 1 inside, 1/2 on an edge and 1/4 at a corner", {
  square <- sf::st_polygon(list(matrix(
    c(0, 0, 10000, 0, 10000, 10000, 0, 10000, 0, 0),
    ncol = 2, byrow = TRUE
  )))
  region <- sf::st_sf(id = 1, geometry = sf::st_sfc(square, crs = 32717))
  val <- bg_integral(c(5000, 5000, 0), c(5000, 0, 0), rep(250, 3), region)
  expect_equal(val[1], 1, tolerance = 1e-8)
  expect_equal(val[2], 0.5, tolerance = 0.01)
  expect_equal(val[3], 0.25, tolerance = 0.01)
})

test_that("the grid integral matches the exact mass for a kernel cut by a straight edge", {
  square <- sf::st_polygon(list(matrix(
    c(0, 0, 10000, 0, 10000, 10000, 0, 10000, 0, 0),
    ncol = 2, byrow = TRUE
  )))
  region <- sf::st_sf(id = 1, geometry = sf::st_sfc(square, crs = 32717))
  d <- c(-300, -100, 50, 200, 400)          # distance inside the left edge
  val <- bg_integral(d, rep(5000, 5), rep(200, 5), region, eps = 5)
  expect_equal(val, stats::pnorm(d / 200), tolerance = 0.005)
})

test_that("the grid integral uses no random numbers and needs no seed", {
  d <- make_synthetic_data(n = 60)
  ev <- prepare_events(d$points, d$region, "event_date")
  ev <- add_adaptive_bandwidth(ev, k = 5, min_dist = 150, min_bandwidth = 50)
  set.seed(42)
  expected_next <- stats::runif(3)
  set.seed(42)
  a <- bg_integral(ev$events$coorx, ev$events$coory, ev$events$bandwidth,
                   ev$region)
  expect_identical(stats::runif(3), expected_next)
  b <- bg_integral(ev$events$coorx, ev$events$coory, ev$events$bandwidth,
                   ev$region, seed = 99)
  expect_identical(a, b)
})

test_that("the grid integral agrees with sampling from each Gaussian kernel", {
  d <- make_synthetic_data(n = 60)
  ev <- prepare_events(d$points, d$region, "event_date")
  ev <- add_adaptive_bandwidth(ev, k = 5, min_dist = 150, min_bandwidth = 50)
  e <- ev$events
  grid <- bg_integral(e$coorx, e$coory, e$bandwidth, ev$region)
  w <- spatstat.geom::as.owin(ev$region)
  set.seed(1)
  direct <- vapply(seq_len(nrow(e)), function(i) {
    mean(spatstat.geom::inside.owin(
      stats::rnorm(20000, e$coorx[i], e$bandwidth[i]),
      stats::rnorm(20000, e$coory[i], e$bandwidth[i]), w))
  }, numeric(1))
  # sampling sd is at most 0.0035; rasterisation adds a little
  expect_lt(max(abs(grid - direct)), 0.02)
  expect_true(all(grid > 0 & grid <= 1))
})

test_that("bg_integral() rejects a bad eps, bandwidth or method", {
  square <- sf::st_polygon(list(matrix(
    c(0, 0, 1000, 0, 1000, 1000, 0, 1000, 0, 0),
    ncol = 2, byrow = TRUE
  )))
  region <- sf::st_sf(id = 1, geometry = sf::st_sfc(square, crs = 32717))
  expect_error(bg_integral(100, 100, 200, region, eps = 0), "eps")
  expect_error(bg_integral(100, 100, 200, region, eps = c(1, 2)), "eps")
  expect_error(bg_integral(100, 100, -1, region), "bandwidth")
  expect_error(bg_integral(100, 100, 200, region, method = "exact"))
})

test_that("the grid integral warns about Monte Carlo arguments it ignores", {
  xy <- sf::st_coordinates(sim_events)[1:3, ]
  expect_warning(
    bg_integral(xy[, 1], xy[, 2], rep(300, 3), sim_region, n_mc = 500, seed = 1),
    "used only with `method = \"mc\"`"
  )
  expect_no_warning(bg_integral(xy[, 1], xy[, 2], rep(300, 3), sim_region))
  expect_no_warning(
    bg_integral(xy[, 1], xy[, 2], rep(300, 3), sim_region, method = "mc", n_mc = 500, seed = 1)
  )
})

