make_ready_events <- function(n = 60, seed = 7) {
  synth <- make_synthetic_data(n = n, seed = seed)
  ev <- prepare_events(synth$points, synth$region, date_col = "event_date",
                        start_date = "2020-01-01")
  ev <- add_adaptive_bandwidth(ev, k = 3, min_dist = 10, min_bandwidth = 50)
  ev <- add_bg_integral(ev)
  ev
}

test_that("background_spatial requires cell_size explicitly", {
  ev <- make_ready_events()
  expect_error(background_spatial(ev), "cell_size")
  expect_error(background_spatial(ev, cell_size = -10), "cell_size")
})

test_that("background_spatial requires bandwidth/bg.integral to already exist", {
  synth <- make_synthetic_data(n = 30, seed = 3)
  ev <- prepare_events(synth$points, synth$region, date_col = "event_date",
                        start_date = "2020-01-01")
  expect_error(background_spatial(ev, cell_size = 100), "bandwidth")

  ev <- add_adaptive_bandwidth(ev, k = 3, min_dist = 10, min_bandwidth = 50)
  expect_error(background_spatial(ev, cell_size = 100), "bg.integral")
})

test_that("background_spatial returns a mean-1 (over in-region cells) grid", {
  ev <- make_ready_events()
  sb <- background_spatial(ev, cell_size = 100)

  expect_s3_class(sb, "semihawkes_spatial_base")
  expect_equal(dim(sb$basevalue), c(length(sb$x), length(sb$y)))
  expect_equal(dim(sb$marks), dim(sb$basevalue))
  expect_equal(mean(sb$basevalue[sb$marks > 0]), 1, tolerance = 1e-8)
  expect_true(all(sb$marks %in% c(0L, 1L)))
})

test_that("background_spatial chunking doesn't change the result", {
  ev <- make_ready_events(n = 45)
  sb_big_chunks <- background_spatial(ev, cell_size = 120, chunk_size = 1000)
  sb_small_chunks <- background_spatial(ev, cell_size = 120, chunk_size = 5)
  expect_equal(sb_big_chunks$basevalue, sb_small_chunks$basevalue, tolerance = 1e-10)
})

test_that("background_spatial matches a brute-force per-event loop", {
  ev <- make_ready_events(n = 25)
  resp_weight <- stats::runif(nrow(ev$events), 0.3, 1)
  sb <- background_spatial(ev, cell_size = 150, resp_weight = resp_weight,
                            chunk_size = 4)

  basex <- sb$x %o% rep(1, length(sb$y))
  basey <- rep(1, length(sb$x)) %o% sb$y
  brute <- matrix(0, nrow = length(sb$x), ncol = length(sb$y))
  for (i in seq_len(nrow(ev$events))) {
    bgsmoother <- stats::dnorm(basex, ev$events$coorx[i], ev$events$bandwidth[i]) *
      stats::dnorm(basey, ev$events$coory[i], ev$events$bandwidth[i]) /
      ev$events$bg.integral[i]
    brute <- brute + resp_weight[i] * bgsmoother
  }
  brute <- brute / mean(brute[sb$marks > 0])

  expect_equal(sb$basevalue, brute, tolerance = 1e-8)
})

test_that("background_spatial's at_events is the exact kernel sum at the events", {
  ev <- make_ready_events(n = 25)
  resp_weight <- stats::runif(nrow(ev$events), 0.3, 1)
  sb <- background_spatial(ev, cell_size = 150, resp_weight = resp_weight,
                           chunk_size = 4)
  e <- ev$events
  area <- as.numeric(sf::st_area(ev$region))

  brute <- vapply(seq_len(nrow(e)), function(i) {
    sum(resp_weight * stats::dnorm(e$coorx[i], e$coorx, e$bandwidth) *
          stats::dnorm(e$coory[i], e$coory, e$bandwidth) / e$bg.integral)
  }, numeric(1)) * area / sum(resp_weight)

  expect_equal(sb$at_events, brute, tolerance = 1e-10)
  expect_equal(sb$event_xy, cbind(e$coorx, e$coory), ignore_attr = TRUE)
})

test_that("at_events has mean 1 over the region", {
  ev <- make_ready_events(n = 40)
  ev <- add_bg_integral(ev, method = "grid")
  w <- stats::runif(nrow(ev$events), 0.2, 1)
  sb <- background_spatial(ev, cell_size = 200, resp_weight = w)

  # Integrate the exact sum, scaled as at_events, over a fine pixel mask
  mask <- spatstat.geom::as.mask(spatstat.geom::as.owin(ev$region), eps = 5)
  px <- spatstat.geom::rasterx.mask(mask)[mask$m]
  py <- spatstat.geom::rastery.mask(mask)[mask$m]
  vals <- spHawkes:::.bg_kernel_sum(px, py, ev$events, w) *
    as.numeric(sf::st_area(ev$region)) / sum(w)
  expect_equal(mean(vals), 1, tolerance = 1e-2)
})

test_that("interpolating the grid converges to at_events as the cells shrink", {
  ev <- make_ready_events(n = 30)
  coarse <- background_spatial(ev, cell_size = 100)
  fine   <- background_spatial(ev, cell_size = 5)
  e <- ev$events
  err <- function(sb) max(abs(sb$fun(e$coorx, e$coory) / sb$at_events - 1))
  expect_lt(err(fine), err(coarse))
  expect_lt(err(fine), 0.01)
})

test_that("background_intensity uses at_events, or the grid for other events", {
  ev <- make_ready_events(n = 50)
  wb <- temporal_base_weekly(ev)
  mb <- temporal_base_monthly(ev)
  tb <- temporal_base_trend(ev)
  sb <- background_spatial(ev, cell_size = 120)

  bi <- background_intensity(ev, trend = tb, weekly = wb, monthly = mb, spatial = sb)
  expect_identical(bi$mub_events, sb$at_events)

  sb_other <- sb
  sb_other$event_xy[1, 1] <- sb_other$event_xy[1, 1] + 1
  bi_other <- background_intensity(ev, trend = tb, weekly = wb, monthly = mb,
                                   spatial = sb_other)
  expect_equal(bi_other$mub_events,
               as.numeric(sb$fun(ev$events$coorx, ev$events$coory)))
})

test_that("background_spatial's fun bilinearly interpolates and is NA outside the grid", {
  ev <- make_ready_events()
  sb <- background_spatial(ev, cell_size = 100)

  # a grid vertex should be reproduced exactly
  val <- sb$fun(sb$x[3], sb$y[4])
  expect_equal(as.numeric(val), sb$basevalue[3, 4], tolerance = 1e-10)

  # far outside the grid -> NA
  outside <- sb$fun(min(sb$x) - 1e6, min(sb$y) - 1e6)
  expect_true(is.na(outside))
})

test_that("background_intensity combines temporal + spatial base values", {
  ev <- make_ready_events(n = 80)
  wb <- temporal_base_weekly(ev)
  mb <- temporal_base_monthly(ev)
  tb <- temporal_base_trend(ev)
  sb <- background_spatial(ev, cell_size = 120)

  bi <- background_intensity(ev, trend = tb, weekly = wb, monthly = mb, spatial = sb)

  expect_length(bi$mub_events, nrow(ev$events))
  expect_length(bi$bg_at_events, nrow(ev$events))
  expect_equal(dim(bi$mub_grid), dim(sb$basevalue))
  expect_true(is.numeric(bi$bg_at_all) && length(bi$bg_at_all) == 1)
  expect_true(bi$bg_at_all > 0)

  # bg_at_events should equal the product of the four factors, event by event
  dates <- ev$start_date + ev$events$days
  dt <- as.POSIXlt(dates)
  expected <- tb$fun(ev$events$days) * wb$fun(dt$wday) *
    mb$fun(dt$mon) * bi$mub_events
  expect_equal(bi$bg_at_events, expected, tolerance = 1e-10)
})

test_that("background_intensity validates its inputs' classes", {
  ev <- make_ready_events()
  wb <- temporal_base_weekly(ev)
  mb <- temporal_base_monthly(ev)
  tb <- temporal_base_trend(ev)
  sb <- background_spatial(ev, cell_size = 120)

  expect_error(background_intensity(ev, trend = "nope", weekly = wb, monthly = mb,
                                     spatial = sb),
               "semihawkes_temporal_base")
  expect_error(background_intensity(ev, trend = tb, weekly = wb, monthly = mb,
                                     spatial = "nope"),
               "semihawkes_spatial_base")
})
