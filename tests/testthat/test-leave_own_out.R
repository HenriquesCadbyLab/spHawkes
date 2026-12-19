loo_ready_events <- function() {
  ev <- prepare_events(sim_events, sim_region, date_col = "date",
                       end_date = "2022-01-01")
  ev <- add_adaptive_bandwidth(ev, k = 5, min_dist = 150, min_bandwidth = 300)
  add_bg_integral(ev)
}

test_that("own_at_events is each event's own kernel as fun() evaluates it", {
  ev <- loo_ready_events()
  n <- nrow(ev$events)
  for (i in c(1L, n %/% 2L, n)) {
    w <- numeric(n)
    w[i] <- 1
    sp <- background_spatial(ev, cell_size = 500, resp_weight = w)
    at_i <- sp$fun(ev$events$coorx[i], ev$events$coory[i])
    expect_equal(sp$own_at_events[i], at_i, tolerance = 1e-10)
    expect_true(all(sp$own_at_events[-i] == 0))
  }
})

test_that("leave_own_out lowers the background at events only", {
  ev <- loo_ready_events()
  sp <- background_spatial(ev, cell_size = 500)
  comps <- list(trend = temporal_base_trend(ev), weekly = temporal_base_weekly(ev),
                monthly = temporal_base_monthly(ev))
  full <- background_intensity(ev, comps$trend, comps$weekly, comps$monthly, sp)
  loo  <- background_intensity(ev, comps$trend, comps$weekly, comps$monthly, sp,
                               leave_own_out = TRUE)

  expected <- pmax(full$mub_events - sp$own_at_events, 1e-3 * mean(full$mub_events))
  expect_equal(loo$mub_events, expected)
  expect_true(all(loo$mub_events < full$mub_events))
  expect_true(all(loo$mub_events > 0))
  expect_equal(loo$bg_at_all, full$bg_at_all)
  expect_equal(loo$mub_grid, full$mub_grid)
})

test_that("leave_own_out needs own_at_events matching the events", {
  ev <- loo_ready_events()
  sp <- background_spatial(ev, cell_size = 500)
  comps <- list(trend = temporal_base_trend(ev), weekly = temporal_base_weekly(ev),
                monthly = temporal_base_monthly(ev))
  sp$own_at_events <- NULL
  expect_error(
    background_intensity(ev, comps$trend, comps$weekly, comps$monthly, sp,
                         leave_own_out = TRUE),
    "own_at_events"
  )
  expect_error(
    background_intensity(ev, comps$trend, comps$weekly, comps$monthly, sp,
                         leave_own_out = "yes"),
    "leave_own_out"
  )
})

test_that("fit_semihawkes(leave_own_out = TRUE) runs and is recorded", {
  args <- list(points = sim_events, region = sim_region, date_col = "date",
               cell_size = 500, n_iter = 2, tol = -1, tol_A = -1, verbose = FALSE)
  fit_full <- do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("loo_a_"))))
  fit_loo  <- do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("loo_b_"),
                                                   leave_own_out = TRUE)))
  expect_false(fit_full$leave_own_out)
  expect_true(fit_loo$leave_own_out)
  expect_equal(fit_full$llik_loo, fit_full$llik)
  expect_true(fit_loo$llik_loo < fit_loo$llik)
  expect_false("llik_loo" %in% names(fit_full$history))
  expect_true("llik_loo" %in% names(fit_loo$history))
  expect_output(print(fit_loo), "own kernel")
  expect_error(do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("loo_c_"),
                                                     leave_own_out = NA))),
               "leave_own_out")
})

test_that("llik stays the fitted model's log-likelihood with leave_own_out", {
  fit <- fit_semihawkes(sim_events, sim_region, date_col = "date", cell_size = 500,
                        cache_dir = tempfile("loo_d_"), n_iter = 2, tol = -1,
                        verbose = FALSE, leave_own_out = TRUE)
  bg <- background_intensity(fit$events, fit$trend, fit$weekly, fit$monthly,
                             fit$background)
  tr <- trigger_evaluate(fit$events, fit$background, fit$temporal_trigger,
                         fit$spatial_trigger)
  llik_model <- sum(log(fit$mu * bg$bg_at_events + fit$A * tr$at_events)) -
    (fit$mu * bg$bg_at_all + fit$A * tr$at_all)
  expect_equal(fit$llik, llik_model, tolerance = 1e-8)
})

test_that("A_fixed holds A and init continues from a previous fit", {
  args <- list(points = sim_events, region = sim_region, date_col = "date",
               cell_size = 500, tol = -1, verbose = FALSE)
  fit <- do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("fix_a_"),
                                              n_iter = 3, A_fixed = 0.3,
                                              leave_own_out = TRUE)))
  expect_true(all(fit$history$A == 0.3))
  expect_identical(fit$A_fixed, 0.3)
  # with A fixed and the own kernel left out, the score does not fall
  expect_true(all(diff(fit$history$llik_loo[-1]) > -1e-6))

  cont <- do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("fix_b_"),
                                               n_iter = 1, A_fixed = 0.3,
                                               leave_own_out = TRUE, init = fit)))
  expect_equal(cont$history$mu[1], fit$mu, tolerance = 1e-6)
  expect_error(do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("fix_c_"),
                                                     n_iter = 1, A_fixed = -1))),
               "A_fixed")
  expect_error(do.call(fit_semihawkes, c(args, list(cache_dir = tempfile("fix_d_"),
                                                     n_iter = 1, init = list()))),
               "init")
})

test_that("tol_par stops the fit when A and mu stop changing", {
  fit <- fit_semihawkes(sim_events, sim_region, date_col = "date", cell_size = 500,
                        cache_dir = tempfile("tolpar_"), n_iter = 5, verbose = FALSE,
                        tol_par = 10)
  expect_identical(fit$stop_reason, "par_converged")
  expect_equal(fit$n_iter, 1L)
})

test_that("fit_semihawkes_profile returns the profile and a fit at A_hat", {
  pfit <- suppressWarnings(fit_semihawkes_profile(
    sim_events, sim_region, date_col = "date", cell_size = 500,
    cache_dir = tempfile("prof_"), A_grid = c(0.1, 0.3, 0.5, 0.7),
    n_iter_profile = 2, n_iter_final = 2, verbose = FALSE
  ))
  expect_s3_class(pfit, "semihawkes_profile_fit")
  expect_s3_class(pfit, "semihawkes_fit")
  expect_equal(nrow(pfit$profile), 4L)
  expect_equal(max(pfit$profile$drop), 0)
  expect_true(pfit$A_hat >= 0.1 && pfit$A_hat <= 0.7)
  expect_equal(pfit$A, pfit$A_hat)
  expect_true(pfit$leave_own_out)
  expect_output(print(pfit), "A_hat")
  expect_error(fit_semihawkes_profile(sim_events, sim_region, "date", 500,
                                      tempfile(), A_grid = c(0.1, 0.2)),
               "A_grid")
  expect_error(fit_semihawkes_profile(sim_events, sim_region, "date", 500,
                                      tempfile(), A_fixed = 0.2),
               "sets")
})

test_that("the profile peak is the parabola vertex, kept inside the bracket", {
  A <- c(0.1, 0.2, 0.3, 0.4)
  score <- -(A - 0.23)^2
  pk <- spHawkes:::.profile_peak(A, score)
  expect_equal(pk$A_hat, 0.23)
  expect_false(pk$at_edge)
  edge <- spHawkes:::.profile_peak(A, -A)
  expect_true(edge$at_edge)
  expect_equal(edge$A_hat, 0.1)
})
