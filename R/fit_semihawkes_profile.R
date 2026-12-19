#' Two-step fit: choose the branching ratio by leave-one-out profile likelihood
#'
#' An alternative to [fit_semihawkes()] for estimating the branching ratio
#' `A`, which leaves the default fit unchanged. In the EM fit, each event's
#' background probability is computed against a kernel-smoothed background
#' that contains that event's own kernel at its peak. This pushes the
#' background probabilities up and `A` down, more so as the bandwidths
#' shrink. This function removes the own kernel and takes `A` out of the EM
#' iteration, in two steps:
#'
#' 1. **Profile step.** For every value in `A_grid` the model is fitted with
#'    `A` held fixed at that value (`fit_semihawkes(A_fixed = )`): `mu`, the
#'    background components and the triggering kernels are re-estimated, and
#'    each event's background in the E-step leaves out its own kernel
#'    (`leave_own_out = TRUE`). The leave-one-out score of each fit, as a
#'    function of `A`, is the profile. Its maximum, located by the vertex of
#'    the parabola through the best grid value and its two neighbours, is
#'    the estimate `A_hat`.
#' 2. **Final fit.** The model is fitted once more with `A = A_hat` held
#'    fixed, starting from the profile fit at the best grid value
#'    (`fit_semihawkes(init = )`), until the score changes by less than `tol`
#'    or `n_iter_final` iterations have run.
#'
#' With `A` held fixed, the number of iterations only decides how well the
#' other components have converged; it no longer moves `A`. The mathematics,
#' and the methods it builds on, are set out in
#' `vignette("profile-likelihood", package = "spHawkes")`.
#'
#' The leave-one-out score is not the log-likelihood of a single model, so
#' differences in it are not calibrated by the usual chi-squared rule: the
#' range `A_within_2` describes how flat the profile is and is not a
#' confidence interval. For uncertainty, refit catalogues simulated from the
#' final fit (a parametric bootstrap) with the same settings.
#'
#' @param points,region,date_col,cell_size,cache_dir As in [fit_semihawkes()].
#'   `cache_dir` is shared by all the fits, so the spatial marks are computed
#'   once.
#' @param A_grid Values of `A` to hold fixed in the profile step: at least
#'   three distinct non-negative numbers. Default `seq(0.05, 0.8, by = 0.05)`.
#' @param leave_own_out Leave each event's own kernel out of its background
#'   in the E-step and score the fits by the leave-one-out score (default
#'   `TRUE`). With `FALSE`, the profile of the ordinary log-likelihood is
#'   computed instead.
#' @param n_iter_profile,n_iter_final Most EM iterations for each profile fit
#'   and for the final fit. Defaults 30 and 50.
#' @param tol A fit stops when its score changes by less than this between
#'   iterations. Default `0.001`.
#' @param n_workers Number of profile fits to run at the same time, each on
#'   its own R process. Default `1`. Each fit still uses `nprocs` (passed
#'   through `...`) workers of its own, so keep `n_workers * nprocs` at or
#'   below the number of cores. Each process holds its own copy of the data
#'   and the spatial marks, so memory as well as cores limits `n_workers`.
#' @param profile_dir Optional directory. Each profile fit is saved there and
#'   read back if it already exists, so an interrupted run can be resumed. It
#'   also keeps memory low, because only one fit is then held in memory.
#'   Recommended for more than a few thousand events.
#' @param verbose Print progress; default `TRUE`.
#' @param ... Further arguments of [fit_semihawkes()] (`start_date`,
#'   `end_date`, `bandwidth_args`, `trigger_window_days`,
#'   `trigger_window_dist`, `trigger_spatial_args`, `bg_integral_args`,
#'   `nprocs`, ...). `n_iter`, `tol`, `tol_A`, `tol_par`, `A_fixed`, `init`,
#'   `leave_own_out` and `verbose` are set by this function.
#'
#' @return The final fit, a `semihawkes_fit` of class
#'   `c("semihawkes_profile_fit", "semihawkes_fit")`, with these extra
#'   elements:
#'   \describe{
#'     \item{A_hat}{The estimate of `A` (equal to `A` of the fit).}
#'     \item{profile}{A `data.frame` with one row per value of `A_grid`:
#'       `A`; `score`, the criterion maximized (the leave-one-out score, or
#'       `llik` with `leave_own_out = FALSE`); `drop`, `score` minus its
#'       largest value; `llik`, the log-likelihood of that fit; `mu`;
#'       `iterations`; `stop_reason`.}
#'     \item{A_grid_peak}{The grid value with the largest score.}
#'     \item{peak_at_edge}{`TRUE` if that is the smallest or largest grid
#'       value: the profile has no maximum inside the grid, `A_hat` is that
#'       grid value and a warning is given. Extend `A_grid`.}
#'     \item{A_within_2}{Range of the grid values whose score is within 2
#'       units of the largest: a description of how flat the profile is, not
#'       a confidence interval.}
#'   }
#'
#' @references
#' Murphy, S. A. and van der Vaart, A. W. (2000). On profile likelihood.
#' *Journal of the American Statistical Association*, 95(450), 449-465.
#'
#' Silverman, B. W. (1986). *Density Estimation for Statistics and Data
#' Analysis*. Chapman and Hall, London.
#'
#' Zhuang, J. and Mateu, J. (2019). A semiparametric spatiotemporal
#' Hawkes-type point process model with periodic background for crime data.
#' *Journal of the Royal Statistical Society Series A*, 182(3), 919-942.
#'
#' @seealso [fit_semihawkes()], whose default fit is unchanged.
#' @examples
#' \donttest{
#' # Small settings so the example runs in seconds; real analyses need a
#' # finer grid of A and more iterations.
#' pfit <- fit_semihawkes_profile(
#'   sim_events, sim_region, date_col = "date", cell_size = 1000,
#'   cache_dir = tempfile("profile_"),
#'   A_grid = c(0.3, 0.5, 0.7), n_iter_profile = 3, n_iter_final = 3,
#'   trigger_spatial_args = list(x_range = 2000, x_step = 250),
#'   trigger_window_dist = 2000
#' )
#' pfit$profile
#' pfit$A_hat
#' }
#' @export
fit_semihawkes_profile <- function(points, region, date_col, cell_size, cache_dir,
                                   A_grid = seq(0.05, 0.8, by = 0.05),
                                   leave_own_out = TRUE,
                                   n_iter_profile = 30, n_iter_final = 50,
                                   tol = 0.001, n_workers = 1,
                                   profile_dir = NULL, verbose = TRUE, ...) {

  if (!is.numeric(A_grid) || anyNA(A_grid)) {
    stop("`A_grid` must be numeric.", call. = FALSE)
  }
  A_grid <- sort(unique(A_grid))
  if (length(A_grid) < 3L || any(A_grid < 0)) {
    stop("`A_grid` must hold at least three distinct non-negative values of A.",
         call. = FALSE)
  }
  .check_flag(leave_own_out, "leave_own_out")
  dots <- list(...)
  set_here <- intersect(names(dots), c("n_iter", "tol", "tol_A", "tol_par", "A_fixed",
                                       "init", "leave_own_out", "verbose"))
  if (length(set_here) > 0L) {
    stop("fit_semihawkes_profile() sets ", paste0("`", set_here, "`", collapse = ", "),
         " itself.", call. = FALSE)
  }
  if (!is.null(profile_dir) && !dir.exists(profile_dir)) {
    dir.create(profile_dir, recursive = TRUE)
  }
  say <- function(...) if (isTRUE(verbose)) message(sprintf(...))

  base_args <- c(list(points = points, region = region, date_col = date_col,
                      cell_size = cell_size, cache_dir = cache_dir, tol = tol,
                      tol_A = 0, leave_own_out = leave_own_out, verbose = FALSE),
                 dots)

  ## ---- step 1: the profile --------------------------------------------------
  grid_file <- function(a) {
    if (is.null(profile_dir)) NULL else file.path(profile_dir, sprintf("profile_A%.4f.rds", a))
  }
  save_as <- if (is.null(profile_dir)) NULL else file.path(profile_dir, "profile_A%.4f.rds")
  todo <- A_grid[vapply(A_grid, function(a) {
    f <- grid_file(a)
    is.null(f) || !file.exists(f)
  }, logical(1))]

  # Only one profile fit is kept in memory, the best so far; with
  # `profile_dir` the fits are on disk and the best one is read back.
  rows <- vector("list", length(A_grid))
  best <- NULL
  keep_best <- function(fit) {
    if (is.null(best) || .profile_score(fit) > .profile_score(best)) best <<- fit
    invisible(NULL)
  }

  n_workers <- max(1L, min(as.integer(n_workers), length(todo)))
  if (length(todo) > 0L && n_workers > 1L) {
    # Fill the marks cache first, so that the parallel fits only read it.
    say("Profile step: preparing the shared cache ...")
    .fit_fixed_A(todo[1], args = base_args, n_iter = 0L, light = TRUE)
    say("Profile step: %d fits with A fixed, %d at a time ...", length(todo), n_workers)
    cl <- parallel::makePSOCKcluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    done <- parallel::clusterApplyLB(cl, todo, .fit_fixed_A, args = base_args,
                                     n_iter = n_iter_profile, file = save_as,
                                     light = !is.null(save_as))
    for (k in seq_along(todo)) {
      rows[[match(todo[k], A_grid)]] <- .profile_row(todo[k], done[[k]])
      if (is.null(save_as)) keep_best(done[[k]])
    }
    rm(done)
  } else {
    for (a in todo) {
      fit <- .fit_fixed_A(a, args = base_args, n_iter = n_iter_profile, file = save_as)
      rows[[match(a, A_grid)]] <- .profile_row(a, fit)
      say("  A = %.3f: score %.2f after %d iterations", a, .profile_score(fit), fit$n_iter)
      if (is.null(save_as)) keep_best(fit)
      rm(fit)
    }
  }
  for (a in setdiff(A_grid, todo)) {          # fits saved by an earlier run
    rows[[match(a, A_grid)]] <- .profile_row(a, readRDS(grid_file(a)))
  }

  profile <- do.call(rbind, rows)
  rownames(profile) <- NULL
  profile$drop <- profile$score - max(profile$score)
  profile <- profile[, c("A", "score", "drop", "llik", "mu", "iterations", "stop_reason")]

  peak <- .profile_peak(profile$A, profile$score)
  if (peak$at_edge) {
    warning(sprintf(
      paste0("The profile is largest at the %s value of `A_grid` (A = %g), so it ",
             "has no maximum inside the grid. `A_hat` is set to that value; ",
             "extend `A_grid` %s it."),
      if (peak$index == 1L) "smallest" else "largest", peak$A_grid_peak,
      if (peak$index == 1L) "below" else "above"), call. = FALSE)
  }
  say("Profile step: largest at A = %g on the grid; A_hat = %.4f",
      peak$A_grid_peak, peak$A_hat)

  ## ---- step 2: the final fit, A held at A_hat -------------------------------
  if (!is.null(save_as)) best <- readRDS(grid_file(peak$A_grid_peak))
  say("Final fit with A = %.4f held fixed ...", peak$A_hat)
  final <- .fit_fixed_A(peak$A_hat, args = base_args, n_iter = n_iter_final, init = best)
  say("  score %.2f after %d more iterations (%s)", .profile_score(final),
      final$n_iter, final$stop_reason)

  final$A_hat <- peak$A_hat
  final$profile <- profile
  final$A_grid_peak <- peak$A_grid_peak
  final$peak_at_edge <- peak$at_edge
  final$A_within_2 <- range(profile$A[profile$drop >= -2])
  class(final) <- c("semihawkes_profile_fit", class(final))
  final
}

# One fit with A held at `a`. `file`: a sprintf() pattern for saving the fit,
# or NULL. Self-contained, so that it can run on a parallel worker.
.fit_fixed_A <- function(a, args, n_iter, init = NULL, file = NULL, light = FALSE) {
  fit <- do.call(spHawkes::fit_semihawkes,
                 c(args, list(n_iter = n_iter, A_fixed = a, init = init)))
  if (!is.null(file)) saveRDS(fit, sprintf(file, a))
  # `light`: only what the profile table needs (the fit itself is on disk).
  if (isTRUE(light)) {
    fit <- fit[c("llik", "llik_loo", "leave_own_out", "mu", "n_iter", "stop_reason")]
  }
  fit
}

# The criterion maximized over A: the leave-one-out score, or the
# log-likelihood for fits without `leave_own_out`.
.profile_score <- function(fit) {
  if (isTRUE(fit$leave_own_out)) fit$llik_loo else fit$llik
}

# One row of the profile table.
.profile_row <- function(a, fit) {
  data.frame(A = a, score = .profile_score(fit), llik = fit$llik, mu = fit$mu,
             iterations = as.integer(fit$n_iter), stop_reason = fit$stop_reason,
             stringsAsFactors = FALSE)
}

# The maximum of a profile: the vertex of the parabola through the best grid
# value and its two neighbours, kept between those neighbours. At either end
# of the grid there is no bracketed maximum and the grid value is returned.
.profile_peak <- function(A, score) {
  i <- which.max(score)
  at_edge <- i == 1L || i == length(A)
  A_hat <- A[i]
  if (!at_edge) {
    x <- A[(i - 1L):(i + 1L)]
    y <- score[(i - 1L):(i + 1L)]
    d1 <- (y[2] - y[1]) / (x[2] - x[1])
    d2 <- (y[3] - y[2]) / (x[3] - x[2])
    curv <- (d2 - d1) / (x[3] - x[1])            # half the second derivative
    if (is.finite(curv) && curv < 0) {
      vertex <- (x[1] + x[2]) / 2 - d1 / (2 * curv)
      A_hat <- min(max(vertex, x[1]), x[3])
    }
  }
  list(A_hat = A_hat, A_grid_peak = A[i], index = i, at_edge = at_edge)
}

#' @export
print.semihawkes_profile_fit <- function(x, ...) {
  cat("Two-step profile fit (",
      if (isTRUE(x$leave_own_out)) "leave-one-out score" else "log-likelihood",
      ")\n", sep = "")
  cat(sprintf("  A_hat = %.4f  (grid values within 2 units of the best: %g to %g)\n",
              x$A_hat, x$A_within_2[1], x$A_within_2[2]))
  if (isTRUE(x$peak_at_edge)) {
    cat("  NOTE: the profile is largest at an end of `A_grid`; extend the grid.\n")
  }
  print(x$profile, row.names = FALSE, digits = 6)
  cat("Final fit (A held at A_hat):\n")
  NextMethod()
}
