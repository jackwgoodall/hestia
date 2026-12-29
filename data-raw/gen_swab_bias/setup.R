# Generation time x swabbing interval bias study: configuration and helpers.
#
# Sourced by run_task.R (one fit per HPC array task) and plot_results.R.
#
# Design
# ------
# * x axis: generation time, shortened left to right. In hestia's discrete-time
#   SIR the infectious period is geometric with mean 1 / gamma, and with a
#   constant per-day transmission probability the mean generation interval is
#   also ~1 / gamma. So "generation time" here is set through gamma.
# * y axis: swabbing interval (days between tests), increasing top to bottom.
# * hold = "sar" (default): the per-contact household secondary attack rate
#     q = P(an infected member infects a given susceptible member over their
#         whole infection) = p / (1 - (1 - gamma)(1 - p)),  p = ih_prob,
#   is held fixed, so ih_prob (a per-day probability) rises as the generation
#   time shortens. The amount of household transmission is then the same in
#   every cell and only its timing / visibility changes.
#   hold = "ih_prob": ih_prob fixed instead (household transmission falls as
#   the generation time shortens).
# * Everything else (eh_prob, cohort size, household sizes, follow-up, test
#   characteristics, priors, sampler) is held fixed.
# * Simulation and fit use the same SIR model, so the fitted model is correctly
#   specified: any systematic bias is a property of the inference, not of the
#   biology.
# * Each cohort is fitted with gamma estimated and with gamma fixed at its true
#   value (fit_gamma). Fixing gamma removes weak identifiability of gamma (and
#   its flat logit-scale prior) as an explanation for bias in ih/eh_prob.
# * Common random numbers: for each (generation time, replicate) ONE daily
#   cohort is simulated, then thinned to each swabbing interval and fitted in
#   each gamma mode. Differences within a column are due to the swabbing
#   schedule (or fit mode) alone.

gsb_require <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing R packages: ",
      paste(missing, collapse = ", "),
      "\nR library paths searched: ",
      paste(.libPaths(), collapse = ", "),
      "\nInstall with e.g.\n",
      "  Rscript -e 'install.packages(c(\"", paste(missing, collapse = "\", \""), "\"), ",
      "repos = c(\"https://stan-dev.r-universe.dev\", \"https://cloud.r-project.org\"))'",
      call. = FALSE
    )
  }
  for (p in pkgs) {
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }
}

# Configuration --------------------------------------------------------------

gsb_config <- function() {
  cfg <- list(
    # Grid axes (order = plotting order)
    gen_times = c(10, 7, 5, 3, 2), # mean generation time, days (gamma = 1 / gen_time)
    swab_intervals = c(1, 2, 3, 5, 7), # days between swabs
    n_rep = 10, # simulated cohorts per (gen_time, swab_interval) cell

    # Household transmission. With hold = "sar", ih_prob is the value at
    # ref_gen_time and q is held at its implied value (0.05 at 5 days -> q ~ 0.21).
    hold = "sar", # "sar" or "ih_prob"
    ih_prob = 0.05,
    ref_gen_time = 5,

    # Held fixed across all scenarios (defaults match the bundled `sir` data)
    eh_prob = 0.01,
    n_hh = 500,
    hh_sizes = 1:5,
    tmax = 100,
    start_prob = c(1, 0, 0),
    # P(positive | S, I, R) for each test. All tests are taken on swab days.
    obs_prob = list(
      pcr = c(S = 0.05, I = 0.95, R = 0.05),
      igg = c(S = 0.01, I = 0.01, R = 0.8)
    ),
    fit_gamma = c(TRUE, FALSE), # fit modes: estimate gamma / fix at truth

    # Sampler
    chains = 4,
    iter = 1000,
    threading = TRUE, # let flexstanr size chains/threads from the allocation

    base_seed = 20261215L,
    out_dir = file.path(gsb_dir(), "results")
  )

  # Quick smoke-test mode: GSB_QUICK=1 Rscript run_task.R 1
  if (nzchar(Sys.getenv("GSB_QUICK"))) {
    cfg$n_hh <- 40
    cfg$tmax <- 40
    cfg$n_rep <- 2
    cfg$chains <- 2
    cfg$iter <- 300
    cfg$out_dir <- file.path(gsb_dir(), "results_quick")
  }
  cfg
}

# Directory holding this file, whether sourced or run via Rscript.
gsb_dir <- function() {
  if (!is.null(getOption("gsb_dir"))) {
    return(getOption("gsb_dir"))
  }
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  "data-raw/gen_swab_bias"
}

# Backend --------------------------------------------------------------------
#
# GSB_BACKEND=package (default): library(hestia) and run_model(). Needs hestia
#   installed (which needs rstan).
# GSB_BACKEND=source: no hestia install. Sources hestia's R files from this
#   checkout and fits this branch's inst/stan/hmm.stan with cmdstanr. Needs
#   only checkmate, dplyr, tidyr, posterior, cmdstanr and a CmdStan install.

gsb_backend <- function() {
  b <- Sys.getenv("GSB_BACKEND", "package")
  if (!b %in% c("package", "source")) {
    stop("GSB_BACKEND must be 'package' or 'source', not '", b, "'.")
  }
  b
}

gsb_repo_root <- function() normalizePath(file.path(gsb_dir(), "..", ".."))
options(dplyr.summarise.inform = FALSE)

if (gsb_backend() == "package") {
  gsb_require(c("hestia", "dplyr", "posterior"))
} else {
  gsb_require(c("checkmate", "dplyr", "tidyr", "posterior", "cmdstanr"))
  for (f in c("checkers.R", "hestia_functions.R")) {
    source(file.path(gsb_repo_root(), "R", f))
  }
  # cmdstanr is only the R interface: the CmdStan toolchain must exist too.
  if (inherits(try(cmdstanr::cmdstan_version(), silent = TRUE), "try-error")) {
    stop(
      "CmdStan not found (cmdstanr looks in ~/.cmdstan and $CMDSTAN).\n",
      "  Install once:  Rscript -e 'cmdstanr::install_cmdstan(cores = 4)'\n",
      "  or point to an existing install:  export CMDSTAN=/path/to/cmdstan-2.xx.x\n",
      "  (in your shell and in submit_slurm.sh)",
      call. = FALSE
    )
  }
}

# Household transmission -----------------------------------------------------

#' Per-contact household secondary attack rate implied by a per-day
#' probability p and recovery probability gamma (geometric infectious period).
#' @noRd
sar_from_ih <- function(p, gamma) p / (1 - (1 - gamma) * (1 - p))

#' Inverse of sar_from_ih(): per-day ih_prob giving attack rate q.
#' @noRd
ih_from_sar <- function(q, gamma) q * gamma / (1 - q * (1 - gamma))

#' True ih_prob for a generation time under cfg$hold.
#' @noRd
scenario_ih_prob <- function(gen_time, cfg) {
  if (cfg$hold == "ih_prob") {
    return(rep(cfg$ih_prob, length(gen_time)))
  }
  q <- sar_from_ih(cfg$ih_prob, 1 / cfg$ref_gen_time)
  ih_from_sar(q, 1 / gen_time)
}

# Task grid ------------------------------------------------------------------

#' One row per fit. Ordered so the fits sharing a cohort are adjacent.
#' @noRd
gsb_tasks <- function(cfg) {
  grid <- expand.grid(
    fit_idx = seq_along(cfg$fit_gamma),
    swab_idx = seq_along(cfg$swab_intervals),
    rep = seq_len(cfg$n_rep),
    gen_idx = seq_along(cfg$gen_times)
  )
  grid <- grid[, c("gen_idx", "rep", "swab_idx", "fit_idx")]
  grid$task_id <- seq_len(nrow(grid))
  grid$gen_time <- cfg$gen_times[grid$gen_idx]
  grid$swab_interval <- cfg$swab_intervals[grid$swab_idx]
  grid$fit_gamma <- cfg$fit_gamma[grid$fit_idx]
  grid$fit_mode <- ifelse(grid$fit_gamma, "gamma estimated", "gamma fixed at truth")
  grid$ih_true <- scenario_ih_prob(grid$gen_time, cfg)
  # Cohort seed depends only on (gen_idx, rep): shared across swab intervals
  # and fit modes.
  grid$cohort_seed <- cfg$base_seed + 1000L * grid$gen_idx + grid$rep
  grid$stan_seed <- cfg$base_seed + grid$task_id
  grid
}

# Simulation -----------------------------------------------------------------

#' Simulate a daily-observed SIR household cohort.
#'
#' Same process as `sim_sir()` in inst/auxillary/simulation.R (per-day
#' extra-household probability eh_prob, per-infected-member intra-household
#' probability ih_prob, per-day recovery probability gamma, all members
#' enrolled), but vectorised over individuals so a 500-household, 100-day
#' cohort takes well under a second.
#'
#' @return Data frame with columns hh_id, part_id, hh_size, t, state, and one
#'   0/1 column per test in cfg$obs_prob, ordered by hh_id, t, part_id.
#' @noRd
simulate_cohort <- function(gen_time, ih_prob, seed, cfg) {
  set.seed(seed)
  gamma <- 1 / gen_time
  n_hh <- cfg$n_hh
  tmax <- cfg$tmax

  hh_size <- cfg$hh_sizes[sample.int(length(cfg$hh_sizes), n_hh, replace = TRUE)]
  hh_id <- rep(seq_len(n_hh), hh_size)
  part_id <- sequence(hh_size)
  n_ind <- length(hh_id)

  state <- matrix(NA_integer_, n_ind, tmax)
  state[, 1] <- sample.int(3, n_ind, replace = TRUE, prob = cfg$start_prob)
  for (d in 2:tmax) {
    prev <- state[, d - 1]
    n_inf_hh <- tabulate(hh_id[prev == 2L], nbins = n_hh)[hh_id]
    p_inf <- 1 - (1 - cfg$eh_prob) * (1 - ih_prob)^n_inf_hh
    u <- runif(n_ind)
    new <- prev
    new[prev == 1L & u < p_inf] <- 2L
    new[prev == 2L & u < gamma] <- 3L
    state[, d] <- new
  }

  dat <- data.frame(
    hh_id = rep(hh_id, tmax),
    part_id = rep(part_id, tmax),
    hh_size = rep(hh_size[hh_id], tmax),
    t = rep(seq_len(tmax), each = n_ind),
    state = as.vector(state)
  )
  for (test in names(cfg$obs_prob)) {
    p_pos <- unname(cfg$obs_prob[[test]])[dat$state]
    dat[[test]] <- rbinom(nrow(dat), 1, p_pos)
  }
  dat[order(dat$hh_id, dat$t, dat$part_id), ]
}

#' Keep only swab days 1, 1 + k, 1 + 2k, ...
#' @noRd
thin_to_swabs <- function(dat, swab_interval) {
  swab_days <- seq(1, max(dat$t), by = swab_interval)
  dat[dat$t %in% swab_days, ]
}

#' Descriptive stats explaining the mechanism (computed from true states).
#' @noRd
cohort_stats <- function(daily, swabbed) {
  ever_inf <- daily |>
    group_by(hh_id, part_id) |>
    summarise(inf = any(state == 2L), .groups = "drop")
  seen <- swabbed |>
    group_by(hh_id, part_id) |>
    summarise(
      swabbed_in_i = any(state == 2L),
      pcr_pos_in_i = any(state == 2L & pcr == 1L),
      .groups = "drop"
    )
  both <- inner_join(ever_inf, seen, by = c("hh_id", "part_id")) |>
    filter(inf)
  data.frame(
    n_ind = nrow(ever_inf),
    n_infected = nrow(both),
    attack_rate = nrow(both) / nrow(ever_inf),
    # Infections with no swab at all while infectious (missed by schedule)
    prop_inf_swabbed = mean(both$swabbed_in_i),
    # Infections with at least one true-positive PCR
    prop_inf_pcr_pos = mean(both$pcr_pos_in_i)
  )
}

# Fitting --------------------------------------------------------------------

#' Compiled hmm.stan, built once into <gsb_dir>/stan_exe and reused.
#' @noRd
gsb_stan_model <- function() {
  exe_dir <- file.path(gsb_dir(), "stan_exe")
  dir.create(exe_dir, showWarnings = FALSE, recursive = TRUE)
  cmdstanr::cmdstan_model(
    file.path(gsb_repo_root(), "inst", "stan", "hmm.stan"),
    dir = exe_dir,
    quiet = TRUE
  )
}

#' Same model, data and initial values as hestia::run_model(), sampled with
#' cmdstanr directly. Returns a draws_array named like run_model() output.
#' @noRd
fit_source <- function(inf_model, obs_model, fit_data, init_probs, cfg, stan_seed) {
  dat_stan <- make_stan_data(inf_model, obs_model, fit_data, init_probs)
  dat_stan$save_llik <- 0L
  dat_stan$save_states <- 0L
  dat_stan$y <- as.matrix(dat_stan$y)
  dat_stan$trans_index <- as.matrix(dat_stan$trans_index)
  dat_stan$mult_index <- as.matrix(dat_stan$mult_index)

  obs_init <- init_obs_params(dat_stan)
  init <- rep(
    list(list(
      logit_params = array(rep(0, dat_stan$n_params)),
      logit_mult_params = array(rep(0, dat_stan$n_mult_params)),
      beta0_eh = array(rep(qlogis(0.02), dat_stan$n_eh_inf_prob)),
      beta0_ih = array(rep(qlogis(0.02), dat_stan$n_ih_inf_prob)),
      spec = obs_init$spec,
      sens = obs_init$sens
    )),
    cfg$chains
  )

  # Chain CSVs (warmup included) go to stan_csv/task_XXXX/ rather than the
  # session's temp dir, so they survive a failed fit for inspection. They are
  # deleted once the fit succeeds. gsb_tasks() sets stan_seed = base_seed + task_id.
  csv_dir <- file.path(
    gsb_dir(),
    "stan_csv",
    sprintf("task_%04d", stan_seed - cfg$base_seed)
  )
  unlink(csv_dir, recursive = TRUE)
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

  # Neither refresh nor save_warmup changes the draws: same seed, same chains.
  fit <- gsb_stan_model()$sample(
    data = dat_stan,
    init = init,
    chains = cfg$chains,
    parallel_chains = cfg$chains,
    iter_warmup = cfg$iter %/% 2,
    iter_sampling = cfg$iter %/% 2,
    seed = stan_seed,
    # Progress lines in the job log show how far each chain got. (With
    # refresh = 0 cmdstanr also hides every other line a chain prints.)
    refresh = 50,
    show_messages = TRUE,
    output_dir = csv_dir,
    save_warmup = TRUE
  )

  n_ok <- length(fit$output_files())
  if (n_ok < cfg$chains) {
    gsb_report_failed_chains(fit, csv_dir)
  }

  keep <- c(eh_prob = "eh_prob[1]", ih_prob = "ih_prob[1]")
  if (dat_stan$n_params > 0) {
    keep <- c(keep, gamma = "params[1]")
  }
  draws <- fit$draws(unname(keep), format = "draws_array")
  posterior::variables(draws) <- names(keep)
  if (n_ok == cfg$chains) {
    unlink(csv_dir, recursive = TRUE)
  }
  draws
}

#' Print each chain's exit status after a failure. A negative status is the
#' signal that killed it (-9 SIGKILL, e.g. an out-of-memory killer; -11
#' segfault; -6 abort); a positive one is an error Stan caught and reported.
#' Whatever the chains printed is already in the job log above (refresh > 0).
#' @noRd
gsb_report_failed_chains <- function(fit, csv_dir) {
  rc <- tryCatch(fit$return_codes(), error = function(e) NA)
  message("Chain exit statuses: ", paste(rc, collapse = ", "))
  message("Chain CSV files (warmup included) kept in ", csv_dir)
  invisible(NULL)
}

fit_scenario <- function(dat, gen_time, fit_gamma, cfg, stan_seed) {
  gamma_spec <- if (fit_gamma) NA else 1 / gen_time
  inf_model <- make_infection_model(
    transmit(from = "S", to = "I"),
    progress(from = "I", to = "R", gamma = gamma_spec)
  )
  obs_model <- do.call(make_observation_model, cfg$obs_prob)

  fit_data <- dat[, c("hh_id", "part_id", "hh_size", "t", names(cfg$obs_prob))]
  if (gsb_backend() == "source") {
    return(fit_source(
      inf_model,
      obs_model,
      fit_data,
      c(1 - 2 * 1e-10, 1e-10, 1e-10),
      cfg,
      stan_seed
    ))
  }
  run_model(
    inf_model = inf_model,
    obs_model = obs_model,
    data = fit_data,
    init_probs = c(1 - 2 * 1e-10, 1e-10, 1e-10),
    stan_opts = stan_options(
      chains = cfg$chains,
      iter = cfg$iter,
      seed = stan_seed,
      threading = cfg$threading
    )
  )
}

#' Posterior summaries of eh_prob, ih_prob, gamma (if estimated) and the
#' derived per-contact attack rate `sar`, compared with the truth.
#' @noRd
summarise_fit <- function(draws, task, cfg) {
  gamma_true <- 1 / task$gen_time
  truth <- c(
    eh_prob = cfg$eh_prob,
    ih_prob = task$ih_true,
    gamma = gamma_true,
    sar = sar_from_ih(task$ih_true, gamma_true)
  )

  d <- as_draws_df(draws)
  g <- if ("gamma" %in% variables(d)) d$gamma else gamma_true
  d$sar <- sar_from_ih(d$ih_prob, g)
  keep <- intersect(names(truth), variables(d))

  summarise_draws(
    subset_draws(d, variable = keep),
    "mean",
    "median",
    ~ quantile2(.x, probs = c(0.025, 0.975)),
    "rhat",
    "ess_bulk"
  ) |>
    mutate(
      truth = unname(truth[variable]),
      ratio = median / truth, # posterior median / truth
      log2_ratio = log2(ratio), # 0 = unbiased, -1 = half, +1 = double
      covered = q2.5 <= truth & truth <= q97.5
    )
}

# One task end-to-end --------------------------------------------------------

run_one_task <- function(task_id, cfg = gsb_config()) {
  tasks <- gsb_tasks(cfg)
  task <- tasks[tasks$task_id == task_id, ]
  if (nrow(task) != 1) {
    stop("task_id ", task_id, " not in 1..", nrow(tasks))
  }
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(cfg$out_dir, sprintf("task_%04d.rds", task_id))
  if (file.exists(out_file)) {
    message("Task ", task_id, " already done: ", out_file)
    return(invisible(readRDS(out_file)))
  }

  message(sprintf(
    "Task %d: gen_time = %s, swab_interval = %s, rep = %d, %s (ih_prob = %.4f)",
    task_id,
    task$gen_time,
    task$swab_interval,
    task$rep,
    task$fit_mode,
    task$ih_true
  ))
  daily <- simulate_cohort(task$gen_time, task$ih_true, task$cohort_seed, cfg)
  swabbed <- thin_to_swabs(daily, task$swab_interval)
  stats <- cohort_stats(daily, swabbed)

  t0 <- Sys.time()
  summ <- tryCatch(
    summarise_fit(
      fit_scenario(swabbed, task$gen_time, task$fit_gamma, cfg, task$stan_seed),
      task,
      cfg
    ),
    error = function(e) {
      # No result file is written, so a resubmitted array retries this task;
      # stop() gives a non-zero exit so SLURM marks the task FAILED.
      stop(sprintf("Task %d fit failed: %s", task_id, conditionMessage(e)), call. = FALSE)
    }
  )
  runtime_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  meta_cols <- c(
    "task_id",
    "gen_idx",
    "rep",
    "swab_idx",
    "fit_idx",
    "gen_time",
    "swab_interval",
    "fit_mode",
    "ih_true"
  )
  meta <- cbind(
    task[, meta_cols],
    stats,
    runtime_min = runtime_min,
    row.names = NULL
  )
  res <- merge(meta, as.data.frame(summ), by = NULL) # one row per parameter
  saveRDS(res, out_file)
  message("Saved ", out_file, sprintf(" (%.1f min)", runtime_min))
  invisible(res)
}
