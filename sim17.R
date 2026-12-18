# =============================================================================
# sim17: L drawn before observational treatment; 1000 Monte Carlo replicates
# =============================================================================
#
# This script implements the following estimand decomposition:
# - Gap A: Delta_obs_target - Delta_rct_target
# - Gap B: Delta_hat - Delta_obs_target
# - Total: Delta_hat - Delta_rct_target
#
# Arms are D1, D2, D3. Continuous outcomes only (keeps the first version small).
#
# Observational emulation restriction: analytic cohort is A/B-only (exclude D3),
# i.e. we estimate among people observed on D1 or D2.
#
# Design notes:
# - Scenarios still specify arm-specific prevalences P(L=1 | D_obs = d).
# - Sampling order draws baseline L first, then D_obs | L. Conditional
#   treatment probabilities come from Bayes' rule, so each scenario keeps
#   the same joint distribution of (L, D_obs).
# - Default Monte Carlo size is 1000 replicates per scenario (SIM17_N_REP).
# - The RCT "target" is defined on the full population (everyone randomized to
#   D1 vs D2), not a separate eligibility subset.
# - Within-L outputs compare RCT vs observational naive contrasts inside each
#   stratum of L (misalign_L0, misalign_L1) versus overall misalignment.
#
# Run (from repo root):
#   RUN_SIM17=1 Rscript sim17.R
#
# Quick test:
#   RUN_SIM17=1 SIM17_TEST_N=8 Rscript sim17.R
#
# Outputs:
#   data/simulation_data_unified_sim17.rds
#   data/simulation_checkpoint_sim17.rds
#
# Env vars:
#   SIM17_N=5000
#   SIM17_MC_CORES / SIM17_USE_ALL_CORES
#   SIM17_TEST_N
#   SIM17_SEED=123
#   SIM17_BOOT_B=200   — bootstrap resamples for SE/CI (0 disables)
#   SIM17_N_REP=1000    — Monte Carlo replicates per scenario
#   SIM17_VALIDATE=1  — add finite-sample QC fields per replicate (off by default)

library(data.table)
library(parallel)

options(datatable.verbose = FALSE)

# -----------------------------------------------------------------------------
# Utilities
# -----------------------------------------------------------------------------

#' Resolve number of Monte Carlo worker processes
#'
#' Determines how many parallel workers to use for the Monte Carlo loop.
#' Preference order:
#' - `SIM17_MC_CORES` if set (explicit override)
#' - all cores if `SIM17_USE_ALL_CORES=1`
#' - otherwise "cores - 5" to avoid saturating the machine
#'
#' @return Integer scalar \(\ge 1\).
sim17_n_cores <- function() {
  env <- Sys.getenv("SIM17_MC_CORES", "")
  if (nzchar(env)) {
    return(max(1L, as.integer(env)))
  }
  if (identical(Sys.getenv("SIM17_USE_ALL_CORES"), "1")) {
    return(max(1L, parallel::detectCores()))
  }
  max(1L, parallel::detectCores() - 5L)
}

#' Atomically save an R object to an RDS file
#'
#' Writes to a temporary file in the same directory and then renames it into
#' place. This prevents partially-written outputs if the job is interrupted.
#'
#' @param object R object to save.
#' @param path Character scalar output path.
#'
#' @return Invisibly returns `NULL` (side-effect: writes file).
sim17_save_rds_atomic <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp-", Sys.getpid(), "-", as.integer(Sys.time()))
  saveRDS(object, tmp)
  file.rename(tmp, path)
}

# -----------------------------------------------------------------------------
# Data-generating process (DGP) and closed-form targets
# -----------------------------------------------------------------------------

#' Draw a treatment arm from a length-3 probability vector
#'
#' @param n_draw Integer number of draws.
#' @param pr Numeric length-3 probabilities for arms 1, 2, and 3.
#'
#' @return Integer vector of length `n_draw` with values 1, 2, or 3.
.sample_arm <- function(n_draw, pr) {
  if (n_draw == 0L) {
    return(integer(0))
  }
  u <- stats::runif(n_draw)
  arm <- rep(3L, n_draw)
  cut_1 <- pr[[1L]]
  cut_2 <- pr[[1L]] + pr[[2L]]
  arm[u <= cut_1] <- 1L
  arm[u > cut_1 & u <= cut_2] <- 2L
  arm
}

#' Convert arm-specific L prevalences into P(D | L)
#'
#' Scenarios specify `pr_d` and `pr_l1_by_arm`. Bayes' rule turns that
#' joint into a marginal for baseline `L` and treatment probabilities
#' conditional on `L`.
#'
#' @param pr_d Numeric length-3 marginal \(P(D_{obs}=d)\).
#' @param pr_l1_by_arm Numeric length-3 \(P(L=1 \mid D_{obs}=d)\).
#'
#' @return List with `p_l1`, `pr_d_l1`, and `pr_d_l0`.
.probs_d_given_l <- function(pr_d, pr_l1_by_arm) {
  p_l1 <- sum(pr_d * pr_l1_by_arm)
  p_l0 <- 1 - p_l1
  if (!is.finite(p_l1) || p_l1 <= 0 || p_l0 <= 0) {
    stop(
      "P(L=1) must lie in (0, 1) to assign treatment given L.",
      call. = FALSE
    )
  }
  pr_d_l1 <- pr_d * pr_l1_by_arm / p_l1
  pr_d_l0 <- pr_d * (1 - pr_l1_by_arm) / p_l0
  list(
    p_l1 = p_l1,
    pr_d_l1 = pr_d_l1 / sum(pr_d_l1),
    pr_d_l0 = pr_d_l0 / sum(pr_d_l0)
  )
}

#' Simulate one dataset under the sim17 DGP
#'
#' Generates a full population of size `n` with:
#' - Binary baseline modifier `L` drawn from its marginal prevalence
#' - Observational treatment `D_obs` in \(\{1,2,3\}\) drawn from \(P(D_{obs}\mid L)\)
#' - RCT assignment `D_rct` randomized 50/50 in \(\{1,2\}\), independent of `L`
#' - Continuous outcomes `Y_obs` and `Y_rct` from the same structural model
#'
#' Scenario inputs remain the marginal arm mix `pr_d` and the arm-specific
#' prevalences \(P(L=1 \mid D_{obs}=d)\). Those two pieces determine
#' \(P(L=1)\) and \(P(D_{obs}\mid L)\) by Bayes' rule.
#'
#' Structural model (shared noise \(\epsilon\)):
#' \[
#'   Y = \epsilon + \tau \mathbb{1}(D=2) + \gamma L \mathbb{1}(D=2)
#' \]
#'
#' @param n Integer sample size.
#' @param tau_d2 Numeric treatment main effect for D2 vs D1.
#' @param gamma_em Numeric effect-modification parameter.
#' @param eps_mean Numeric mean of noise term \(\epsilon\).
#' @param eps_sd Numeric SD of noise term \(\epsilon\).
#' @param pr_l1_by_arm Numeric probability of individuals with L = 1 in each arm (D1, D2,D3); length-3 vector for
#'   \(P(L=1 \mid D_{obs}=1,2,3)\) and no need to summing to 1 since that is only the proportion in each arm.
#' @param pr_d Numeric probability of individuals being assigned to each arm (D1, D2, D3); length-3 vector for \(P(D_{obs}=1,2,3)\) summing to 1.
#'
#' @return A `data.table` with columns `L`, `D_obs`, `D_rct`, `Y_rct`, `Y_obs`.
.sim_one_dataset <- function(
  n,
  tau_d2,
  gamma_em,
  eps_mean,
  eps_sd,
  pr_l1_by_arm,
  pr_d
) {
  if (!is.numeric(pr_d) || length(pr_d) != 3L) {
    stop("pr_d must be numeric length 3 (for D1,D2,D3).", call. = FALSE)
  }
  if (any(!is.finite(pr_d)) || any(pr_d < 0) || abs(sum(pr_d) - 1) > 1e-8) {
    stop("pr_d must be nonnegative and sum to 1.", call. = FALSE)
  }
  if (!is.numeric(pr_l1_by_arm) || length(pr_l1_by_arm) != 3L) {
    stop("pr_l1_by_arm must be numeric length 3 (for D1,D2,D3).", call. = FALSE)
  }
  if (
    any(!is.finite(pr_l1_by_arm)) ||
      any(pr_l1_by_arm < 0) ||
      any(pr_l1_by_arm > 1)
  ) {
    stop("pr_l1_by_arm entries must be in [0,1].", call. = FALSE)
  }

  # Baseline L, then observational treatment conditional on L.
  cond <- .probs_d_given_l(pr_d, pr_l1_by_arm)
  l <- stats::rbinom(n, size = 1L, prob = cond$p_l1)
  d_obs <- integer(n)
  idx_l1 <- which(l == 1L)
  idx_l0 <- which(l == 0L)
  d_obs[idx_l1] <- .sample_arm(length(idx_l1), cond$pr_d_l1)
  d_obs[idx_l0] <- .sample_arm(length(idx_l0), cond$pr_d_l0)

  # Full-population RCT assignment among {1,2}.
  d_rct <- 1L + stats::rbinom(n, size = 1L, prob = 0.5)

  eps <- stats::rnorm(n, mean = eps_mean, sd = eps_sd) # noise
  y_rct <- eps + (l * (d_rct == 2L)) * gamma_em + (d_rct == 2L) * tau_d2
  y_obs <- eps + (l * (d_obs == 2L)) * gamma_em + (d_obs == 2L) * tau_d2

  data.table::data.table(
    L = l,
    D_obs = d_obs,
    D_rct = d_rct,
    Y_rct = y_rct,
    Y_obs = y_obs
  )
}

#' D2 vs D1 contrast for continuous outcome model
#'
#' Computes the target contrast
#' \(E[Y(D2)-Y(D1) \mid \text{rows in `dt`}]\) under the sim17 structural model.
#' This is used for:
#' - `delta_rct_target` on the full population (`dt`)
#' - `delta_obs_target` on the AB-only observational cohort (`dt[D_obs %in% 1:2]`)
#'
#' @param dt A `data.table` containing column `L` and attributes `tau_d2`,
#'   `gamma_em` (set by `.simulate_row()`).
#'
#' @return Numeric scalar.
.true_continuous_contrast <- function(dt) {
  # Closed form for:
  #   E[Y(D2)-Y(D1) | condition]
  # under:
  #   Y = b0 + tau I(D=2) + gamma L I(D=2) + eps
  # with eps mean independent of L.
  mean_l <- mean(dt$L, na.rm = TRUE)
  tau <- attr(dt, "tau_d2")
  g <- attr(dt, "gamma_em")
  tau + g * mean_l
}

#' Standard error for a Bernoulli proportion (Wald)
#'
#' @param p_hat Numeric proportion in \([0,1]\).
#' @param n Integer sample size.
#'
#' @return Numeric scalar SE, or `NA_real_` if inputs are invalid.
.binom_se <- function(p_hat, n) {
  if (!is.finite(p_hat) || !is.finite(n) || n <= 0L) {
    return(NA_real_)
  }
  sqrt(p_hat * (1 - p_hat) / n)
}

#' Finite-sample QC for DGP fidelity (optional)
#'
#' When enabled via `SIM17_VALIDATE=1`, this checks whether empirical draws are
#' consistent with the requested generating probabilities, within a
#' \(z\)-score tolerance.
#'
#' Checks include:
#' - `P(L=1 | D_obs=d)` vs `pr_l1_targets[d]` (per arm)
#' - `P(D_obs=d)` vs `pr_d[d]` (marginal observational arm mix)
#' - `P(D_rct=2)` vs 0.5 (RCT randomization)
#' - `E[epsilon]` vs `eps_mean` by backing epsilon out of the structural model
#'
#' @param dt Simulated dataset from `.sim_one_dataset()`.
#' @param pr_l1_targets Numeric length-3 target prevalences by `D_obs` arm.
#' @param pr_d Numeric length-3 observational arm marginal probabilities.
#' @param tau_d2,gamma_em,eps_mean,eps_sd DGP parameters used to reconstruct
#'   epsilon.
#' @param z Numeric tolerance multiplier (default 4).
#'
#' @return Named list of QC error fields and `qc_ok` indicator.
.qc_datagen <- function(
  dt,
  pr_l1_targets,
  pr_d,
  tau_d2,
  gamma_em,
  eps_mean,
  eps_sd,
  z = 4
) {
  out <- list(
    qc_err_pr_l1_d1 = NA_real_,
    qc_err_pr_l1_d2 = NA_real_,
    qc_err_pr_l1_d3 = NA_real_,
    qc_err_pr_d1 = NA_real_,
    qc_err_pr_d2 = NA_real_,
    qc_err_pr_d3 = NA_real_,
    qc_err_pr_rct_d2 = NA_real_,
    qc_err_eps_mean_obs = NA_real_,
    qc_err_eps_mean_rct = NA_real_,
    qc_ok = NA_integer_
  )

  n <- nrow(dt)
  if (n < 50L) {
    return(out)
  }

  pass <- logical()

  # (1) L-by-arm Bernoulli targets
  for (d in 1L:3L) {
    sub <- dt[D_obs == d]
    nd <- nrow(sub)
    if (nd < 30L) {
      next
    }
    ph <- mean(sub$L == 1L, na.rm = TRUE)
    tgt <- pr_l1_targets[d]
    err <- ph - tgt
    thr <- z * .binom_se(tgt, nd)
    if (!is.finite(thr) || thr <= 0) {
      thr <- 1e-6
    }
    key <- paste0("qc_err_pr_l1_d", d)
    out[[key]] <- err
    pass <- c(pass, abs(err) <= thr)
  }

  # (3) Observational arm marginals
  for (d in 1L:3L) {
    ph <- mean(dt$D_obs == d, na.rm = TRUE)
    tgt <- pr_d[d]
    err <- ph - tgt
    thr <- z * .binom_se(tgt, n)
    if (!is.finite(thr) || thr <= 0) {
      thr <- 1e-6
    }
    key <- paste0("qc_err_pr_d", d)
    out[[key]] <- err
    pass <- c(pass, abs(err) <= thr)
  }

  # (2) RCT randomization 50/50 among {1,2}
  ph <- mean(dt$D_rct == 2L, na.rm = TRUE)
  out$qc_err_pr_rct_d2 <- ph - 0.5
  thr_r <- z * .binom_se(0.5, n)
  if (!is.finite(thr_r) || thr_r <= 0) {
    thr_r <- 1e-6
  }
  pass <- c(pass, abs(out$qc_err_pr_rct_d2) <= thr_r)

  # (4) Noise mean check (reverse-engineer eps from the structural outcome)
  eps_obs <- dt$Y_obs - as.numeric(dt$D_obs == 2L) * (tau_d2 + gamma_em * dt$L)
  eps_rct <- dt$Y_rct - as.numeric(dt$D_rct == 2L) * (tau_d2 + gamma_em * dt$L)
  out$qc_err_eps_mean_obs <- mean(eps_obs, na.rm = TRUE) - eps_mean
  out$qc_err_eps_mean_rct <- mean(eps_rct, na.rm = TRUE) - eps_mean
  se_eps <- eps_sd / sqrt(n)
  thr_eps <- z * se_eps
  pass <- c(pass, abs(out$qc_err_eps_mean_obs) <= thr_eps)
  pass <- c(pass, abs(out$qc_err_eps_mean_rct) <= thr_eps)

  if (length(pass) == 0L) {
    out$qc_ok <- NA_integer_
  } else {
    out$qc_ok <- as.integer(all(pass))
  }

  out
}

#' Weighted mean with basic input screening
#'
#' Helper used by the weighting estimators. Drops non-finite values and
#' non-positive weights.
#'
#' @param x Numeric vector.
#' @param w Numeric vector of weights (same length as `x`).
#'
#' @return Numeric scalar weighted mean, or `NA_real_` if no valid entries.
.weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & (w > 0)
  if (!any(ok)) {
    return(NA_real_)
  }
  sum(w[ok] * x[ok]) / sum(w[ok])
}

# -----------------------------------------------------------------------------
# Estimators on the observational emulation cohort (AB-only)
# -----------------------------------------------------------------------------

#' Naive difference in means (observational AB-only)
#'
#' Estimates D2 vs D1 effect within the observational emulation cohort by
#' unadjusted difference in mean `Y_obs`.
#'
#' @param dt Full simulated dataset (will be subset to `D_obs %in% c(1,2)`).
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_naive <- function(dt) {
  sub <- dt[D_obs %in% c(1L, 2L)]
  if (nrow(sub) < 10L) {
    return(NA_real_)
  }
  m2 <- mean(sub$Y_obs[sub$D_obs == 2L], na.rm = TRUE)
  m1 <- mean(sub$Y_obs[sub$D_obs == 1L], na.rm = TRUE)
  m2 - m1
}

#' Internal: naive contrast on a pre-subset dataset
#'
#' @param sub A `data.table` already restricted to `D_obs %in% c(1,2)`.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_naive_on_sub <- function(sub) {
  if (nrow(sub) < 10L) {
    return(NA_real_)
  }
  m2 <- mean(sub$Y_obs[sub$D_obs == 2L], na.rm = TRUE)
  m1 <- mean(sub$Y_obs[sub$D_obs == 1L], na.rm = TRUE)
  m2 - m1
}

#' IPTW estimator using treatment model \(P(D_{obs}=2 \mid L)\)
#'
#' Fits a logistic regression for treatment assignment in the AB-only cohort and
#' computes the standard stabilized (here: unstabilized) inverse-probability
#' weights to estimate the marginal contrast.
#'
#' @param dt Full simulated dataset (will be subset to `D_obs %in% c(1,2)`).
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_iptw <- function(dt) {
  sub <- dt[D_obs %in% c(1L, 2L)]
  if (nrow(sub) < 30L) {
    return(NA_real_)
  }
  treat <- sub$D_obs == 2L
  fit <- stats::glm(treat ~ L, family = stats::binomial(), data = sub)
  p <- stats::predict(fit, type = "response")
  w <- ifelse(treat, 1 / p, 1 / (1 - p))
  m2 <- .weighted_mean(sub$Y_obs[treat], w[treat])
  m1 <- .weighted_mean(sub$Y_obs[!treat], w[!treat])
  m2 - m1
}

#' Internal: IPTW contrast on a pre-subset dataset
#'
#' @param sub A `data.table` already restricted to `D_obs %in% c(1,2)`.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_iptw_on_sub <- function(sub) {
  if (nrow(sub) < 30L) {
    return(NA_real_)
  }
  treat <- sub$D_obs == 2L
  fit <- stats::glm(treat ~ L, family = stats::binomial(), data = sub)
  p <- stats::predict(fit, type = "response")
  w <- ifelse(treat, 1 / p, 1 / (1 - p))
  m2 <- .weighted_mean(sub$Y_obs[treat], w[treat])
  m1 <- .weighted_mean(sub$Y_obs[!treat], w[!treat])
  m2 - m1
}

#' IPTW + IPCW to transport AB-only cohort toward full-population target
#'
#' Two-stage weighting:
#' - IPTW for treatment within AB-only cohort
#' - IPCW for selection into AB-only cohort, modeling \(P(in\_ab \mid L)\) on the
#'   full dataset and reweighting AB-only rows by \(1 / P(in\_ab \mid L)\)
#'
#' This targets the full-population RCT contrast when D3 exclusion induces a
#' different `L` mix in the observational emulation cohort.
#'
#' @param dt Full simulated dataset.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_iptw_ipcw <- function(dt) {
  sub <- dt[D_obs %in% c(1L, 2L)]
  if (nrow(sub) < 30L) {
    return(NA_real_)
  }

  # IPCW: reweight AB-only subset back toward full-population L mix.
  in_ab <- dt$D_obs %in% c(1L, 2L)
  fit_in <- stats::glm(in_ab ~ L, family = stats::binomial(), data = dt)
  pi <- stats::predict(fit_in, type = "response", newdata = sub)
  w_ipcw <- 1 / pi

  treat <- sub$D_obs == 2L
  fit_a <- stats::glm(treat ~ L, family = stats::binomial(), data = sub)
  p <- stats::predict(fit_a, type = "response")
  w_iptw <- ifelse(treat, 1 / p, 1 / (1 - p))
  w <- w_iptw * w_ipcw

  m2 <- .weighted_mean(sub$Y_obs[treat], w[treat])
  m1 <- .weighted_mean(sub$Y_obs[!treat], w[!treat])
  m2 - m1
}

#' Internal: IPTW + IPCW contrast on a pre-subset dataset
#'
#' @param sub AB-only `data.table`.
#' @param dt_full Full dataset used to fit the selection model.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_iptw_ipcw_on_sub <- function(sub, dt_full) {
  if (nrow(sub) < 30L) {
    return(NA_real_)
  }

  in_ab <- dt_full$D_obs %in% c(1L, 2L)
  fit_in <- stats::glm(in_ab ~ L, family = stats::binomial(), data = dt_full)
  pi <- stats::predict(fit_in, type = "response", newdata = sub)
  w_ipcw <- 1 / pi

  treat <- sub$D_obs == 2L
  fit_a <- stats::glm(treat ~ L, family = stats::binomial(), data = sub)
  p <- stats::predict(fit_a, type = "response")
  w_iptw <- ifelse(treat, 1 / p, 1 / (1 - p))
  w <- w_iptw * w_ipcw

  m2 <- .weighted_mean(sub$Y_obs[treat], w[treat])
  m1 <- .weighted_mean(sub$Y_obs[!treat], w[!treat])
  m2 - m1
}

# -----------------------------------------------------------------------------
# Estimator on the RCT arm assignment (full population)
# -----------------------------------------------------------------------------

#' Difference in means under RCT assignment (full population)
#'
#' Estimates D2 vs D1 effect under the randomized assignment `D_rct` using
#' unadjusted difference in mean `Y_rct`.
#'
#' @param dt Full simulated dataset.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.rct_contrast <- function(dt) {
  sub <- dt[D_rct %in% c(1L, 2L)]
  if (nrow(sub) < 10L) {
    return(NA_real_)
  }
  m2 <- mean(sub$Y_rct[sub$D_rct == 2L], na.rm = TRUE)
  m1 <- mean(sub$Y_rct[sub$D_rct == 1L], na.rm = TRUE)
  m2 - m1
}

#' Closed-form stratum-specific D2 vs D1 contrast
#'
#' Under the structural model, \(E[Y(D2)-Y(D1) \mid L=l] = \tau_{d2} + \gamma l\).
#'
#' @param l_val Integer 0 or 1.
#' @param tau_d2 Numeric treatment main effect.
#' @param gamma_em Numeric effect-modification parameter.
#'
#' @return Numeric scalar.
.true_contrast_by_L <- function(l_val, tau_d2, gamma_em) {
  tau_d2 + gamma_em * l_val
}

#' RCT naive contrast within one stratum of `L`
#'
#' @param dt Full simulated dataset.
#' @param l_val Integer stratum value for `L`.
#' @param min_n Minimum rows required.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.rct_contrast_by_L <- function(dt, l_val, min_n = 10L) {
  sub <- dt[D_rct %in% c(1L, 2L) & L == l_val]
  if (nrow(sub) < min_n) {
    return(NA_real_)
  }
  m2 <- mean(sub$Y_rct[sub$D_rct == 2L], na.rm = TRUE)
  m1 <- mean(sub$Y_rct[sub$D_rct == 1L], na.rm = TRUE)
  m2 - m1
}

#' Observational naive contrast within one stratum of `L`
#'
#' @param dt Full simulated dataset.
#' @param l_val Integer stratum value for `L`.
#' @param min_n Minimum rows required.
#'
#' @return Numeric scalar estimate, or `NA_real_` if too few rows.
.obs_contrast_naive_by_L <- function(dt, l_val, min_n = 10L) {
  sub <- dt[D_obs %in% c(1L, 2L) & L == l_val]
  if (nrow(sub) < min_n) {
    return(NA_real_)
  }
  m2 <- mean(sub$Y_obs[sub$D_obs == 2L], na.rm = TRUE)
  m1 <- mean(sub$Y_obs[sub$D_obs == 1L], na.rm = TRUE)
  m2 - m1
}

# -----------------------------------------------------------------------------
# Bootstrap uncertainty for observational estimators (optional)
# -----------------------------------------------------------------------------

#' Bootstrap SE/CI and coverage diagnostics (optional)
#'
#' Resamples the AB-only observational cohort and recomputes:
#' - naive (unadjusted)
#' - IPTW
#' - IPTW + IPCW
#'
#' Coverage is evaluated against both:
#' - `tau_obs`: the AB-only closed-form target (`delta_obs_target`)
#' - `tau_rct`: the full-population closed-form target (`delta_rct_target`)
#'
#' @param dt Full simulated dataset.
#' @param boot_b Integer number of bootstrap resamples; \(\le 1\) disables.
#'
#' @return Named list of SE/CI/coverage fields (all `NA` if disabled).
.boot_stats <- function(dt, boot_b) {
  out <- list(
    se_naive = NA_real_,
    lo_naive = NA_real_,
    hi_naive = NA_real_,
    cover_naive_tau_obs = NA_real_,
    cover_naive_tau_rct = NA_real_,
    se_iptw = NA_real_,
    lo_iptw = NA_real_,
    hi_iptw = NA_real_,
    cover_iptw_tau_obs = NA_real_,
    cover_iptw_tau_rct = NA_real_,
    se_comb = NA_real_,
    lo_comb = NA_real_,
    hi_comb = NA_real_,
    cover_comb_tau_obs = NA_real_,
    cover_comb_tau_rct = NA_real_
  )

  if (!is.finite(boot_b) || boot_b <= 1L) {
    return(out)
  }

  sub <- dt[D_obs %in% c(1L, 2L)]
  nn <- nrow(sub)
  if (nn < 40L) {
    return(out)
  }

  tau_obs <- .true_continuous_contrast(sub)
  tau_rct <- .true_continuous_contrast(dt)

  est_naive <- rep(NA_real_, boot_b)
  est_iptw <- rep(NA_real_, boot_b)
  est_comb <- rep(NA_real_, boot_b)

  for (b in seq_len(boot_b)) {
    idx <- sample.int(nn, size = nn, replace = TRUE)
    bs <- sub[idx]

    est_naive[b] <- .obs_contrast_naive_on_sub(bs)
    est_iptw[b] <- .obs_contrast_iptw_on_sub(bs)
    est_comb[b] <- .obs_contrast_iptw_ipcw_on_sub(bs, dt_full = dt)
  }

  q2_5 <- function(x) {
    stats::quantile(x, probs = 0.025, names = FALSE, na.rm = TRUE)
  }
  q97_5 <- function(x) {
    stats::quantile(x, probs = 0.975, names = FALSE, na.rm = TRUE)
  }

  if (sum(is.finite(est_naive)) >= 50L) {
    out$se_naive <- stats::sd(est_naive, na.rm = TRUE)
    out$lo_naive <- q2_5(est_naive)
    out$hi_naive <- q97_5(est_naive)
    out$cover_naive_tau_obs <- as.integer(
      out$lo_naive <= tau_obs &&
        tau_obs <= out$hi_naive
    )
    out$cover_naive_tau_rct <- as.integer(
      out$lo_naive <= tau_rct &&
        tau_rct <= out$hi_naive
    )
  }

  if (sum(is.finite(est_iptw)) >= 50L) {
    out$se_iptw <- stats::sd(est_iptw, na.rm = TRUE)
    out$lo_iptw <- q2_5(est_iptw)
    out$hi_iptw <- q97_5(est_iptw)
    out$cover_iptw_tau_obs <- as.integer(
      out$lo_iptw <= tau_obs &&
        tau_obs <= out$hi_iptw
    )
    out$cover_iptw_tau_rct <- as.integer(
      out$lo_iptw <= tau_rct &&
        tau_rct <= out$hi_iptw
    )
  }

  if (sum(is.finite(est_comb)) >= 50L) {
    out$se_comb <- stats::sd(est_comb, na.rm = TRUE)
    out$lo_comb <- q2_5(est_comb)
    out$hi_comb <- q97_5(est_comb)
    out$cover_comb_tau_obs <- as.integer(
      out$lo_comb <= tau_obs &&
        tau_obs <= out$hi_comb
    )
    out$cover_comb_tau_rct <- as.integer(
      out$lo_comb <= tau_rct &&
        tau_rct <= out$hi_comb
    )
  }

  out
}

# -----------------------------------------------------------------------------
# Scenario grid and Monte Carlo replication
# -----------------------------------------------------------------------------

#' Build scenario grid for sim17
#'
#' Defines discrete imbalance scenarios via arm-specific `L` prevalences and a
#' range of effect-modification strengths `gamma_em`. Each scenario row later
#' becomes one "design point" in the Monte Carlo study.
#'
#' @return A `data.table` with columns `scenario`, `pr_l1_d1`, `pr_l1_d2`,
#'   `pr_l1_d3`, and `gamma_em`.
.build_param_grid <- function() {
  gamma_em <- c(-2, -1, 0, 1, 2)

  scenarios <- data.table::data.table(
    scenario = c(
      "gap_30_30_50",
      "gap_40_40_50",
      "balanced_50_50_50",
      "gap_60_60_50",
      "gap_70_70_50",

      "gap_80_20_50",
      "gap_70_30_50",
      "gap_30_70_50",
      "gap_20_80_50",

      "gap_10_40_50",
      "gap_20_50_50",
      "gap_30_50_50",
      "gap_80_90_50",

      "gap_50_50_60",
      "gap_50_50_40",
      "gap_50_50_30",
      "gap_50_50_70",

      "gap_70_60_50",
      "gap_60_70_50",
      "gap_40_30_50",
      "gap_45_35_50"
    ),
    pr_l1_d1 = c(
      0.30,
      0.40,
      0.50,
      0.60,
      0.70,
      0.80,
      0.70,
      0.30,
      0.20,
      0.10,
      0.20,
      0.30,
      0.80,
      0.50,
      0.50,
      0.50,
      0.50,
      0.70,
      0.60,
      0.40,
      0.45
    ),
    pr_l1_d2 = c(
      0.30,
      0.40,
      0.50,
      0.60,
      0.70,
      0.20,
      0.30,
      0.70,
      0.80,
      0.40,
      0.50,
      0.50,
      0.90,
      0.50,
      0.50,
      0.50,
      0.50,
      0.60,
      0.70,
      0.30,
      0.35
    ),
    pr_l1_d3 = c(
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.50,
      0.60,
      0.40,
      0.30,
      0.70,
      0.50,
      0.50,
      0.50,
      0.50
    )
  )

  rows <- vector("list", nrow(scenarios) * length(gamma_em))
  k <- 0L
  for (i in seq_len(nrow(scenarios))) {
    for (g in gamma_em) {
      k <- k + 1L
      rows[[k]] <- data.table::data.table(
        scenario = scenarios$scenario[[i]],
        pr_l1_d1 = scenarios$pr_l1_d1[[i]],
        pr_l1_d2 = scenarios$pr_l1_d2[[i]],
        pr_l1_d3 = scenarios$pr_l1_d3[[i]],
        gamma_em = g
      )
    }
  }
  data.table::rbindlist(rows)
}

#' Simulate one Monte Carlo replicate for one scenario row
#'
#' Produces the closed-form targets and estimator outputs used in the decomposition:
#' - **Gap A** (target mismatch): `delta_obs_target - delta_rct_target`
#' - **Gap B** (estimation error vs obs target): `estimator - delta_obs_target`
#' - **Total** (estimation error vs RCT target): `estimator - delta_rct_target`
#'
#' @param row One-row `data.table` from the parameter grid; must include `.id`,
#'   `scenario_id`, `scenario`, `gamma_em`, and the `pr_l1_*` targets.
#' @param n,tau_d2,eps_mean,eps_sd,pr_d DGP parameters.
#' @param seed_base Integer used to make replicate seeds deterministic.
#' @param boot_b Integer bootstrap resamples for uncertainty; 0 disables.
#' @param do_validate Logical; if `TRUE`, attach QC fields.
#'
#' @return One-row `data.table` of replicate results (with `rep` filled later).
.simulate_row <- function(
  row,
  n,
  tau_d2,
  eps_mean,
  eps_sd,
  pr_d,
  seed_base,
  boot_b,
  do_validate
) {
  set.seed(seed_base + as.integer(row$.id))

  dt <- .sim_one_dataset(
    n = n,
    tau_d2 = tau_d2,
    gamma_em = as.numeric(row$gamma_em),
    eps_mean = eps_mean,
    eps_sd = eps_sd,
    pr_l1_by_arm = c(
      as.numeric(row$pr_l1_d1),
      as.numeric(row$pr_l1_d2),
      as.numeric(row$pr_l1_d3)
    ),
    pr_d = pr_d
  )

  attr(dt, "tau_d2") <- tau_d2
  attr(dt, "gamma_em") <- as.numeric(row$gamma_em)

  dt_ab <- dt[D_obs %in% c(1L, 2L)]
  delta_rct <- .true_continuous_contrast(dt)
  delta_obs <- .true_continuous_contrast(dt_ab)

  rct_hat <- .rct_contrast(dt)
  naive <- .obs_contrast_naive(dt)
  iptw <- .obs_contrast_iptw(dt)
  comb <- .obs_contrast_iptw_ipcw(dt)

  gamma_val <- as.numeric(row$gamma_em)
  tau_target_L0 <- .true_contrast_by_L(0L, tau_d2, gamma_val)
  tau_target_L1 <- .true_contrast_by_L(1L, tau_d2, gamma_val)
  rct_hat_L0 <- .rct_contrast_by_L(dt, 0L)
  rct_hat_L1 <- .rct_contrast_by_L(dt, 1L)
  obs_naive_L0 <- .obs_contrast_naive_by_L(dt, 0L)
  obs_naive_L1 <- .obs_contrast_naive_by_L(dt, 1L)
  misalign_L0 <- obs_naive_L0 - rct_hat_L0
  misalign_L1 <- obs_naive_L1 - rct_hat_L1
  misalign_overall <- naive - rct_hat
  n_rct_L0 <- nrow(dt[D_rct %in% c(1L, 2L) & L == 0L])
  n_rct_L1 <- nrow(dt[D_rct %in% c(1L, 2L) & L == 1L])
  n_obs_L0 <- nrow(dt[D_obs %in% c(1L, 2L) & L == 0L])
  n_obs_L1 <- nrow(dt[D_obs %in% c(1L, 2L) & L == 1L])

  boot <- .boot_stats(dt, boot_b = boot_b)

  pr_l1_d1 <- mean(dt$L[dt$D_obs == 1L] == 1L, na.rm = TRUE)
  pr_l1_d2 <- mean(dt$L[dt$D_obs == 2L] == 1L, na.rm = TRUE)
  pr_l1_d3 <- mean(dt$L[dt$D_obs == 3L] == 1L, na.rm = TRUE)
  pr_l1_ab <- mean(dt_ab$L == 1L, na.rm = TRUE)

  qc <- NULL
  if (isTRUE(do_validate)) {
    qc <- .qc_datagen(
      dt = dt,
      pr_l1_targets = c(
        as.numeric(row$pr_l1_d1),
        as.numeric(row$pr_l1_d2),
        as.numeric(row$pr_l1_d3)
      ),
      pr_d = pr_d,
      tau_d2 = tau_d2,
      gamma_em = as.numeric(row$gamma_em),
      eps_mean = eps_mean,
      eps_sd = eps_sd
    )
  }

  data.table::data.table(
    rep = NA_integer_, # filled later
    scenario_id = row$scenario_id,
    scenario = row$scenario,
    gamma_em = row$gamma_em,
    pr_l1_d1_target = row$pr_l1_d1,
    pr_l1_d2_target = row$pr_l1_d2,
    pr_l1_d3_target = row$pr_l1_d3,
    pr_d1 = pr_d[1L],
    pr_d2 = pr_d[2L],
    pr_d3 = pr_d[3L],
    n = n,
    tau_d2 = tau_d2,
    eps_mean = eps_mean,
    eps_sd = eps_sd,
    mean_L = mean(dt$L),
    pr_L1 = mean(dt$L == 1L, na.rm = TRUE),
    pr_L1_AB = pr_l1_ab,
    pr_L1_D1 = pr_l1_d1,
    pr_L1_D2 = pr_l1_d2,
    pr_L1_D3 = pr_l1_d3,
    pr_D3 = mean(dt$D_obs == 3L),
    delta_rct_target = delta_rct,
    delta_obs_target = delta_obs,
    gap_a_target_mismatch = delta_obs - delta_rct,
    rct_hat = rct_hat,
    obs_naive = naive,
    obs_iptw = iptw,
    obs_iptw_ipcw = comb,
    gap_b_naive = naive - delta_obs,
    gap_b_iptw = iptw - delta_obs,
    gap_b_iptw_ipcw = comb - delta_obs,
    total_naive = naive - delta_rct,
    total_iptw = iptw - delta_rct,
    total_iptw_ipcw = comb - delta_rct,
    tau_target_L0 = tau_target_L0,
    tau_target_L1 = tau_target_L1,
    rct_hat_L0 = rct_hat_L0,
    rct_hat_L1 = rct_hat_L1,
    obs_naive_L0 = obs_naive_L0,
    obs_naive_L1 = obs_naive_L1,
    misalign_L0 = misalign_L0,
    misalign_L1 = misalign_L1,
    misalign_overall = misalign_overall,
    n_rct_L0 = n_rct_L0,
    n_rct_L1 = n_rct_L1,
    n_obs_L0 = n_obs_L0,
    n_obs_L1 = n_obs_L1,
    boot_b = boot_b,
    se_naive = boot$se_naive,
    ci_lo_naive = boot$lo_naive,
    ci_hi_naive = boot$hi_naive,
    cover_naive_tau_obs = boot$cover_naive_tau_obs,
    cover_naive_tau_rct = boot$cover_naive_tau_rct,
    se_iptw = boot$se_iptw,
    ci_lo_iptw = boot$lo_iptw,
    ci_hi_iptw = boot$hi_iptw,
    cover_iptw_tau_obs = boot$cover_iptw_tau_obs,
    cover_iptw_tau_rct = boot$cover_iptw_tau_rct,
    se_iptw_ipcw = boot$se_comb,
    ci_lo_iptw_ipcw = boot$lo_comb,
    ci_hi_iptw_ipcw = boot$hi_comb,
    cover_iptw_ipcw_tau_obs = boot$cover_comb_tau_obs,
    cover_iptw_ipcw_tau_rct = boot$cover_comb_tau_rct,
    qc_err_pr_l1_d1 = if (!is.null(qc)) qc$qc_err_pr_l1_d1 else NA_real_,
    qc_err_pr_l1_d2 = if (!is.null(qc)) qc$qc_err_pr_l1_d2 else NA_real_,
    qc_err_pr_l1_d3 = if (!is.null(qc)) qc$qc_err_pr_l1_d3 else NA_real_,
    qc_err_pr_d1 = if (!is.null(qc)) qc$qc_err_pr_d1 else NA_real_,
    qc_err_pr_d2 = if (!is.null(qc)) qc$qc_err_pr_d2 else NA_real_,
    qc_err_pr_d3 = if (!is.null(qc)) qc$qc_err_pr_d3 else NA_real_,
    qc_err_pr_rct_d2 = if (!is.null(qc)) qc$qc_err_pr_rct_d2 else NA_real_,
    qc_err_eps_mean_obs = if (!is.null(qc)) {
      qc$qc_err_eps_mean_obs
    } else {
      NA_real_
    },
    qc_err_eps_mean_rct = if (!is.null(qc)) {
      qc$qc_err_eps_mean_rct
    } else {
      NA_real_
    },
    qc_ok = if (!is.null(qc)) qc$qc_ok else NA_integer_
  )
}

if (identical(Sys.getenv("RUN_SIM17"), "1")) {
  # ---------------------------------------------------------------------------
  # Runtime configuration
  # ---------------------------------------------------------------------------
  seed <- as.integer(Sys.getenv("SIM17_SEED", "123"))
  set.seed(seed)

  n <- as.integer(Sys.getenv("SIM17_N", "5000"))
  tau_d2 <- 2
  eps_mean <- 0.1
  eps_sd <- 0.05
  pr_d <- c(1 / 3, 1 / 3, 1 / 3)

  pg <- .build_param_grid()
  pg[, scenario_id := seq_len(.N)]

  # Optional: limit to a handful of scenarios for quick smoke tests.
  test_n <- Sys.getenv("SIM17_TEST_N", "")
  if (nzchar(test_n)) {
    n_lim <- max(1L, as.integer(test_n))
    pg <- pg[seq_len(min(n_lim, nrow(pg)))]
    out_rds <- "data/simulation_data_unified_sim17_test.rds"
    ckpt <- "data/simulation_checkpoint_sim17_test.rds"
    if (!nzchar(Sys.getenv("SIM17_BOOT_B", ""))) {
      boot_b <- 0L
    }
  } else {
    out_rds <- "data/simulation_data_unified_sim17.rds"
    ckpt <- "data/simulation_checkpoint_sim17.rds"
  }

  n_rep <- as.integer(Sys.getenv("SIM17_N_REP", "1000"))
  boot_b <- as.integer(Sys.getenv("SIM17_BOOT_B", "200"))
  n_cores <- sim17_n_cores()
  do_validate <- identical(Sys.getenv("SIM17_VALIDATE"), "1")
  # Nohup-friendly stderr progress (fixed cadence; not env-configurable).
  log_scen_every <- 50L
  log_rep_every <- 25L

  # Progress logging to stderr for long-running jobs (nohup-friendly).
  sim17_log <- function(msg) {
    ts <- format(Sys.time(), "[%Y-%m-%d %H:%M:%OS3]")
    cat(ts, " sim17: ", msg, "\n", sep = "", file = stderr())
    try(flush(stderr()), silent = TRUE)
  }

  sim17_log(paste0(
    nrow(pg),
    " scenarios x ",
    n_rep,
    " replicates; n=",
    n,
    ", cores=",
    n_cores,
    ", boot_b=",
    boot_b
  ))

  # ---------------------------------------------------------------------------
  # Parallel execution plan
  # ---------------------------------------------------------------------------
  # Chunk scenarios across workers
  idx <- seq_len(nrow(pg))
  if (length(idx) <= 1L) {
    chunks <- list(idx)
  } else {
    n_break <- min(length(idx), n_cores)
    # cut() requires breaks >= 2
    n_break <- max(2L, n_break)
    chunks <- split(idx, cut(idx, breaks = n_break, labels = FALSE))
  }

  n_chunks <- length(chunks)

  # Worker payload: run all replicates for a subset of scenarios.
  run_chunk <- function(k) {
    sc_ids <- chunks[[k]]
    n_sc <- length(sc_ids)
    sim17_log(paste0(
      "chunk ",
      k,
      "/",
      n_chunks,
      " starting (",
      n_sc,
      " scenarios)"
    ))
    out <- vector("list", n_sc)
    for (j in seq_len(n_sc)) {
      sid <- sc_ids[[j]]
      row <- pg[sid]
      row[, .id := sid]
      reps <- vector("list", n_rep)
      for (r in seq_len(n_rep)) {
        reps[[r]] <- .simulate_row(
          row,
          n,
          tau_d2,
          eps_mean,
          eps_sd,
          pr_d,
          seed_base = seed * 100000L + r,
          boot_b = boot_b,
          do_validate = do_validate
        )
        reps[[r]][, rep := r]
        if (r %% log_rep_every == 0L || r == n_rep) {
          sim17_log(paste0(
            "chunk ",
            k,
            "/",
            n_chunks,
            " scenario_id=",
            sid,
            " rep ",
            r,
            "/",
            n_rep
          ))
        }
      }
      out[[j]] <- data.table::rbindlist(reps)
      if (j %% log_scen_every == 0L || j == n_sc) {
        sim17_log(paste0(
          "chunk ",
          k,
          "/",
          n_chunks,
          " finished scenario ",
          j,
          "/",
          n_sc,
          " (scenario_id=",
          sid,
          ")"
        ))
      }
    }
    sim17_log(paste0("chunk ", k, "/", n_chunks, " done"))
    data.table::rbindlist(out)
  }

  # ---------------------------------------------------------------------------
  # Monte Carlo execution + outputs
  # ---------------------------------------------------------------------------
  sim17_log(paste0(
    "parallel start (",
    n_chunks,
    " chunks on ",
    n_cores,
    " workers)"
  ))
  dt_list <- parallel::mclapply(
    seq_len(n_chunks),
    run_chunk,
    mc.cores = n_cores
  )
  sim17_log("parallel done; binding and saving RDS")
  sim <- data.table::rbindlist(dt_list)

  # Save both a "checkpoint" and the unified output for downstream scripts.
  sim17_save_rds_atomic(
    list(sim = sim, param_grid = pg, meta = list(seed = seed)),
    ckpt
  )
  sim17_save_rds_atomic(
    list(sim = sim, param_grid = pg, meta = list(seed = seed)),
    out_rds
  )

  sim17_log(paste0("wrote ", out_rds, " and ", ckpt))
}
