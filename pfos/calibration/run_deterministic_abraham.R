# run_deterministic_abraham.R
# Phase 13: One-at-a-time sensitivity check & 2-stage deterministic calibration
# (NLOPT_GN_CRS2_LM -> NLOPT_LN_SBPLX) of the PFOS PBPK model against
# Abraham et al. (2024) 13C4-PFOS plasma data (3.78 ug oral bolus).

suppressPackageStartupMessages({
  library(deSolve)
  library(MCSimMod)
  library(nloptr)
  library(readxl)
  library(readr)
  library(stringr)
  library(tibble)
  library(ggplot2)
})

set.seed(42)

# ---- 1. Load model, functions, and base PFOS parameters ----------------------
source(file.path("functions", "PartitionCoefficients.R"))
source(file.path("functions", "PS_Estimation.R"))
source(file.path("functions", "functions.R"))
source(file.path("pfos", "calibration", "assemble_base_params_pfos.R"))
source(file.path("pfos", "model", "1763-23-1_pfos_ps.R"))

Age <- 67
Body <- list(BW = rep(NA_real_, Age), HCT = rep(NA_real_, Age))
Body$BW[Age]  <- 82
Body$HCT[Age] <- 0.467

xlsx_path <- file.path("pfoa", "calibration", "PHYSIOLOGICAL.xlsx")
base_params <- assemble_base_params_pfos(Age = Age, Body = Body, xlsx_path = xlsx_path)
stopifnot(abs(unname(base_params["fu"]) - 0.0045) < 1e-12)

ini_conds <- c(
  m_oral = 0, m_inhalation = 0, m_dermal = 0, m_stomach = 0, m_intestine = 0,
  m_rbc_GI = 0, m_int_GI = 0, m_cell_GI = 0, m_Feces = 0,
  m_rbc_pv = 0, m_pls_pv = 0,
  m_rbc_liv = 0, m_int_liv = 0, m_cell_liv = 0, m_Bile = 0,
  m_rbc_pan = 0, m_int_pan = 0, m_cell_pan = 0,
  m_rbc_spl = 0, m_int_spl = 0, m_cell_spl = 0,
  m_rbc_kid = 0, m_int_kid = 0, m_cell_kid = 0, m_ptc_kid = 0, m_GFR = 0, m_URN = 0,
  m_rbc_thr = 0, m_int_thr = 0, m_cell_thr = 0,
  m_rbc_adi = 0, m_int_adi = 0, m_cell_adi = 0,
  m_rbc_bone = 0, m_int_bone = 0, m_cell_bone = 0,
  m_rbc_brn = 0, m_int_brn = 0, m_cell_brn = 0,
  m_rbc_gon = 0, m_int_gon = 0, m_cell_gon = 0,
  m_rbc_hrt = 0, m_int_hrt = 0, m_cell_hrt = 0,
  m_rbc_mus = 0, m_int_mus = 0, m_cell_mus = 0,
  m_rbc_skin = 0, m_int_skin = 0, m_cell_skin = 0,
  m_rbc_thy = 0, m_int_thy = 0, m_cell_thy = 0,
  m_rbc_bre = 0, m_int_bre = 0, m_cell_bre = 0,
  m_rbc_lung = 0, m_int_lung = 0, m_cell_lung = 0,
  m_rbc_art = 0, m_pls_art = 0,
  m_rbc_ven = 0, m_pls_ven = 0
)

# ---- 2. Compile and load MCSimMod model --------------------------------------
mod_string <- add_parameters2MCSim(
  file.path("pfos", "model", "1763-23-1_pfos_eq.model"),
  parameter_specification,
  base_params
)
pbpk_mod <- createModel(mString = mod_string)
pbpk_mod$loadModel()

# ---- 3. Load Abraham et al. (2024) plasma data -------------------------------
obs_all <- readr::read_csv(
  file.path("pfos", "data", "abraham_2024_pfos_plasma.csv"),
  show_col_types = FALSE
)
obs_df <- obs_all[obs_all$C_plasma_ug_L > 0, ]
cat(sprintf("Loaded %d total rows; fitting on %d positive observations (%.2f to %.0f h).\n",
            nrow(obs_all), nrow(obs_df), min(obs_df$time_h), max(obs_df$time_h)))

times_eval <- sort(unique(c(0, obs_df$time_h)))
obs_idx    <- match(obs_df$time_h, times_eval)

dose_ug <- 3.78
events_df <- data.frame(
  var    = "m_stomach",
  time   = 0,
  value  = dose_ug,
  method = "add",
  stringsAsFactors = FALSE
)

run_sim <- function(par_nat_named) {
  p <- base_params
  p[names(par_nat_named)] <- unname(par_nat_named)
  pbpk_mod$updateParms(parameter_specification(p))
  pbpk_mod$updateY0(ini_conds)
  out <- tryCatch(
    pbpk_mod$runModel(
      times  = times_eval,
      events = list(data = events_df),
      rtol   = 1e-6,
      atol   = 1e-8
    ),
    error = function(e) NULL
  )
  if (is.null(out)) return(NULL)
  as.data.frame(out)
}

# ---- 4. Define 11 fitted parameters and PFOA bounds --------------------------
fit_par_names <- c(
  "k_Efflux_bile", "k_unabsorption", "k_absorption", "k_URN", "k_bile",
  "k_sto", "k_Feces", "K_diff_kid", "K_Efflux_kid", "SF1", "SF2"
)

lower_nat <- c(
  k_Efflux_bile  = 1e-10,
  k_unabsorption = 1e-10,
  k_absorption   = 1e-10,
  k_URN          = 1e-10,
  k_bile         = 1e-04,
  k_sto          = 1e-10,
  k_Feces        = 1e-10,
  K_diff_kid     = 1e-07,
  K_Efflux_kid   = 1e-10,
  SF1            = 1e-10,
  SF2            = 1e-10
)

upper_nat <- c(
  k_Efflux_bile  = 5 * 0.39,
  k_unabsorption = 5 * 1.2e-06,
  k_absorption   = 5 * 6,
  k_URN          = 0.05 * 0.12,
  k_bile         = 10000 * 0.007,
  k_sto          = 4,
  k_Feces        = 5 * 2.8,
  K_diff_kid     = 5 * 0.0011,
  K_Efflux_kid   = 0.5 * 1.155,
  SF1            = 0.1,
  SF2            = 0.1
)

lower_log <- log(lower_nat[fit_par_names])
upper_log <- log(upper_nat[fit_par_names])

# ---- 5. One-at-a-time sensitivity check (+/-50% around base values) ----------
cat("\n=== One-at-a-Time Sensitivity Check (+/-50% around base values) ===\n")
base_fit <- base_params[fit_par_names]
sim_base <- run_sim(base_fit)
c_base   <- sim_base$C_pls_ven[obs_idx]

early_mask <- obs_df$time_h >= 0.5 & obs_df$time_h <= 48
late_mask  <- obs_df$time_h >= 30 * 24 & obs_df$time_h <= 450 * 24

sens_rows <- lapply(fit_par_names, function(pname) {
  p_lo <- base_fit; p_lo[pname] <- base_fit[pname] * 0.5
  p_hi <- base_fit; p_hi[pname] <- base_fit[pname] * 1.5
  s_lo <- run_sim(p_lo)$C_pls_ven[obs_idx]
  s_hi <- run_sim(p_hi)$C_pls_ven[obs_idx]

  rel_lo <- abs(s_lo - c_base) / pmax(abs(c_base), 1e-15)
  rel_hi <- abs(s_hi - c_base) / pmax(abs(c_base), 1e-15)
  rel_max <- pmax(rel_lo, rel_hi)

  tibble(
    parameter   = pname,
    base_value  = unname(base_fit[pname]),
    early_mean  = mean(rel_max[early_mask]),
    early_max   = max(rel_max[early_mask]),
    late_mean   = mean(rel_max[late_mask]),
    late_max    = max(rel_max[late_mask])
  )
})
sens_df <- dplyr::bind_rows(sens_rows)
sens_early <- sens_df[order(-sens_df$early_mean), ]
sens_late  <- sens_df[order(-sens_df$late_mean), ]

cat("\nSensitivity ranking — Early phase (0.5–48 h, mean max |dC/C| for +/-50%):\n")
print(as.data.frame(sens_early[, c("parameter", "early_mean", "early_max")]), digits = 4, row.names = FALSE)
cat("\nSensitivity ranking — Late phase (30–450 d, mean max |dC/C| for +/-50%):\n")
print(as.data.frame(sens_late[, c("parameter", "late_mean", "late_max")]), digits = 4, row.names = FALSE)

# ---- 6. Objective function (log-space SSR on C_pls_ven) ----------------------
eval_count <- 0L
obj_fn <- function(x_log) {
  eval_count <<- eval_count + 1L
  names(x_log) <- fit_par_names
  par_nat <- exp(x_log)
  if (any(!is.finite(par_nat)) || any(par_nat <= 0)) return(1e12)

  sim <- run_sim(par_nat)
  if (is.null(sim)) return(1e12)

  pred <- sim$C_pls_ven[obs_idx]
  if (any(!is.finite(pred)) || any(pred <= 0)) return(1e12)

  sum((log(obs_df$C_plasma_ug_L) - log(pred))^2)
}

# Initial guess: base values clamped strictly inside bounds
x0_log <- pmin(pmax(log(base_fit), lower_log + 1e-6), upper_log - 1e-6)
cat(sprintf("\nBaseline objective (log-SSR): %.6f\n", obj_fn(x0_log)))

# ---- 7. Two-stage deterministic optimization ---------------------------------
cat("\nRunning Stage 1: NLOPT_GN_CRS2_LM (maxeval = 2000)...\n")
eval_count <- 0L
t_start <- proc.time()
opt_global <- nloptr::nloptr(
  x0     = x0_log,
  eval_f = obj_fn,
  lb     = lower_log,
  ub     = upper_log,
  opts   = list(
    algorithm = "NLOPT_GN_CRS2_LM",
    maxeval   = 2000,
    xtol_rel  = -1,
    ftol_rel  = -1
  )
)
cat(sprintf("Stage 1 complete in %.1f s | evals = %d | log-SSR = %.6f (status %d)\n",
            (proc.time() - t_start)[["elapsed"]],
            eval_count, opt_global$objective, opt_global$status))

cat("\nRunning Stage 2: NLOPT_LN_SBPLX (maxeval = 1000)...\n")
eval_count <- 0L
t_local <- proc.time()
opt_local <- nloptr::nloptr(
  x0     = opt_global$solution,
  eval_f = obj_fn,
  lb     = lower_log,
  ub     = upper_log,
  opts   = list(
    algorithm = "NLOPT_LN_SBPLX",
    maxeval   = 1000,
    xtol_rel  = 1e-8,
    ftol_rel  = 1e-10
  )
)
cat(sprintf("Stage 2 complete in %.1f s | evals = %d | log-SSR = %.6f (status %d)\n",
            (proc.time() - t_local)[["elapsed"]],
            eval_count, opt_local$objective, opt_local$status))

# ---- 8. Best-fit parameters & bound-proximity check --------------------------
best_log <- opt_local$solution
names(best_log) <- fit_par_names
best_nat <- exp(best_log)

log_pos <- (best_log - lower_log) / (upper_log - lower_log)
near_bound <- ifelse(log_pos <= 0.01, "NEAR_LOWER",
              ifelse(log_pos >= 0.99, "NEAR_UPPER", "OK"))

param_table <- tibble(
  parameter  = fit_par_names,
  base_value = unname(base_fit),
  fitted     = unname(best_nat),
  lower      = unname(lower_nat[fit_par_names]),
  upper      = unname(upper_nat[fit_par_names]),
  log_frac   = unname(log_pos),
  bound_flag = near_bound
)
cat("\n=== Best-Fit Parameter Table ===\n")
print(as.data.frame(param_table), digits = 4, row.names = FALSE)

# ---- 9. Fit metrics & biological diagnostics ---------------------------------
sim_best <- run_sim(best_nat)
pred_obs <- sim_best$C_pls_ven[obs_idx]

n_obs     <- nrow(obs_df)
log_ssr   <- sum((log(obs_df$C_plasma_ug_L) - log(pred_obs))^2)
sigma_hat <- sqrt(log_ssr / n_obs)
gmfe      <- exp(mean(abs(log(pred_obs / obs_df$C_plasma_ug_L))))

obs_cmax_idx  <- which.max(obs_df$C_plasma_ug_L)
pred_cmax_idx <- which.max(pred_obs)

obs_cmax  <- obs_df$C_plasma_ug_L[obs_cmax_idx]
obs_tmax  <- obs_df$time_h[obs_cmax_idx]
pred_cmax <- pred_obs[pred_cmax_idx]
pred_tmax <- obs_df$time_h[pred_cmax_idx]

obs_d450  <- obs_df$C_plasma_ug_L[n_obs]
pred_d450 <- pred_obs[n_obs]

urn_d450  <- sim_best$m_URN[nrow(sim_best)]
fec_d450  <- sim_best$m_Feces[nrow(sim_best)]
pct_fecal <- 100 * fec_d450 / (urn_d450 + fec_d450)
fec_urn_ratio <- fec_d450 / urn_d450

# Terminal half-life from day 100-450 log-linear slope
term_mask <- obs_df$time_d >= 100 & obs_df$time_d <= 450
term_fit  <- lm(log(pred_obs[term_mask]) ~ obs_df$time_d[term_mask])
slope_per_d <- unname(coef(term_fit)[2])
t_half_d  <- -log(2) / slope_per_d
t_half_y  <- t_half_d / 365.25

cat("\n=== Fit Metrics ===\n")
cat(sprintf("log-SSR:          %.6f\n", log_ssr))
cat(sprintf("log-RMSE (sigma): %.6f\n", sigma_hat))
cat(sprintf("GMFE:             %.4f\n", gmfe))
cat(sprintf("Obs  Cmax / Tmax: %.6f ug/L at %.2f h\n", obs_cmax, obs_tmax))
cat(sprintf("Pred Cmax / Tmax: %.6f ug/L at %.2f h\n", pred_cmax, pred_tmax))
cat(sprintf("Obs  Day-450 C:   %.6f ug/L\n", obs_d450))
cat(sprintf("Pred Day-450 C:   %.6f ug/L\n", pred_d450))

cat("\n=== Biological Diagnostics (Day 450) ===\n")
cat(sprintf("Cumulative m_URN:   %.6f ug\n", urn_d450))
cat(sprintf("Cumulative m_Feces: %.6f ug\n", fec_d450))
cat(sprintf("%% faecal:           %.4f%%\n", pct_fecal))
cat(sprintf("m_Feces / m_URN:    %.6f\n", fec_urn_ratio))
cat(sprintf("Terminal t_1/2 (d100-450): %.2f days (%.3f years)\n", t_half_d, t_half_y))

# ---- 10. Save outputs & diagnostic plot --------------------------------------
results <- list(
  fit_par_names = fit_par_names,
  best_nat      = best_nat,
  best_log      = best_log,
  param_table   = param_table,
  sensitivity   = sens_df,
  opt_global    = opt_global,
  opt_local     = opt_local,
  obs_vs_pred   = tibble(
    sample = obs_df$sample,
    time_d = obs_df$time_d,
    time_h = obs_df$time_h,
    obs    = obs_df$C_plasma_ug_L,
    pred   = pred_obs
  ),
  metrics = list(
    log_ssr       = log_ssr,
    sigma_hat     = sigma_hat,
    gmfe          = gmfe,
    obs_cmax      = obs_cmax,
    obs_tmax_h    = obs_tmax,
    pred_cmax     = pred_cmax,
    pred_tmax_h   = pred_tmax,
    obs_d450      = obs_d450,
    pred_d450     = pred_d450,
    urn_d450      = urn_d450,
    fec_d450      = fec_d450,
    pct_fecal     = pct_fecal,
    fec_urn_ratio = fec_urn_ratio,
    t_half_d      = t_half_d,
    t_half_y      = t_half_y
  )
)

saveRDS(results, file.path("pfos", "calibration", "deterministic_abraham_results_rr_aligned.rds"))
readr::write_csv(param_table, file.path("pfos", "calibration", "deterministic_abraham_params_rr_aligned.csv"))

plot_df <- dplyr::bind_rows(
  tibble(
    panel = "Linear Time (days)",
    x_val = results$obs_vs_pred$time_d,
    obs   = results$obs_vs_pred$obs,
    pred  = results$obs_vs_pred$pred
  ),
  tibble(
    panel = "Log10 Time (hours)",
    x_val = log10(results$obs_vs_pred$time_h),
    obs   = results$obs_vs_pred$obs,
    pred  = results$obs_vs_pred$pred
  )
)
plot_df$panel <- factor(plot_df$panel, levels = c("Linear Time (days)", "Log10 Time (hours)"))

p_fit <- ggplot(plot_df, aes(x = x_val)) +
  geom_point(aes(y = obs, colour = "Observed"), size = 1.8, alpha = 0.85) +
  geom_line(aes(y = pred, colour = "Predicted"), linewidth = 0.9) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  scale_colour_manual(values = c("Observed" = "#1b4f72", "Predicted" = "#c0392b")) +
  labs(
    title = "PFOS Deterministic Fit (R&R Aligned) — Abraham et al. (2024) 13C4-PFOS (3.78 ug oral)",
    x = "Time (days | log10 hours)",
    y = "Plasma 13C4-PFOS (ug/L)",
    colour = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

fig_path <- file.path("Figures", "pfos_deterministic_abraham_fit_rr_aligned.png")
dir.create(dirname(fig_path), recursive = TRUE, showWarnings = FALSE)
ggsave(fig_path, p_fit, width = 11, height = 4.8, dpi = 200)
cat(sprintf("\nSaved diagnostic plot to %s\n", fig_path))
