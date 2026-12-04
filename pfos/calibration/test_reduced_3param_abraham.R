# test_reduced_3param_abraham.R
# Branch exp/rr-3comp-alignment: Verify reduced 3-parameter identifiable fit
# (k_absorption, k_URN, k_bile) on Abraham et al. (2024) plasma data (3.78 ug oral)
# with fu = 0.0045 fixed and Option B R&R alignment active.

suppressPackageStartupMessages({
  library(deSolve)
  library(MCSimMod)
  library(readxl)
  library(readr)
  library(stringr)
  library(tibble)
  library(dplyr)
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
BW  <- 82
HCT <- 0.467
Body <- list(BW = rep(NA_real_, Age), HCT = rep(NA_real_, Age))
Body$BW[Age]  <- BW
Body$HCT[Age] <- HCT

xlsx_path <- file.path("pfos", "calibration", "PHYSIOLOGICAL.xlsx")
base_params <- assemble_base_params_pfos(Age = Age, Body = Body, xlsx_path = xlsx_path)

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

mod_string <- add_parameters2MCSim(
  file.path("pfos", "model", "1763-23-1_pfos_eq.model"),
  parameter_specification,
  base_params
)
pbpk_mod <- createModel(mString = mod_string)
pbpk_mod$loadModel()

# ---- 2. Load Abraham et al. (2024) plasma data -------------------------------
obs_all <- readr::read_csv(
  file.path("pfos", "data", "abraham_2024_pfos_plasma.csv"),
  show_col_types = FALSE
)
obs_df <- obs_all[obs_all$C_plasma_ug_L > 0, ]
times_eval <- sort(unique(c(0, obs_df$time_h)))
obs_idx    <- match(obs_df$time_h, times_eval)

events_df <- data.frame(
  var = "m_stomach", time = 0, value = 3.78, method = "add", stringsAsFactors = FALSE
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
      rtol   = 1e-8,
      atol   = 1e-10
    ),
    error = function(e) NULL
  )
  if (is.null(out)) return(NULL)
  as.data.frame(out)
}

# ---- 3. Model 3A (2-param plasma-only: k_absorption, k_URN; k_bile fixed) ----
lb_3a <- log10(c(k_absorption = 1e-4, k_URN = 1e-8))
ub_3a <- log10(c(k_absorption = 30,   k_URN = 0.06))
x0_3a <- log10(c(
  k_absorption = unname(base_params["k_absorption"]),
  k_URN        = 1e-4
))

obj_3a <- function(x_log10) {
  names(x_log10) <- c("k_absorption", "k_URN")
  par_nat <- 10^x_log10
  sim <- run_sim(par_nat)
  if (is.null(sim)) return(1e12)
  pred <- sim$C_pls_ven[obs_idx]
  if (any(!is.finite(pred)) || any(pred <= 0)) return(1e12)
  sum((log(obs_df$C_plasma_ug_L) - log(pred))^2)
}

cat("Running Model 3A (2-param plasma-only: k_absorption, k_URN)...\n")
opt_3a <- optim(
  par     = x0_3a,
  fn      = obj_3a,
  method  = "L-BFGS-B",
  lower   = lb_3a,
  upper   = ub_3a,
  control = list(factr = 1e-12, maxit = 500)
)
par_3a <- 10^opt_3a$par
names(par_3a) <- c("k_absorption", "k_URN")

# ---- 4. Model 3B (3-param + Andersson 2025 m_Feces/m_URN = 4.1 constraint) ---
lb_3b <- log10(c(k_absorption = 1e-4, k_URN = 1e-8, k_bile = 1e-6))
ub_3b <- log10(c(k_absorption = 30,   k_URN = 0.06, k_bile = 1e5))
x0_3b <- log10(c(
  k_absorption = unname(par_3a["k_absorption"]),
  k_URN        = unname(par_3a["k_URN"]) * 0.2,
  k_bile       = unname(base_params["k_bile"])
))

sigma_plasma <- 0.14
sigma_ratio  <- 0.25
target_ratio <- 4.1

obj_3b <- function(x_log10) {
  names(x_log10) <- c("k_absorption", "k_URN", "k_bile")
  par_nat <- 10^x_log10
  sim <- run_sim(par_nat)
  if (is.null(sim)) return(1e12)
  pred <- sim$C_pls_ven[obs_idx]
  urn  <- sim$m_URN[nrow(sim)]
  fec  <- sim$m_Feces[nrow(sim)]
  if (any(!is.finite(pred)) || any(pred <= 0) || !is.finite(urn) || !is.finite(fec) || urn <= 0 || fec <= 0) {
    return(1e12)
  }
  plasma_nll <- sum((log(obs_df$C_plasma_ug_L) - log(pred))^2) / (sigma_plasma^2)
  ratio_pen  <- (log((fec / urn) / target_ratio) / sigma_ratio)^2
  plasma_nll + ratio_pen
}

cat("Running Model 3B (3-param + m_Feces/m_URN = 4.1 constraint)...\n")
opt_3b <- optim(
  par     = x0_3b,
  fn      = obj_3b,
  method  = "L-BFGS-B",
  lower   = lb_3b,
  upper   = ub_3b,
  control = list(factr = 1e-12, maxit = 500)
)
par_3b <- 10^opt_3b$par
names(par_3b) <- c("k_absorption", "k_URN", "k_bile")

# ---- 4b. Model 3C (3-param: k_absorption, k_URN, SF1; k_bile fixed) ----------
run_3c <- function(k_bile_fixed) {
  lb_3c <- log10(c(k_absorption = 1e-4, k_URN = 1e-8, SF1 = 1e-5))
  ub_3c <- log10(c(k_absorption = 30,   k_URN = 0.06, SF1 = 10))
  x0_3c <- log10(c(
    k_absorption = unname(par_3a["k_absorption"]),
    k_URN        = 2e-4,
    SF1          = 0.05
  ))

  obj_3c <- function(x_log10) {
    names(x_log10) <- c("k_absorption", "k_URN", "SF1")
    par_nat <- c(10^x_log10, k_bile = k_bile_fixed)
    sim <- run_sim(par_nat)
    if (is.null(sim)) return(1e12)
    pred <- sim$C_pls_ven[obs_idx]
    urn  <- sim$m_URN[nrow(sim)]
    fec  <- sim$m_Feces[nrow(sim)]
    if (any(!is.finite(pred)) || any(pred <= 0) || !is.finite(urn) || !is.finite(fec) || urn <= 0 || fec <= 0) {
      return(1e12)
    }
    plasma_nll <- sum((log(obs_df$C_plasma_ug_L) - log(pred))^2) / (sigma_plasma^2)
    ratio_pen  <- (log((fec / urn) / target_ratio) / sigma_ratio)^2
    plasma_nll + ratio_pen
  }

  opt <- optim(
    par     = x0_3c,
    fn      = obj_3c,
    method  = "L-BFGS-B",
    lower   = lb_3c,
    upper   = ub_3c,
    control = list(factr = 1e-12, maxit = 500)
  )
  par_hat <- 10^opt$par
  names(par_hat) <- c("k_absorption", "k_URN", "SF1")
  frac <- (opt$par - lb_3c) / (ub_3c - lb_3c)
  list(par = par_hat, k_bile_fixed = k_bile_fixed, log10_frac = frac, opt = opt)
}

cat("Running Model 3C (k_bile = 0.1 and k_bile = 1.0)...\n")
fit_3c_01 <- run_3c(0.1)
fit_3c_10 <- run_3c(1.0)

# ---- 5. Compute diagnostics for 3A & 3B --------------------------------------
summarize_model <- function(par_named, label) {
  sim <- run_sim(par_named)
  pred <- sim$C_pls_ven[obs_idx]
  n_obs <- nrow(obs_df)
  log_ssr <- sum((log(obs_df$C_plasma_ug_L) - log(pred))^2)
  sigma_hat <- sqrt(log_ssr / n_obs)
  gmfe <- exp(mean(abs(log(pred / obs_df$C_plasma_ug_L))))

  pred_cmax_idx <- which.max(pred)
  urn_d450 <- sim$m_URN[nrow(sim)]
  fec_d450 <- sim$m_Feces[nrow(sim)]
  pct_fec  <- 100 * fec_d450 / (urn_d450 + fec_d450)
  ratio    <- fec_d450 / urn_d450

  term_mask <- obs_df$time_d >= 100 & obs_df$time_d <= 450
  slope_d   <- unname(coef(lm(log(pred[term_mask]) ~ obs_df$time_d[term_mask]))[2])
  t_half_y  <- (-log(2) / slope_d) / 365.25

  liv_pls_d450 <- sim$C_cell_liv[nrow(sim)] / sim$C_pls_ven[nrow(sim)]

  list(
    sim = sim, pred = pred,
    summary = tibble(
      model            = label,
      k_absorption     = unname(par_named["k_absorption"]),
      k_URN            = unname(par_named["k_URN"]),
      k_bile           = if ("k_bile" %in% names(par_named)) unname(par_named["k_bile"]) else unname(base_params["k_bile"]),
      SF1              = if ("SF1" %in% names(par_named)) unname(par_named["SF1"]) else unname(base_params["SF1"]),
      log_SSR          = log_ssr,
      log_RMSE         = sigma_hat,
      GMFE             = gmfe,
      pred_Cmax        = pred[pred_cmax_idx],
      pred_Tmax_h      = obs_df$time_h[pred_cmax_idx],
      pred_d450_C      = pred[n_obs],
      m_URN_450d       = urn_d450,
      m_Feces_450d     = fec_d450,
      pct_faecal       = pct_fec,
      fec_urn_ratio    = ratio,
      t_half_y         = t_half_y,
      C_liv_pls_450d   = liv_pls_d450
    )
  )
}

res_3a    <- summarize_model(par_3a, "Model_3A_plasma_only")
res_3b    <- summarize_model(par_3b, "Model_3B_k_bile_route")
res_3c_01 <- summarize_model(c(fit_3c_01$par, k_bile = 0.1), "Model_3C_SF1_kbile0.1")
res_3c_10 <- summarize_model(c(fit_3c_10$par, k_bile = 1.0), "Model_3C_SF1_kbile1.0")
comp_tbl  <- dplyr::bind_rows(res_3a$summary, res_3b$summary, res_3c_01$summary, res_3c_10$summary)

cat("\n=== Model 3A vs 3B vs 3C Summary ===\n")
print(as.data.frame(comp_tbl), digits = 4, row.names = FALSE)

cat("\nModel 3B log10-bound fractions (0=lower, 1=upper):\n")
print(round((log10(par_3b) - lb_3b) / (ub_3b - lb_3b), 4))
cat("Model 3C (k_bile=0.1) log10-bound fractions (0=lower, 1=upper):\n")
print(round(fit_3c_01$log10_frac, 4))
cat("Model 3C (k_bile=1.0) log10-bound fractions (0=lower, 1=upper):\n")
print(round(fit_3c_10$log10_frac, 4))

# ---- 6. Reduced 3x3 Jacobian condition numbers for Model 3B & 3C -------------
calc_jac_cond <- function(par_opt, fixed_extra = numeric(0)) {
  delta <- 0.01
  p_names <- names(par_opt)
  J <- matrix(0, nrow = nrow(obs_df) + 1L, ncol = 3L, dimnames = list(NULL, p_names))
  for (j in seq_along(p_names)) {
    nm <- p_names[j]
    pp <- par_opt; pp[nm] <- par_opt[nm] * (1 + delta)
    pm <- par_opt; pm[nm] <- par_opt[nm] * (1 - delta)
    sp <- run_sim(c(pp, fixed_extra))
    sm <- run_sim(c(pm, fixed_extra))

    dlog_c <- (log(sp$C_pls_ven[obs_idx]) - log(sm$C_pls_ven[obs_idx])) / (2 * delta)
    rp <- sp$m_Feces[nrow(sp)] / sp$m_URN[nrow(sp)]
    rm <- sm$m_Feces[nrow(sm)] / sm$m_URN[nrow(sm)]
    dlog_r <- (log(rp) - log(rm)) / (2 * delta)

    J[1:nrow(obs_df), j] <- dlog_c / sigma_plasma
    J[nrow(obs_df) + 1L, j] <- dlog_r / sigma_ratio
  }
  sv <- svd(J)$d
  list(sv = sv, cond_J = sv[1] / sv[3], cond_F = (sv[1] / sv[3])^2)
}

jc_3b    <- calc_jac_cond(par_3b)
jc_3c_01 <- calc_jac_cond(fit_3c_01$par, c(k_bile = 0.1))
jc_3c_10 <- calc_jac_cond(fit_3c_10$par, c(k_bile = 1.0))

cat("\n=== Reduced 90x3 Jacobian Condition Numbers ===\n")
cat(sprintf("Model 3B            : sv = [%s] | cond(J) = %.3f | cond(J^T J) = %.3f\n",
            paste(signif(jc_3b$sv, 4), collapse=", "), jc_3b$cond_J, jc_3b$cond_F))
cat(sprintf("Model 3C (kbile=0.1): sv = [%s] | cond(J) = %.3f | cond(J^T J) = %.3f\n",
            paste(signif(jc_3c_01$sv, 4), collapse=", "), jc_3c_01$cond_J, jc_3c_01$cond_F))
cat(sprintf("Model 3C (kbile=1.0): sv = [%s] | cond(J) = %.3f | cond(J^T J) = %.3f\n",
            paste(signif(jc_3c_10$sv, 4), collapse=", "), jc_3c_10$cond_J, jc_3c_10$cond_F))

# Save CSV
readr::write_csv(comp_tbl, file.path("pfos", "calibration", "deterministic_3param_abraham.csv"))

# ---- 7. Diagnostic plot ------------------------------------------------------
plot_df <- dplyr::bind_rows(
  tibble(
    panel = "Linear Time (days)",
    x_val = obs_df$time_d,
    obs   = obs_df$C_plasma_ug_L,
    m3A   = res_3a$pred,
    m3B   = res_3b$pred,
    m3C   = res_3c_01$pred
  ),
  tibble(
    panel = "Log10 Time (hours)",
    x_val = log10(obs_df$time_h),
    obs   = obs_df$C_plasma_ug_L,
    m3A   = res_3a$pred,
    m3B   = res_3b$pred,
    m3C   = res_3c_01$pred
  )
)
plot_df$panel <- factor(plot_df$panel, levels = c("Linear Time (days)", "Log10 Time (hours)"))

p_3p <- ggplot(plot_df, aes(x = x_val)) +
  geom_point(aes(y = obs, colour = "Observed"), size = 1.8, alpha = 0.85) +
  geom_line(aes(y = m3A, colour = "Model 3A (2-param plasma)"), linewidth = 0.85, linetype = "dashed") +
  geom_line(aes(y = m3B, colour = "Model 3B (k_bile + route)"), linewidth = 0.85, linetype = "dotted") +
  geom_line(aes(y = m3C, colour = "Model 3C (SF1 + route)"), linewidth = 0.95) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  scale_colour_manual(values = c(
    "Observed" = "#1b4f72",
    "Model 3A (2-param plasma)" = "#7f8c8d",
    "Model 3B (k_bile + route)" = "#e67e22",
    "Model 3C (SF1 + route)" = "#c0392b"
  )) +
  labs(
    title = "PFOS Reduced 3-Parameter Fits (R&R Aligned) — Abraham et al. (2024)",
    subtitle = sprintf("Model 3C (k_bile=0.1): log-SSR=%.2f, GMFE=%.3f, t1/2=%.2f y, fecal=%.1f%%, cond(J)=%.1f",
                       res_3c_01$summary$log_SSR, res_3c_01$summary$GMFE,
                       res_3c_01$summary$t_half_y, res_3c_01$summary$pct_faecal, jc_3c_01$cond_J),
    x = "Time (days | log10 hours)",
    y = "Plasma 13C4-PFOS (ug/L)",
    colour = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

fig_path <- file.path("Figures", "pfos_deterministic_3param_abraham.png")
ggsave(fig_path, p_3p, width = 11, height = 5.0, dpi = 200)
cat(sprintf("\nSaved diagnostic plot to %s\n", fig_path))
