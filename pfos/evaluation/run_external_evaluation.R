# run_external_evaluation.R
# External Evaluation (Step 2) of the frozen PFOS Model 3B PBPK model
# (fu = 0.0045 fixed, Option B R&R 3-compartment alignment, calibrated on
# Abraham et al. 2024 + Andersson et al. 2025 route ratio) against independent
# human biomonitoring cohorts:
#   - Scenario A: Xu et al. (2020) Arvidsjaur, Sweden (5-month serum/urine + t1/2)
#   - Scenario B: Ronneby, Sweden — Li et al. (2022) & Andersson et al. (2025)
#
# Usage:
#   Rscript pfos/evaluation/run_external_evaluation.R [--rds path/to/mcmc_abraham_result.rds]

suppressPackageStartupMessages({
  library(deSolve)
  library(MCSimMod)
  library(readxl)
  library(readr)
  library(stringr)
  library(tibble)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 1. Parse optional --rds CLI argument ------------------------------------
args <- commandArgs(trailingOnly = TRUE)
rds_path <- file.path("pfos", "calibration", "mcmc_abraham", "mcmc_abraham_result.rds")
if (length(args) >= 2 && args[1] == "--rds") {
  rds_path <- args[2]
}
has_rds <- file.exists(rds_path)
cat(sprintf("MCMC posterior RDS present (%s): %s\n", rds_path, ifelse(has_rds, "YES", "NO (using summary.csv median + 2.5%/97.5% marginal bounds)")))

# ---- 2. Load frozen PFOS model & representative adult physiology -------------
Sys.setenv("SHLIB_CFLAGS" = "-O3")
source(file.path("functions", "PartitionCoefficients.R"))
source(file.path("functions", "PS_Estimation.R"))
source(file.path("functions", "functions.R"))
source(file.path("pfos", "calibration", "assemble_base_params_pfos.R"))
source(file.path("pfos", "model", "1763-23-1_pfos_ps.R"))

# Representative adult physiology (mid-cohort adult: Age = 40 y, BW = 75 kg, HCT = 0.45)
Age <- 40
BW  <- 75
HCT <- 0.45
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

# Theoretical equilibrium Vd for Age=40, BW=75, HCT=0.45
p_spec_adult <- parameter_specification(base_params)
tissues <- c("GI","liv","pan","spl","thr","kid","adi","bone","brn","gon","hrt","mus","skin","thy","bre","lung")
vd_adult_L <- sum(p_spec_adult[c("V_pls_art","V_pls_ven","V_pls_pv")]) +
  sum(p_spec_adult[paste0("V_int_", tissues)]) +
  (sum(p_spec_adult[c("V_rbc_art","V_rbc_ven","V_rbc_pv")]) + sum(p_spec_adult[paste0("V_rbc_", tissues)])) * unname(p_spec_adult["Krbc"]) +
  sum(p_spec_adult[paste0("V_cell_", tissues)] * p_spec_adult[paste0("K_", tissues)])
vd_adult_mL_kg <- 1000 * vd_adult_L / BW
cat(sprintf("Representative adult (Age=40, BW=75, HCT=0.45) theoretical Vd = %.3f L (%.1f mL/kg)\n",
            vd_adult_L, vd_adult_mL_kg))

# ---- 3. Load posterior parameters --------------------------------------------
mcmc_sum <- readr::read_csv(
  file.path("pfos", "calibration", "mcmc_abraham", "mcmc_abraham_summary.csv"),
  show_col_types = FALSE
)
get_par_set <- function(col_name) {
  setNames(mcmc_sum[[col_name]], mcmc_sum$parameter)
}
med_log10 <- get_par_set("median")
q025_log10 <- get_par_set("q025")
q975_log10 <- get_par_set("q975")

par_med <- c(
  k_absorption = 10^unname(med_log10["log10_k_absorption"]),
  k_URN        = 10^unname(med_log10["log10_k_URN"]),
  k_bile       = 10^unname(med_log10["log10_k_bile"])
)

# Posterior draws for uncertainty ribbons if .rds is present, else 2.5%/97.5% bracket
if (has_rds && requireNamespace("BayesianTools", quietly = TRUE)) {
  set.seed(20261204)
  mcmc_obj <- readRDS(rds_path)
  coda_list <- BayesianTools::getSample(mcmc_obj, coda = TRUE)
  n_rows <- nrow(as.matrix(coda_list[[1]]))
  post_mat <- as.matrix(window(coda_list, start = max(1L, floor(n_rows * 0.5) + 1L)))
  draw_idx <- sample.int(nrow(post_mat), size = min(200L, nrow(post_mat)))
  par_draws <- lapply(draw_idx, function(i) {
    c(
      k_absorption = 10^as.numeric(unname(post_mat[i, "log10_k_absorption"])),
      k_URN        = 10^as.numeric(unname(post_mat[i, "log10_k_URN"])),
      k_bile       = 10^as.numeric(unname(post_mat[i, "log10_k_bile"]))
    )
  })
} else {
  # Bracket using 2.5%/97.5% marginal bounds of elimination parameters
  par_draws <- list(
    c(k_absorption = 10^as.numeric(unname(med_log10["log10_k_absorption"])),
      k_URN        = 10^as.numeric(unname(q025_log10["log10_k_URN"])),
      k_bile       = 10^as.numeric(unname(q025_log10["log10_k_bile"]))),
    c(k_absorption = 10^as.numeric(unname(med_log10["log10_k_absorption"])),
      k_URN        = 10^as.numeric(unname(q975_log10["log10_k_URN"])),
      k_bile       = 10^as.numeric(unname(q975_log10["log10_k_bile"])))
  )
}

cri_bounds <- function(x) {
  if (length(x) > 2L) {
    as.numeric(quantile(x, probs = c(0.025, 0.975), na.rm = TRUE))
  } else {
    as.numeric(range(x, na.rm = TRUE))
  }
}

run_chronic_sim <- function(par_3, rate_ug_h, t_cess_h, times_h) {
  p <- base_params
  p[names(par_3)] <- unname(par_3)
  pbpk_mod$updateParms(parameter_specification(p))
  pbpk_mod$updateY0(ini_conds)
  events_df <- data.frame(
    var    = c("m_oral", "m_oral"),
    time   = c(0, t_cess_h),
    value  = c(rate_ug_h, 0),
    method = c("rep", "rep"),
    stringsAsFactors = FALSE
  )
  out <- as.data.frame(pbpk_mod$runModel(
    times  = times_h,
    events = list(data = events_df),
    rtol   = 1e-8,
    atol   = 1e-10
  ))
  if (any(!is.finite(as.matrix(out)))) stop("Non-finite ODE output detected!")
  out
}

# ==============================================================================
# SCENARIO A: Xu et al. (2020) — Arvidsjaur, Sweden (5-month post-cessation)
# ==============================================================================
cat("\n=== Scenario A: Xu et al. (2020) Arvidsjaur ===\n")
xu_df <- readr::read_csv(file.path("pfos", "data", "xu_2020_pfos.csv"), show_col_types = FALSE)
xu_serum <- xu_df %>%
  filter(matrix == "serum") %>%
  mutate(across(c(min, p25, median, p75, max), as.numeric))

t_load_xu_h <- 10 * 365 * 24  # 10 years chronic loading
xu_post_d   <- c(0, 30, 60, 90, 120, seq(180, 5 * 365, by = 30))
times_xu_h  <- sort(unique(c(0, t_load_xu_h, t_load_xu_h + xu_post_d * 24, t_load_xu_h + 30 * 24 - 4)))

# Scale intake rate so C_pls_ven at cessation (t = t_load_xu_h) == 11.0 ug/L
sim_xu_unit <- run_chronic_sim(par_med, rate_ug_h = 0.01, t_cess_h = t_load_xu_h, times_h = times_xu_h)
c_cess_unit <- sim_xu_unit$C_pls_ven[match(t_load_xu_h, sim_xu_unit$time)]
rate_xu     <- 0.01 * (11.0 / c_cess_unit)
sim_xu_med  <- run_chronic_sim(par_med, rate_ug_h = rate_xu, t_cess_h = t_load_xu_h, times_h = times_xu_h)

# Mass balance check at cessation and end of 5-year post-cessation
m_cols <- grep("^m_", colnames(sim_xu_med), value = TRUE)
tot_end_xu <- sum(as.numeric(sim_xu_med[nrow(sim_xu_med), m_cols]))
expected_xu <- rate_xu * t_load_xu_h
cat(sprintf("Scenario A scaled intake: %.6f ug/h (%.3f ug/day) | Mass balance rel err = %.3e\n",
            rate_xu, rate_xu * 24, abs(tot_end_xu - expected_xu) / expected_xu))

# Extract 5 monthly serum points
idx_xu_5 <- match(t_load_xu_h + xu_serum$time_days * 24, sim_xu_med$time)
xu_serum$pred_med <- sim_xu_med$C_pls_ven[idx_xu_5]

# Urine/serum ratio at 30 days post-cessation (4-hour urine collection at 1.5 L/day)
kvoid_L_h <- 1.5 / 24
idx_u30_1 <- match(t_load_xu_h + 30 * 24, sim_xu_med$time)
idx_u30_0 <- match(t_load_xu_h + 30 * 24 - 4, sim_xu_med$time)
xu_term_d <- seq(180, 5 * 365, by = 30)
idx_xu_term <- match(t_load_xu_h + xu_term_d * 24, sim_xu_med$time)

extract_xu_metrics <- function(s) {
  c_u30 <- (s$m_URN[idx_u30_1] - s$m_URN[idx_u30_0]) / (4 * kvoid_L_h)
  us_30 <- c_u30 / s$C_pls_ven[idx_u30_1]
  slp_d <- unname(coef(lm(log(s$C_pls_ven[idx_xu_term]) ~ xu_term_d))[2])
  th_y  <- (-log(2) / slp_d) / 365.25
  c(serum_5 = s$C_pls_ven[idx_xu_5], us_30 = us_30, thalf_y = th_y)
}

# Uncertainty band across par_draws (keeping same chronic intake rate_xu)
xu_draw_all <- sapply(par_draws, function(pd) {
  s <- run_chronic_sim(pd, rate_ug_h = rate_xu, t_cess_h = t_load_xu_h, times_h = times_xu_h)
  extract_xu_metrics(s)
})
xu_serum_cri <- t(apply(xu_draw_all[1:5, , drop = FALSE], 1, cri_bounds))
xu_serum$pred_lo <- xu_serum_cri[, 1]
xu_serum$pred_hi <- xu_serum_cri[, 2]
xu_serum$fold_err <- xu_serum$pred_med / xu_serum$median
xu_serum$in_iqr   <- xu_serum$pred_med >= xu_serum$p25 & xu_serum$pred_med <= xu_serum$p75

gmfe_xu <- exp(mean(abs(log(xu_serum$fold_err))))
cat(sprintf("Xu 2020 5-round serum GMFE = %.4f | In IQR: %d / %d rounds\n",
            gmfe_xu, sum(xu_serum$in_iqr), nrow(xu_serum)))

med_xu_m <- extract_xu_metrics(sim_xu_med)
us_ratio_xu <- unname(med_xu_m["us_30"])
thalf_xu_y  <- unname(med_xu_m["thalf_y"])
cri_xu_us   <- cri_bounds(xu_draw_all["us_30", ])
cri_xu_th   <- cri_bounds(xu_draw_all["thalf_y", ])

# ==============================================================================
# SCENARIO B: Ronneby — Li et al. (2022) & Andersson et al. (2025)
# ==============================================================================
cat("\n=== Scenario B: Ronneby (Li 2022 & Andersson 2025) ===\n")
t_load_ron_h <- 10 * 365 * 24
ron_post_y   <- c(0, 0.5, 1, 1.5, 21/12, 2, 27/12, 2.5, 3, 3.5, 4, 4.4, 53/12)
ron_post_h   <- ron_post_y * 365 * 24
times_ron_h  <- sort(unique(c(
  0, t_load_ron_h, t_load_ron_h + ron_post_h,
  t_load_ron_h + c(21/12, 27/12, 53/12) * 365 * 24 - 4,
  t_load_ron_h + seq(0.5, 4.4, by = 0.05) * 365 * 24,
  t_load_ron_h + seq(0.5, 4.4, by = 0.05) * 365 * 24 - 4
)))

# Scale intake rate so C_pls_ven at 0.5 y post-cessation == 150.0 ug/L
t_05y_h <- t_load_ron_h + 0.5 * 365 * 24
sim_ron_unit <- run_chronic_sim(par_med, rate_ug_h = 0.1, t_cess_h = t_load_ron_h, times_h = times_ron_h)
c_05y_unit   <- sim_ron_unit$C_pls_ven[match(t_05y_h, sim_ron_unit$time)]
rate_ron     <- 0.1 * (150.0 / c_05y_unit)
sim_ron_med  <- run_chronic_sim(par_med, rate_ug_h = rate_ron, t_cess_h = t_load_ron_h, times_h = times_ron_h)

tot_end_ron  <- sum(as.numeric(sim_ron_med[nrow(sim_ron_med), m_cols]))
expected_ron <- rate_ron * t_load_ron_h
cat(sprintf("Scenario B scaled intake: %.6f ug/h (%.3f ug/day) | Mass balance rel err = %.3e\n",
            rate_ron, rate_ron * 24, abs(tot_end_ron - expected_ron) / expected_ron))

ron_grid_y   <- seq(0.5, 4.4, by = 0.05)
idx_ron_grid <- match(t_load_ron_h + ron_grid_y * 365 * 24, sim_ron_med$time)
idx_44y      <- match(t_load_ron_h + 4.4 * 365 * 24, sim_ron_med$time)

calc_us_at_month <- function(sim, m_val) {
  t1 <- t_load_ron_h + (m_val / 12) * 365 * 24
  t0 <- t1 - 4
  i1 <- match(t1, sim$time)
  i0 <- match(t0, sim$time)
  c_u <- (sim$m_URN[i1] - sim$m_URN[i0]) / (4 * kvoid_L_h)
  c_u / sim$C_pls_ven[i1]
}

extract_ron_metrics <- function(sim) {
  cg   <- sim$C_pls_ven[idx_ron_grid]
  c44  <- sim$C_pls_ven[idx_44y]
  slp  <- unname(coef(lm(log(cg) ~ ron_grid_y))[2])
  th_y <- -log(2) / slp
  u21  <- calc_us_at_month(sim, 21)
  u27  <- calc_us_at_month(sim, 27)
  u53  <- calc_us_at_month(sim, 53)

  i100   <- idx_ron_grid[which.min(abs(cg - 100.0))]
  t100   <- sim$time[i100]
  i100_0 <- match(t100 - 4, sim$time)
  c100   <- sim$C_pls_ven[i100]
  urn_r  <- ((sim$m_URN[i100] - sim$m_URN[i100_0]) / 4) * 24 * 1000
  fec_r  <- ((sim$m_Feces[i100] - sim$m_Feces[i100_0]) / 4) * 24 * 1000
  c(
    c_44y = c44, thalf_y = th_y, us_21m = u21, us_27m = u27, us_53m = u53,
    urn_rate = urn_r, cl_urn = urn_r / c100,
    fec_rate = fec_r, cl_fec = fec_r / c100,
    fec_urn = fec_r / urn_r, pct_fec = 100 * fec_r / (fec_r + urn_r),
    c_at_100 = c100
  )
}

med_ron_m   <- extract_ron_metrics(sim_ron_med)
c_ron_grid  <- sim_ron_med$C_pls_ven[idx_ron_grid]
c_44y_pred  <- unname(med_ron_m["c_44y"])
thalf_ron_y <- unname(med_ron_m["thalf_y"])
us_21m      <- unname(med_ron_m["us_21m"])
us_27m      <- unname(med_ron_m["us_27m"])
us_53m      <- unname(med_ron_m["us_53m"])
urn_rate_ng_d <- unname(med_ron_m["urn_rate"])
cl_urn_mL_d   <- unname(med_ron_m["cl_urn"])
fec_rate_ng_d <- unname(med_ron_m["fec_rate"])
cl_fec_mL_d   <- unname(med_ron_m["cl_fec"])
fec_urn_100   <- unname(med_ron_m["fec_urn"])
pct_fec_100   <- unname(med_ron_m["pct_fec"])
c_at_100      <- unname(med_ron_m["c_at_100"])

# Posterior draws for Ronneby (metrics + Panel B ribbon)
ron_draw_list <- lapply(par_draws, function(pd) {
  s <- run_chronic_sim(pd, rate_ug_h = rate_ron, t_cess_h = t_load_ron_h, times_h = times_ron_h)
  list(grid = s$C_pls_ven[idx_ron_grid], metrics = extract_ron_metrics(s))
})
ron_draw_mat <- sapply(ron_draw_list, `[[`, "grid")
ron_met_mat  <- sapply(ron_draw_list, `[[`, "metrics")
ron_cri_mat  <- t(apply(ron_met_mat, 1, cri_bounds))

# ---- 4. Build external_evaluation_summary.csv --------------------------------
summary_rows <- bind_rows(
  xu_serum %>% transmute(
    scenario    = "Scenario_A_Xu2020",
    study       = "Xu et al. (2020)",
    metric      = paste0("serum_round_", round, "_d", time_days),
    observed    = median,
    predicted   = pred_med,
    pred_lo     = pred_lo,
    pred_hi     = pred_hi,
    units       = "ng/mL",
    fold_error  = pred_med / median,
    notes       = sprintf("IQR [%.1f, %.1f]; in_IQR=%s", p25, p75, in_iqr)
  ),
  tibble(
    scenario   = c("Scenario_A_Xu2020", "Scenario_A_Xu2020", "Scenario_A_Xu2020",
                   "Scenario_B_Ronneby", "Scenario_B_Ronneby",
                   "Scenario_B_Ronneby", "Scenario_B_Ronneby", "Scenario_B_Ronneby",
                   "Scenario_B_Ronneby", "Scenario_B_Ronneby", "Scenario_B_Ronneby",
                   "Scenario_B_Ronneby", "Scenario_B_Ronneby", "Scenario_B_Ronneby",
                   "Scenario_B_Ronneby"),
    study      = c("Xu et al. (2020)", "Xu et al. (2020)", "Xu et al. (2020)",
                   "Li et al. (2022)", "Li et al. (2022)",
                   "Li et al. (2022)", "Li et al. (2022)", "Li et al. (2022)",
                   "Andersson et al. (2025)", "Andersson et al. (2025)", "Andersson et al. (2025)",
                   "Andersson et al. (2025)", "Andersson et al. (2025)", "Andersson et al. (2025)",
                   "Andersson et al. (2025)"),
    metric     = c("urine_serum_ratio_d30", "half_life_apparent_y", "half_life_bg_sub_y",
                   "serum_4.4y", "half_life_y",
                   "urine_serum_ratio_21m", "urine_serum_ratio_27m", "urine_serum_ratio_53m",
                   "urinary_excretion_at_100", "urinary_clearance_at_100",
                   "fecal_excretion_at_100", "fecal_clearance_at_100",
                   "fecal_urinary_ratio", "fecal_fraction_pct", "Vd_mL_kg"),
    observed   = c(0.00092, 2.91, 1.69,
                   63.0, 2.73,
                   0.00070, 0.00068, 0.00073,
                   91.0, 0.9,
                   364.0, 3.6,
                   4.1, 80.0, 93.0),
    predicted  = c(us_ratio_xu, thalf_xu_y, thalf_xu_y,
                   c_44y_pred, thalf_ron_y,
                   us_21m, us_27m, us_53m,
                   urn_rate_ng_d, cl_urn_mL_d,
                   fec_rate_ng_d, cl_fec_mL_d,
                   fec_urn_100, pct_fec_100, vd_adult_mL_kg),
    pred_lo    = c(cri_xu_us[1], cri_xu_th[1], cri_xu_th[1],
                   ron_cri_mat["c_44y", 1], ron_cri_mat["thalf_y", 1],
                   ron_cri_mat["us_21m", 1], ron_cri_mat["us_27m", 1], ron_cri_mat["us_53m", 1],
                   ron_cri_mat["urn_rate", 1], ron_cri_mat["cl_urn", 1],
                   ron_cri_mat["fec_rate", 1], ron_cri_mat["cl_fec", 1],
                   ron_cri_mat["fec_urn", 1], ron_cri_mat["pct_fec", 1], NA_real_),
    pred_hi    = c(cri_xu_us[2], cri_xu_th[2], cri_xu_th[2],
                   ron_cri_mat["c_44y", 2], ron_cri_mat["thalf_y", 2],
                   ron_cri_mat["us_21m", 2], ron_cri_mat["us_27m", 2], ron_cri_mat["us_53m", 2],
                   ron_cri_mat["urn_rate", 2], ron_cri_mat["cl_urn", 2],
                   ron_cri_mat["fec_rate", 2], ron_cri_mat["cl_fec", 2],
                   ron_cri_mat["fec_urn", 2], ron_cri_mat["pct_fec", 2], NA_real_),
    units      = c("unitless", "years", "years",
                   "ng/mL", "years",
                   "unitless", "unitless", "unitless",
                   "ng/day", "mL/day",
                   "ng/day", "mL/day",
                   "unitless", "percent", "mL/kg"),
    fold_error = predicted / observed,
    notes      = c("1.5 L/day urine volume", "0.5-5 y post-cessation", "0.5-5 y post-cessation",
                   "Anchored to 150 ng/mL at 0.5 y", "0.5-4.4 y post-cessation",
                   "1.5 L/day urine volume", "1.5 L/day urine volume", "1.5 L/day urine volume",
                   sprintf("Evaluated at C=%.1f ng/mL", c_at_100),
                   sprintf("Evaluated at C=%.1f ng/mL", c_at_100),
                   sprintf("Evaluated at C=%.1f ng/mL", c_at_100),
                   sprintf("Evaluated at C=%.1f ng/mL", c_at_100),
                   "Instantaneous dFeces/dUrine", "Instantaneous % fecal",
                   "Age=40, BW=75 kg, HCT=0.45")
  )
)

dir.create(file.path("pfos", "evaluation"), recursive = TRUE, showWarnings = FALSE)
out_csv <- file.path("pfos", "evaluation", "external_evaluation_summary.csv")
readr::write_csv(summary_rows, out_csv)
cat("\nSaved external evaluation summary to", out_csv, "\n")

# ---- 5. Multi-panel evaluation figure ----------------------------------------
# Panel A: Xu et al. (2020) 5-round serum
pA_df <- xu_serum %>%
  select(time_days, median, p25, p75, pred_med, pred_lo, pred_hi)
pA <- ggplot(pA_df, aes(x = time_days)) +
  geom_ribbon(aes(ymin = pred_lo, ymax = pred_hi, fill = "Model band"), alpha = 0.2) +
  geom_line(aes(y = pred_med, colour = "Model Median"), linewidth = 1.0) +
  geom_errorbar(aes(ymin = p25, ymax = p75, colour = "Observed IQR"), width = 5, linewidth = 0.7) +
  geom_point(aes(y = median, colour = "Observed Median"), size = 2.4) +
  scale_colour_manual(values = c("Observed Median" = "#1b4f72", "Observed IQR" = "#1b4f72", "Model Median" = "#c0392b")) +
  scale_fill_manual(values = c("Model band" = "#e74c3c")) +
  labs(title = "A. Xu et al. (2020) Arvidsjaur Serum", x = "Days post-cessation", y = "Serum L-PFOS (ng/mL)", colour = NULL, fill = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")

# Panel B: Ronneby 0.5-4.4 y decline (using 200-draw 95% CrI)
ron_grid_cri <- t(apply(ron_draw_mat, 1, cri_bounds))
pB_df <- tibble(
  time_y   = ron_grid_y,
  pred_med = c_ron_grid,
  pred_lo  = ron_grid_cri[, 1],
  pred_hi  = ron_grid_cri[, 2]
)
li_pts <- tibble(time_y = c(0.5, 4.4), obs_gm = c(150, 63))
pB <- ggplot(pB_df, aes(x = time_y)) +
  geom_ribbon(aes(ymin = pred_lo, ymax = pred_hi, fill = "Model band"), alpha = 0.2) +
  geom_line(aes(y = pred_med, colour = "Model Median"), linewidth = 1.0) +
  geom_point(data = li_pts, aes(x = time_y, y = obs_gm, colour = "Li et al. (2022) GM"), size = 2.8) +
  scale_colour_manual(values = c("Li et al. (2022) GM" = "#1b4f72", "Model Median" = "#c0392b")) +
  scale_fill_manual(values = c("Model band" = "#e74c3c")) +
  labs(title = "B. Li et al. (2022) Ronneby Serum", x = "Years post-cessation", y = "Serum L-PFOS (ng/mL)", colour = NULL, fill = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")

# Panel C: Clearances & route split (Andersson 2025)
pC_df <- tibble(
  metric = factor(c("Renal CL\n(mL/day)", "Fecal CL\n(mL/day)", "Fecal/Urine\nRatio", "U/S Ratio\n(x1e4)"),
                  levels = c("Renal CL\n(mL/day)", "Fecal CL\n(mL/day)", "Fecal/Urine\nRatio", "U/S Ratio\n(x1e4)")),
  Observed  = c(0.9, 3.6, 4.1, 7.0),
  Predicted = c(cl_urn_mL_d, cl_fec_mL_d, fec_urn_100, us_21m * 1e4)
) %>%
  pivot_longer(c(Observed, Predicted), names_to = "Source", values_to = "Value")

pC <- ggplot(pC_df, aes(x = metric, y = Value, fill = Source)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("Observed" = "#1b4f72", "Predicted" = "#c0392b")) +
  labs(title = "C. Ronneby Clearances & Ratios", x = NULL, y = "Value (metric units)", fill = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")

# Combine via grid viewport
png(file.path("pfos", "evaluation", "external_evaluation_plots.png"), width = 13.5, height = 4.6, units = "in", res = 200)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3)))
print(pA, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
print(pC, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 3))
dev.off()
cat("Saved multi-panel evaluation figure to pfos/evaluation/external_evaluation_plots.png\n")
