# test_pfos_forward.R
# Phase 11 forward smoke test for PFOS (CAS 1763-23-1).
# Verifies deSolve and MCSimMod numerical parity, finiteness, and mass balance
# over a 450-day (10,800 h) simulation following a 10 ug oral bolus to m_stomach.

suppressPackageStartupMessages({
  library(deSolve)
  library(MCSimMod)
  library(readxl)
  library(readr)
  library(stringr)
  library(tibble)
})

# ---- 1. Load functions and PFOS model/parameters -----------------------------
source(file.path("functions", "PartitionCoefficients.R"))
source(file.path("functions", "PS_Estimation.R"))
source(file.path("functions", "functions.R"))
source(file.path("pfos", "calibration", "assemble_base_params_pfos.R"))
source(file.path("pfos", "model", "1763-23-1_pfos_ps.R"))
source(file.path("pfos", "model", "1763-23-1_pfos_eq.R"))

# ---- 2. Assemble PFOS parameters (Age = 67, BW = 82, HCT = 0.467) ------------
Age <- 67
Body <- list(BW = rep(NA_real_, Age), HCT = rep(NA_real_, Age))
Body$BW[Age]  <- 82
Body$HCT[Age] <- 0.467

xlsx_path <- file.path("pfos", "calibration", "PHYSIOLOGICAL.xlsx")
base_params <- assemble_base_params_pfos(Age = Age, Body = Body, xlsx_path = xlsx_path)
parms <- parameter_specification(base_params)

# ---- 3. Initial conditions, simulation grid, and oral bolus event ------------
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

dose_ug <- 10
times <- seq(0, 450 * 24, by = 24)  # 450 days in hours (daily output)
events <- data.frame(
  var    = "m_stomach",
  time   = 0,
  value  = dose_ug,
  method = "add",
  stringsAsFactors = FALSE
)

# ---- 4. Run deSolve ----------------------------------------------------------
out_desolve <- as.data.frame(ode(
  y      = ini_conds,
  times  = times,
  func   = PBPK_equations,
  parms  = parms,
  method = "lsoda",
  events = list(data = events),
  rtol   = 1e-8,
  atol   = 1e-10
))

# ---- 5. Run MCSimMod ---------------------------------------------------------
mod_string <- add_parameters2MCSim(
  file.path("pfos", "model", "1763-23-1_pfos_eq.model"),
  parameter_specification,
  base_params
)
pbpk_mod <- createModel(mString = mod_string)
pbpk_mod$loadModel()
pbpk_mod$updateY0(ini_conds)
out_mcsim <- as.data.frame(pbpk_mod$runModel(
  times  = times,
  events = list(data = events),
  rtol   = 1e-8,
  atol   = 1e-10
))

# ---- 6. Checks: finiteness, mass balance, and numerical parity ---------------
check_finite <- function(df, label) {
  mat <- as.matrix(df)
  n_bad <- sum(!is.finite(mat))
  cat(sprintf("[%s] Non-finite (NA/NaN/Inf) entries: %d\n", label, n_bad))
  if (n_bad > 0) stop(sprintf("%s produced non-finite values!", label))
}

check_mass_balance <- function(df, dose, label) {
  m_cols <- grep("^m_", colnames(df), value = TRUE)
  total_mass <- rowSums(df[, m_cols, drop = FALSE])
  # At t = 0, deSolve/MCSimMod may record pre-event state (0) before applying
  # the t = 0 add event; check mass conservation across all t > 0.
  post_idx <- df$time > 0
  abs_err <- abs(total_mass[post_idx] - dose)
  max_abs_err <- max(abs_err)
  max_rel_err <- max_abs_err / dose
  cat(sprintf("[%s] Mass balance (t > 0) max |total - %.1f| = %.6e ug (rel = %.6e) [t=0 total = %.1f]\n",
              label, dose, max_abs_err, max_rel_err, total_mass[1]))
  if (max_rel_err > 1e-6) {
    stop(sprintf("%s mass balance error exceeded 1e-6!", label))
  }
  list(max_abs_err = max_abs_err, max_rel_err = max_rel_err)
}

check_finite(out_desolve, "deSolve")
check_finite(out_mcsim,   "MCSimMod")

mb_desolve <- check_mass_balance(out_desolve, dose_ug, "deSolve")
mb_mcsim   <- check_mass_balance(out_mcsim,   dose_ug, "MCSimMod")

# Parity on C_pls_ven, m_URN, m_Feces
# Use relative difference where magnitude > 1e-12 to avoid division by ~0 at t=0
parity_vars <- c("C_pls_ven", "m_URN", "m_Feces")
max_rel_diffs <- numeric(length(parity_vars))
names(max_rel_diffs) <- parity_vars

cat("\n--- deSolve vs MCSimMod Parity ---\n")
for (v in parity_vars) {
  a <- out_desolve[[v]]
  b <- out_mcsim[[v]]
  abs_diff <- abs(a - b)
  denom <- pmax(abs(a), abs(b))
  rel_diff <- ifelse(denom > 1e-12, abs_diff / denom, abs_diff)
  max_abs <- max(abs_diff)
  max_rel <- max(rel_diff)
  max_rel_diffs[v] <- max_rel
  cat(sprintf("  %-10s max_abs_diff = %.6e | max_rel_diff = %.6e\n",
              v, max_abs, max_rel))
  if (max_rel > 1e-4) {
    stop(sprintf("Parity check failed for %s (max_rel_diff = %.6e > 1e-4)", v, max_rel))
  }
}

# ---- 7. Summary metrics ------------------------------------------------------
peak_idx <- which.max(out_desolve$C_pls_ven)
peak_c   <- out_desolve$C_pls_ven[peak_idx]
peak_t_h <- out_desolve$time[peak_idx]
day450_idx <- nrow(out_desolve)
day450_c   <- out_desolve$C_pls_ven[day450_idx]
day450_urn <- out_desolve$m_URN[day450_idx]
day450_fec <- out_desolve$m_Feces[day450_idx]

cat("\n--- Forward Simulation Summary (10 ug oral bolus, 450 days) ---\n")
cat(sprintf("Peak C_pls_ven:    %.6f ug/L at t = %.0f h (day %.1f)\n",
            peak_c, peak_t_h, peak_t_h / 24))
cat(sprintf("Day-450 C_pls_ven: %.6f ug/L at t = %.0f h\n",
            day450_c, out_desolve$time[day450_idx]))
cat(sprintf("Day-450 m_URN:     %.6f ug | m_Feces: %.6f ug\n",
            day450_urn, day450_fec))
cat("ALL SMOKE TEST CHECKS PASSED.\n")
