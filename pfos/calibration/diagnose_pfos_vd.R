# diagnose_pfos_vd.R
# Phase 13B: Diagnose high volume of distribution / low plasma Cmax for PFOS.

suppressPackageStartupMessages({
  library(deSolve)
  library(MCSimMod)
  library(readxl)
  library(readr)
  library(stringr)
  library(tibble)
})

source(file.path("functions", "PartitionCoefficients.R"))
source(file.path("functions", "PS_Estimation.R"))
source(file.path("functions", "functions.R"))
source(file.path("pfos", "calibration", "assemble_base_params_pfos.R"))
# source(file.path("pfoa", "calibration", "assemble_base_params_pfoa.R")) # PFOA comparison disabled for PFOS-only repo
source(file.path("pfos", "model", "1763-23-1_pfos_ps.R"))
source(file.path("pfos", "model", "1763-23-1_pfos_eq.R"))

Age <- 67
BW  <- 82
HCT <- 0.467
Body <- list(BW = rep(NA_real_, Age), HCT = rep(NA_real_, Age))
Body$BW[Age]  <- BW
Body$HCT[Age] <- HCT

xlsx_path <- file.path("pfos", "calibration", "PHYSIOLOGICAL.xlsx")
base_pfos <- assemble_base_params_pfos(Age = Age, Body = Body, xlsx_path = xlsx_path)
# base_pfoa <- assemble_base_params_pfoa(Age = Age, Body = Body, xlsx_path = xlsx_path)

parms_pfos <- parameter_specification(base_pfos)
# parms_pfoa <- parameter_specification(base_pfoa)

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

dose_ug <- 3.78
events_df <- data.frame(
  var = "m_stomach", time = 0, value = dose_ug, method = "add", stringsAsFactors = FALSE
)

# ---- 1. Compartment mass breakdown at t = 2h, 24h, 450d --------------------
res_fit <- readRDS(file.path("pfos", "calibration", "deterministic_abraham_results.rds"))
p_fit <- base_pfos
p_fit[names(res_fit$best_nat)] <- unname(res_fit$best_nat)

times_diag <- c(0, 2, 24, 450 * 24)
out_diag <- as.data.frame(ode(
  y = ini_conds, times = times_diag, func = PBPK_equations,
  parms = parameter_specification(p_fit), method = "lsoda",
  events = list(data = events_df), rtol = 1e-8, atol = 1e-10
))

m_cols <- grep("^m_", colnames(out_diag), value = TRUE)
mass_tbl <- tibble(
  compartment = m_cols,
  ug_2h       = as.numeric(out_diag[out_diag$time == 2, m_cols]),
  pct_2h      = 100 * ug_2h / dose_ug,
  ug_24h      = as.numeric(out_diag[out_diag$time == 24, m_cols]),
  pct_24h     = 100 * ug_24h / dose_ug,
  ug_450d     = as.numeric(out_diag[out_diag$time == 450 * 24, m_cols]),
  pct_450d    = 100 * ug_450d / dose_ug
)
mass_tbl <- mass_tbl[order(-mass_tbl$pct_450d), ]

cat("=== 1. Compartment Mass Breakdown (Deterministic Best-Fit, 3.78 ug oral) ===\n")
cat(sprintf("C_pls_ven: t=2h: %.6f ug/L | t=24h: %.6f ug/L | t=450d: %.6f ug/L\n",
            out_diag$C_pls_ven[out_diag$time == 2],
            out_diag$C_pls_ven[out_diag$time == 24],
            out_diag$C_pls_ven[out_diag$time == 450 * 24]))
print(as.data.frame(mass_tbl), digits = 4, row.names = FALSE)

# ---- 2. PFOS K_* and theoretical steady-state Vd -----------------------------
k_names <- c(
  "Krbc", "K_GI", "K_liv", "K_pan", "K_spl", "K_thr", "K_kid", "K_adi",
  "K_bone", "K_brn", "K_gon", "K_hrt", "K_mus", "K_skin", "K_thy", "K_bre", "K_lung"
)

k_tbl <- tibble(
  partition = k_names,
  PFOS      = unname(parms_pfos[k_names])
  # PFOA      = unname(parms_pfoa[k_names]),
  # ratio_PFOS_PFOA = PFOS / PFOA
)
cat("\n=== 2. PFOS Partition Coefficients (fu=0.0045, BP=0.67) ===\n")
print(as.data.frame(k_tbl), digits = 4, row.names = FALSE)

calc_vd_L <- function(parms) {
  tissues <- c("GI", "liv", "pan", "spl", "thr", "kid", "adi", "bone",
               "brn", "gon", "hrt", "mus", "skin", "thy", "bre", "lung")
  v_pls_blood <- unname(parms["V_pls_art"] + parms["V_pls_ven"] + parms["V_pls_pv"])
  v_int_sum   <- sum(unname(parms[paste0("V_int_", tissues)]))
  v_rbc_sum   <- unname(parms["V_rbc_art"] + parms["V_rbc_ven"] + parms["V_rbc_pv"]) +
                 sum(unname(parms[paste0("V_rbc_", tissues)]))
  k_rbc       <- unname(parms["Krbc"])
  v_cell_k    <- sum(unname(parms[paste0("V_cell_", tissues)]) * unname(parms[paste0("K_", tissues)]))
  vd_L        <- v_pls_blood + v_int_sum + v_rbc_sum * k_rbc + v_cell_k
  c(vd_L = vd_L, vd_mL_kg = 1000 * vd_L / BW,
    v_pls_int_L = v_pls_blood + v_int_sum,
    v_rbc_eff_L = v_rbc_sum * k_rbc,
    v_cell_eff_L = v_cell_k)
}

vd_pfos <- calc_vd_L(parms_pfos)
# vd_pfoa <- calc_vd_L(parms_pfoa)
cat("\nTheoretical Equilibrium Vd Decomposition:\n")
cat(sprintf("  PFOS: Vd = %.3f L (%.1f mL/kg) [pls+int=%.2f L, rbc*Krbc=%.2f L, sum(V_cell*K)=%.2f L]\n",
            vd_pfos["vd_L"], vd_pfos["vd_mL_kg"],
            vd_pfos["v_pls_int_L"], vd_pfos["v_rbc_eff_L"], vd_pfos["v_cell_eff_L"]))
# cat(sprintf("  PFOA: Vd = %.3f L (%.1f mL/kg) [pls+int=%.2f L, rbc*Krbc=%.2f L, sum(V_cell*K)=%.2f L]\n",
#             vd_pfoa["vd_L"], vd_pfoa["vd_mL_kg"],
#             vd_pfoa["v_pls_int_L"], vd_pfoa["v_rbc_eff_L"], vd_pfoa["v_cell_eff_L"]))

# ---- 3. Sweep fu with PartitionCoefficients() recomputed (BP = 0.67) --------
fu_grid <- c(0.0005, 0.001, 0.002, 0.0045, 0.01)
sweep_rows <- lapply(fu_grid, function(fu_val) {
  pcs <- PartitionCoefficients(
    ion_type = 3, logP_octanol = 3.6, logP_vegoil = NULL,
    fu_plasma = fu_val, pKa_acid = -3.27, pKa_base = NULL, BP = 0.67
  )
  p_sw <- base_pfos
  p_sw["fu"] <- fu_val
  p_sw[names(pcs)] <- unlist(pcs)
  # Zero elimination to measure equilibrium plasma plateau
  p_sw[c("k_URN", "k_bile", "k_unabsorption", "SF1", "SF2")] <- 0
  parms_sw <- parameter_specification(p_sw)

  out_sw <- as.data.frame(ode(
    y = ini_conds, times = c(0, 450 * 24), func = PBPK_equations,
    parms = parms_sw, method = "lsoda",
    events = list(data = events_df), rtol = 1e-8, atol = 1e-10
  ))
  c_plat <- out_sw$C_pls_ven[nrow(out_sw)]
  vd_imp_L <- dose_ug / c_plat
  tibble(
    fu            = fu_val,
    K_liv         = pcs$K_liv,
    K_mus         = pcs$K_mus,
    K_adi         = pcs$K_adi,
    Krbc          = pcs$Krbc,
    C_pls_450d    = c_plat,
    implied_Vd_L  = vd_imp_L,
    implied_Vd_mL_kg = 1000 * vd_imp_L / BW
  )
})
sweep_df <- dplyr::bind_rows(sweep_rows)
cat("\n=== 3. fu Sweep (PartitionCoefficients recomputed, BP=0.67, zero elimination) ===\n")
print(as.data.frame(sweep_df), digits = 4, row.names = FALSE)
