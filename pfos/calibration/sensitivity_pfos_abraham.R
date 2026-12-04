# sensitivity_pfos_abraham.R
# Local Normalized Sensitivity Coefficient (NSC) & plasma Jacobian collinearity
# analysis for all 11 PFOS kinetic parameters on Abraham et al. (2024)
# (3.78 ug oral bolus, Age = 67, BW = 82 kg, HCT = 0.467, fu = 0.0045 fixed,
# Option B R&R alignment active).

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

# ---- 2. Observation times & dosing event -------------------------------------
obs_all <- readr::read_csv(
  file.path("pfos", "data", "abraham_2024_pfos_plasma.csv"),
  show_col_types = FALSE
)
obs_df <- obs_all[obs_all$C_plasma_ug_L > 0, ]
times_eval <- sort(unique(c(0, obs_df$time_h)))
obs_idx    <- match(obs_df$time_h, times_eval)

idx_2h    <- match(2, times_eval)
idx_24h   <- match(24, times_eval)
idx_450d  <- match(450 * 24, times_eval)
stopifnot(!is.na(idx_2h), !is.na(idx_24h), !is.na(idx_450d))

events_df <- data.frame(
  var = "m_stomach", time = 0, value = 3.78, method = "add", stringsAsFactors = FALSE
)

run_sim <- function(par_nat_named) {
  p <- base_params
  p[names(par_nat_named)] <- unname(par_nat_named)
  pbpk_mod$updateParms(parameter_specification(p))
  pbpk_mod$updateY0(ini_conds)
  as.data.frame(pbpk_mod$runModel(
    times  = times_eval,
    events = list(data = events_df),
    rtol   = 1e-8,
    atol   = 1e-10
  ))
}

extract_5_outputs <- function(sim) {
  c(
    C_pls_2h     = sim$C_pls_ven[idx_2h],
    C_pls_24h    = sim$C_pls_ven[idx_24h],
    C_pls_450d   = sim$C_pls_ven[idx_450d],
    m_URN_450d   = sim$m_URN[idx_450d],
    m_Feces_450d = sim$m_Feces[idx_450d]
  )
}

# ---- 3. Two operating points: Base & R&R-aligned deterministic best-fit ------
fit_par_names <- c(
  "k_Efflux_bile", "k_unabsorption", "k_absorption", "k_URN", "k_bile",
  "k_sto", "k_Feces", "K_diff_kid", "K_Efflux_kid", "SF1", "SF2"
)

pt_base <- base_params[fit_par_names]
best_tbl <- readr::read_csv(
  file.path("pfos", "calibration", "deterministic_abraham_params_rr_aligned.csv"),
  show_col_types = FALSE
)
pt_best <- setNames(best_tbl$fitted, best_tbl$parameter)[fit_par_names]

compute_nsc_point <- function(par_vec, label, delta = 0.10) {
  sim0 <- run_sim(par_vec)
  y0   <- extract_5_outputs(sim0)
  c89_0 <- sim0$C_pls_ven[obs_idx]

  jac_89 <- matrix(0, nrow = length(obs_idx), ncol = length(fit_par_names),
                   dimnames = list(NULL, fit_par_names))
  rows <- vector("list", length(fit_par_names))

  for (j in seq_along(fit_par_names)) {
    pname <- fit_par_names[j]
    p_plus  <- par_vec; p_plus[pname]  <- par_vec[pname] * (1 + delta)
    p_minus <- par_vec; p_minus[pname] <- par_vec[pname] * (1 - delta)

    sim_p <- run_sim(p_plus)
    sim_m <- run_sim(p_minus)
    yp <- extract_5_outputs(sim_p)
    ym <- extract_5_outputs(sim_m)

    nsc <- ifelse(abs(y0) > 1e-15, ((yp - ym) / (2 * delta)) / y0, 0.0)
    jac_89[, j] <- ((sim_p$C_pls_ven[obs_idx] - sim_m$C_pls_ven[obs_idx]) / (2 * delta)) / c89_0

    rows[[j]] <- tibble(
      operating_point = label,
      parameter       = pname,
      value           = unname(par_vec[pname]),
      C_pls_2h        = unname(nsc["C_pls_2h"]),
      C_pls_24h       = unname(nsc["C_pls_24h"]),
      C_pls_450d      = unname(nsc["C_pls_450d"]),
      m_URN_450d      = unname(nsc["m_URN_450d"]),
      m_Feces_450d    = unname(nsc["m_Feces_450d"]),
      max_abs_plasma  = max(abs(nsc[c("C_pls_2h", "C_pls_24h", "C_pls_450d")])),
      max_abs_excr    = max(abs(nsc[c("m_URN_450d", "m_Feces_450d")]))
    )
  }

  list(nsc = dplyr::bind_rows(rows), jac_89 = jac_89)
}

res_base <- compute_nsc_point(pt_base, "base")
res_best <- compute_nsc_point(pt_best, "best_fit")

nsc_all <- dplyr::bind_rows(res_base$nsc, res_best$nsc)
readr::write_csv(nsc_all, file.path("pfos", "calibration", "sensitivity_pfos_abraham.csv"))

cat("=== NSC Table at BASE Operating Point (sorted by max |NSC| on plasma) ===\n")
base_ranked <- res_base$nsc %>% arrange(desc(max_abs_plasma))
print(as.data.frame(base_ranked[, c("parameter", "C_pls_2h", "C_pls_24h", "C_pls_450d", "m_URN_450d", "m_Feces_450d", "max_abs_plasma", "max_abs_excr")]),
      digits = 3, row.names = FALSE)

cat("\n=== NSC Table at BEST-FIT Operating Point (sorted by max |NSC| on plasma) ===\n")
best_ranked <- res_best$nsc %>% arrange(desc(max_abs_plasma))
print(as.data.frame(best_ranked[, c("parameter", "C_pls_2h", "C_pls_24h", "C_pls_450d", "m_URN_450d", "m_Feces_450d", "max_abs_plasma", "max_abs_excr")]),
      digits = 3, row.names = FALSE)

# ---- 4. Plasma Jacobian SVD & Collinearity Check (Base Point, 89x11) --------
S <- res_base$jac_89
sv <- svd(S)
cat("\n=== Plasma Jacobian (89 x 11) SVD at Base Point ===\n")
cat("Singular values:\n")
print(signif(sv$d, 4))
cat(sprintf("Condition number (sigma_1 / sigma_11): %.3e\n", sv$d[1] / sv$d[length(sv$d)]))

col_norms <- sqrt(colSums(S^2))
cat("\nColumn L2 norms (overall plasma sensitivity across 89 points):\n")
print(sort(signif(col_norms, 4), decreasing = TRUE))

# Pairwise cosine similarity among parameters with non-negligible norm
S_unit <- sweep(S, 2, pmax(col_norms, 1e-15), "/")
cos_mat <- abs(t(S_unit) %*% S_unit)
pair_rows <- list()
k <- 0L
for (i in 1:(length(fit_par_names) - 1)) {
  for (j in (i + 1):length(fit_par_names)) {
    k <- k + 1L
    pair_rows[[k]] <- tibble(
      param_1 = fit_par_names[i],
      param_2 = fit_par_names[j],
      abs_cos = cos_mat[i, j],
      norm_1  = col_norms[i],
      norm_2  = col_norms[j]
    )
  }
}
pairs_df <- dplyr::bind_rows(pair_rows) %>%
  arrange(desc(abs_cos))

cat("\nTop 10 Collinear Parameter Pairs (|cos(theta)| on 89-point plasma Jacobian):\n")
print(as.data.frame(head(pairs_df, 10)), digits = 4, row.names = FALSE)

# ---- 5. Heatmap of |NSC| at Base Point ---------------------------------------
heat_df <- res_base$nsc %>%
  select(parameter, C_pls_2h, C_pls_24h, C_pls_450d, m_URN_450d, m_Feces_450d) %>%
  pivot_longer(-parameter, names_to = "output", values_to = "nsc") %>%
  mutate(
    abs_nsc = abs(nsc),
    log_abs = log10(abs_nsc + 1e-6),
    label   = ifelse(abs_nsc >= 1e-3, sprintf("%.2f", nsc),
              ifelse(abs_nsc >= 1e-6, sprintf("%.1e", nsc), "~0")),
    parameter = factor(parameter, levels = rev(base_ranked$parameter)),
    output = factor(output,
      levels = c("C_pls_2h", "C_pls_24h", "C_pls_450d", "m_URN_450d", "m_Feces_450d"),
      labels = c("Plasma 2 h", "Plasma 24 h", "Plasma 450 d", "Urine 450 d", "Feces 450 d")
    )
  )

p_heat <- ggplot(heat_df, aes(x = output, y = parameter, fill = log_abs)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 3.0) +
  scale_fill_gradient2(
    low = "#f7fbff", mid = "#6baed6", high = "#08306b",
    midpoint = -2.5,
    name = "log10(|NSC| + 1e-6)"
  ) +
  labs(
    title = "PFOS Local Normalized Sensitivity Coefficients (Base Point, Option B)",
    subtitle = "Central finite differences (+/-10%); cells show signed NSC",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    panel.grid  = element_blank()
  )

fig_path <- file.path("Figures", "pfos_sensitivity_abraham.png")
ggsave(fig_path, p_heat, width = 9.0, height = 5.5, dpi = 200)
cat(sprintf("\nSaved sensitivity heatmap to %s\n", fig_path))
