# run_calibration_abraham.R
# OS-portable BayesianTools (DEzs) MCMC calibration for PFOS on Abraham et al. (2024)
# using Model 3B (k_absorption, k_URN, k_bile, sigma_plasma) with fu = 0.0045 fixed,
# Option B Rodgers & Rowland (2006) alignment, and Andersson et al. (2025)
# faecal/urinary route constraint (m_Feces / m_URN = 4.1, log-SD = 0.25).
#
# Usage:
#   Rscript pfos/calibration/run_calibration_abraham.R [--iter 50000] [--chains 3] [--seed 20261204] [--out-dir pfos/calibration/mcmc_abraham]

suppressPackageStartupMessages({
  library(deSolve)
  library(MCSimMod)
  library(BayesianTools)
  library(coda)
  library(readxl)
  library(readr)
  library(stringr)
  library(tibble)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- 1. Parse CLI arguments --------------------------------------------------
parse_cli <- function(args) {
  cfg <- list(
    iter    = 50000L,
    chains  = 3L,
    seed    = 20261204L,
    out_dir = file.path("pfos", "calibration", "mcmc_abraham")
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[i]
    if (i == length(args)) stop("Missing value for argument: ", key)
    val <- args[i + 1L]
    if (key == "--iter") {
      cfg$iter <- as.integer(val)
    } else if (key == "--chains") {
      cfg$chains <- as.integer(val)
    } else if (key == "--seed") {
      cfg$seed <- as.integer(val)
    } else if (key == "--out-dir") {
      cfg$out_dir <- val
    } else {
      stop("Unknown argument: ", key)
    }
    i <- i + 2L
  }
  cfg
}

cfg <- parse_cli(commandArgs(trailingOnly = TRUE))
set.seed(cfg$seed)
dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("PFOS Abraham MCMC | iter=%d | chains=%d | seed=%d | out_dir=%s\n",
            cfg$iter, cfg$chains, cfg$seed, cfg$out_dir))

# ---- 2. Load model, functions, and base PFOS parameters ----------------------
Sys.setenv("SHLIB_CFLAGS" = "-O3")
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

# ---- 3. Load Abraham et al. (2024) plasma data -------------------------------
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

# ---- 4. Priors & Log-Likelihood ----------------------------------------------
par_names <- c("log10_k_absorption", "log10_k_URN", "log10_k_bile", "sigma_plasma")
lower <- c(
  log10_k_absorption = log10(1e-4),
  log10_k_URN        = log10(1e-8),
  log10_k_bile       = log10(1e-6),
  sigma_plasma       = 0.02
)
upper <- c(
  log10_k_absorption = log10(50),
  log10_k_URN        = log10(0.06),
  log10_k_bile       = log10(1e5),
  sigma_plasma       = 1.0
)

run_sim <- function(k_absorption, k_URN, k_bile) {
  p <- base_params
  p["k_absorption"] <- k_absorption
  p["k_URN"]        <- k_URN
  p["k_bile"]       <- k_bile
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

loglik_single <- function(par_vec) {
  if (any(!is.finite(par_vec)) || any(par_vec < lower) || any(par_vec > upper)) {
    return(-1e10)
  }
  k_absorption <- 10^par_vec[1]
  k_URN        <- 10^par_vec[2]
  k_bile       <- 10^par_vec[3]
  sigma_plasma <- par_vec[4]

  sim <- run_sim(k_absorption, k_URN, k_bile)
  if (is.null(sim)) return(-1e10)

  pred <- sim$C_pls_ven[obs_idx]
  urn  <- sim$m_URN[nrow(sim)]
  fec  <- sim$m_Feces[nrow(sim)]

  if (any(!is.finite(pred)) || any(pred <= 0) ||
      !is.finite(urn) || !is.finite(fec) || urn <= 0 || fec <= 0) {
    return(-1e10)
  }

  ll_plasma <- sum(dnorm(log(obs_df$C_plasma_ug_L), mean = log(pred), sd = sigma_plasma, log = TRUE))
  ll_route  <- dnorm(log(fec / urn), mean = log(4.1), sd = 0.25, log = TRUE)
  ll_plasma + ll_route
}

loglik_bt <- function(par) {
  if (is.matrix(par)) apply(par, 1, loglik_single) else loglik_single(par)
}

# ---- 5. Run DEzs MCMC --------------------------------------------------------
t0 <- proc.time()
bayes_setup <- BayesianTools::createBayesianSetup(
  likelihood = loglik_bt,
  lower      = lower,
  upper      = upper,
  names      = par_names
)

mcmc_out <- BayesianTools::runMCMC(
  bayesianSetup = bayes_setup,
  sampler       = "DEzs",
  settings      = list(iterations = cfg$iter, nrChains = cfg$chains)
)
elapsed_s <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("MCMC completed in %.2f s\n", elapsed_s))

saveRDS(mcmc_out, file.path(cfg$out_dir, "mcmc_abraham_result.rds"))

# ---- 6. Posterior summary & diagnostics --------------------------------------
coda_list <- BayesianTools::getSample(mcmc_out, coda = TRUE)
n_chain_rows <- nrow(as.matrix(coda_list[[1]]))
burn_start <- max(1L, floor(n_chain_rows * 0.5) + 1L)
post_coda <- window(coda_list, start = burn_start)
post_mat  <- as.matrix(post_coda)

rhat_vals <- tryCatch({
  gd <- coda::gelman.diag(post_coda, autoburnin = FALSE, multivariate = FALSE)
  gd$psrf[, "Point est."]
}, error = function(e) rep(NA_real_, length(par_names)))

map_vec <- tryCatch({
  m <- BayesianTools::MAP(mcmc_out)$parametersMAP
  as.numeric(m[1:4])
}, error = function(e) rep(NA_real_, length(par_names)))

summary_tbl <- tibble(
  parameter = par_names,
  mean      = colMeans(post_mat),
  median    = apply(post_mat, 2, median),
  q025      = apply(post_mat, 2, quantile, probs = 0.025),
  q975      = apply(post_mat, 2, quantile, probs = 0.975),
  MAP       = map_vec,
  Rhat      = unname(rhat_vals),
  nat_median = c(10^median(post_mat[, 1]), 10^median(post_mat[, 2]),
                 10^median(post_mat[, 3]), median(post_mat[, 4])),
  nat_q025   = c(10^quantile(post_mat[, 1], 0.025), 10^quantile(post_mat[, 2], 0.025),
                 10^quantile(post_mat[, 3], 0.025), quantile(post_mat[, 4], 0.025)),
  nat_q975   = c(10^quantile(post_mat[, 1], 0.975), 10^quantile(post_mat[, 2], 0.975),
                 10^quantile(post_mat[, 3], 0.975), quantile(post_mat[, 4], 0.975))
)
readr::write_csv(summary_tbl, file.path(cfg$out_dir, "mcmc_abraham_summary.csv"))
print(as.data.frame(summary_tbl), digits = 4, row.names = FALSE)

# ---- 7. Posterior Predictive Check (PPC) plot --------------------------------
n_ppc <- min(200L, nrow(post_mat))
ppc_idx <- sample.int(nrow(post_mat), size = n_ppc)
ppc_mat <- matrix(NA_real_, nrow = n_ppc, ncol = length(obs_idx))

for (k in seq_len(n_ppc)) {
  row_k <- post_mat[ppc_idx[k], ]
  sim_k <- run_sim(10^row_k[1], 10^row_k[2], 10^row_k[3])
  if (!is.null(sim_k)) {
    ppc_mat[k, ] <- sim_k$C_pls_ven[obs_idx]
  }
}

ppc_q <- tibble(
  time_d = obs_df$time_d,
  time_h = obs_df$time_h,
  obs    = obs_df$C_plasma_ug_L,
  med    = apply(ppc_mat, 2, median, na.rm = TRUE),
  lo95   = apply(ppc_mat, 2, quantile, probs = 0.025, na.rm = TRUE),
  hi95   = apply(ppc_mat, 2, quantile, probs = 0.975, na.rm = TRUE)
)

ppc_plot_df <- dplyr::bind_rows(
  ppc_q %>% mutate(panel = "Linear Time (days)", x_val = time_d),
  ppc_q %>% mutate(panel = "Log10 Time (hours)", x_val = log10(time_h))
)
ppc_plot_df$panel <- factor(ppc_plot_df$panel, levels = c("Linear Time (days)", "Log10 Time (hours)"))

p_ppc <- ggplot(ppc_plot_df, aes(x = x_val)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95, fill = "95% CrI"), alpha = 0.25) +
  geom_line(aes(y = med, colour = "Posterior Median"), linewidth = 0.9) +
  geom_point(aes(y = obs, colour = "Observed"), size = 1.6, alpha = 0.85) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  scale_colour_manual(values = c("Observed" = "#1b4f72", "Posterior Median" = "#c0392b")) +
  scale_fill_manual(values = c("95% CrI" = "#e74c3c")) +
  labs(
    title = "PFOS Abraham et al. (2024) MCMC Posterior Predictive Check",
    subtitle = sprintf("DEzs (%d iter x %d chains; n_ppc=%d)", cfg$iter, cfg$chains, n_ppc),
    x = "Time (days | log10 hours)",
    y = "Plasma 13C4-PFOS (ug/L)",
    colour = NULL, fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

ggsave(file.path(cfg$out_dir, "mcmc_abraham_ppc.png"), p_ppc, width = 11, height = 4.8, dpi = 200)

# ---- 8. Trace plots ----------------------------------------------------------
trace_df <- dplyr::bind_rows(lapply(seq_along(post_coda), function(ch) {
  m <- as.data.frame(as.matrix(post_coda[[ch]]))
  m$step  <- seq_len(nrow(m))
  m$chain <- factor(ch)
  m
})) %>%
  pivot_longer(cols = all_of(par_names), names_to = "parameter", values_to = "value")

p_trace <- ggplot(trace_df, aes(x = step, y = value, colour = chain)) +
  geom_line(alpha = 0.75, linewidth = 0.4) +
  facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
  labs(
    title = "PFOS Abraham MCMC Trace Plots (Post-Burnin)",
    x = "Sample index (post-burnin)", y = "Parameter value", colour = "Chain"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

ggsave(file.path(cfg$out_dir, "mcmc_abraham_traces.png"), p_trace, width = 10, height = 6, dpi = 200)
cat(sprintf("Saved all MCMC outputs to %s\n", cfg$out_dir))
