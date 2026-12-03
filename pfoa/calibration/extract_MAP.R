# extract_MAP.R
#
# Run this locally, on the machine where BayesianCalibration1.rds and
# BayesianCalibrationInhalation.rds live (same environment PFOA_latest.R runs in -
# needs the BayesianTools package, already loaded there).
#
# Produces one small, named vector of calibrated PFOA parameters on the
# natural (model) scale - safe to send anywhere, no giant posterior objects.

library(BayesianTools)
library(jsonlite)

# macOS caps R at 16GB of vector memory by default (to stop the OS killing
# the whole process). The oral calibration object needs more than that to
# deserialize, so raise the cap before loading anything.
if (.Platform$OS.type == "unix" && Sys.info()[["sysname"]] == "Darwin") {
  mem.maxVSize(Inf)
}

# ---- 1. EDIT THESE TWO PATHS ------------------------------------------------
path_oral <- "BayesianCalibration1.rds"           # ~500MB, oral route
path_inh  <- "BayesianCalibrationInhalation.rds"  # inhalation route
# ------------------------------------------------------------------------------

# Parameter names, copied verbatim from PFOA_latest.R (lines 507 and 872) -
# the .rds files themselves only store generic "par 1", "par 2", ... labels
fit_par_names <- c(
  "k_Efflux_bile", "k_unabsorption", "k_absorption", "k_URN", "k_bile",
  "k_sto", "k_Feces", "K_diff_kid", "K_Efflux_kid", "SF1", "SF2", "fu",
  "sigma_serum", "sigma_urine", "sigma_fractions"
)
fit_par_names_inh <- c("f_abs", "f_dep")

cat("Loading oral calibration (this is the big one, may take a moment)...\n")
BayesianCalibration1 <- readRDS(path_oral)

cat("Loading inhalation calibration...\n")
BayesianCalibrationInhalation <- readRDS(path_inh)

# ---- 2. Extract MAP - comes back in LOG-SPACE (both were fit with log-uniform priors) ----
map_log_oral <- BayesianTools::MAP(BayesianCalibration1)$parametersMAP
names(map_log_oral) <- fit_par_names

map_log_inh <- BayesianTools::MAP(BayesianCalibrationInhalation)$parametersMAP
names(map_log_inh) <- fit_par_names_inh

# ---- 3. Back to natural scale (the units the model actually uses) ----
map_nat_oral <- exp(map_log_oral)
map_nat_inh  <- exp(map_log_inh)

# sigma_* are likelihood-noise terms used only during fitting - not model
# inputs, drop them before handing this to the PBPK model
noise_terms <- c("sigma_serum", "sigma_urine", "sigma_fractions")
model_params_oral <- map_nat_oral[setdiff(names(map_nat_oral), noise_terms)]

# ---- 4. Combine, print, save ----
pfoa_calibrated_params <- c(model_params_oral, map_nat_inh)

cat("\nCalibrated PFOA parameters (natural scale):\n")
print(pfoa_calibrated_params)

saveRDS(pfoa_calibrated_params, "pfoa_calibrated_params.rds")
write_json(as.list(pfoa_calibrated_params), "pfoa_calibrated_params.json",
           auto_unbox = TRUE, digits = 10)

cat("\nSaved: pfoa_calibrated_params.rds and pfoa_calibrated_params.json\n")
cat("The .json is the one worth sending over - it's a dozen-ish numbers, not megabytes.\n")
