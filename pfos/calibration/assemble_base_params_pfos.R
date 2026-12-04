# assemble_base_params_pfos.R
#
# Forward-run base parameter assembly for PFOS (CAS 1763-23-1), adapted from
# pfoa/calibration/assemble_base_params_pfoa.R (pbpk-modelling@e1dc074).
# Physiological reads and non-transporter literals are preserved verbatim from
# the PFOA baseline; PFOS-specific physicochemical, partitioning, and human
# transporter kinetics carry inline provenance comments.
#
# Assembly order matters:
#   1. MW, fu          - needed by km_* block and PartitionCoefficients()
#   2. xlsx reads       - independent of the above
#   3. V_*, k_SA, kvoid, SF1/SF2, rate constants - independent literals
#   4. km_*/vmax_*      - depends on MW (step 1)
#   5. PartitionCoefficients() - depends on fu (step 1)
#   6. permeability_estimator() - depends on MW (step 1)
#   7. f_abs/f_dep defaults - set AFTER the main params vector is built.
#
# Requires: functions/PartitionCoefficients.R and functions/PS_Estimation.R
# sourced beforehand (defines PartitionCoefficients() and
# permeability_estimator()).

assemble_base_params_pfos <- function(Age, Body, xlsx_path) {

  # --- Step 1: MW, fu (must come before km_*/vmax_* and PartitionCoefficients) ---
  MW <- 500.13  # g/mol; PFOS acid form (CAS 1763-23-1, C8HF17O3S)
  fu <- 0.0045  # unitless; human fup (Smeltz et al. 2023 via Abraham et al. 2024 Table 4)

  # --- Step 2: xlsx reads ---
  CardiacOutputFractions   <- readxl::read_xlsx(xlsx_path, sheet = "% cardiac output")
  OrganFractions           <- readxl::read_xlsx(xlsx_path, sheet = "OrganFractions")
  physiological_parameters <- readxl::read_xlsx(xlsx_path, sheet = "INTEGRA 2.0")

  # Sheet 1: cardiac output fractions (hardcoded to "Males" column - see flags doc)
  # NOTE: Q_thy <- "Lymph nodes" row, Q_hrt <- "Coronary tissue" row (label
  # mismatch vs sheet 2, preserved as-is).
  Q_sto  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Stomach and oesophagus"), "Males"]))
  Q_sin  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Small intestine"), "Males"]))
  Q_lin  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Large intestine"), "Males"]))
  Q_pan  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Pancreas"), "Males"]))
  Q_spl  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Spleen"), "Males"]))
  Q_liv  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Liver"), "Males"]))
  Q_thr  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Thyroid"), "Males"]))
  Q_kid  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Kidneys"), "Males"]))
  Q_adi  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Adipose"), "Males"]))
  Q_brm  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Red Marrow"), "Males"]))
  Q_btb  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Trabecular bone"), "Males"]))
  Q_bcb  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Cortical bone"), "Males"]))
  Q_bos  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Other skeleton"), "Males"]))
  Q_brn  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Brain"), "Males"]))
  Q_gon  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Gonads"), "Males"]))
  Q_hrt  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Coronary tissue"), "Males"]))
  Q_mus  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skeletal muscle"), "Males"]))
  Q_skin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skin"), "Males"]))
  Q_thy  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Lymph nodes"), "Males"]))
  Q_bre  <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Breast"), "Males"]))

  # Sheet 2: organ fractions
  f_vas_GI <- OrganFractions$Vascular[OrganFractions$Tissue == "GI Tract"]
  f_int_GI <- OrganFractions$Interstitial[OrganFractions$Tissue == "GI Tract"]
  f_cell_GI <- OrganFractions$Cellular[OrganFractions$Tissue == "GI Tract"]
  f_vas_liv <- OrganFractions$Vascular[OrganFractions$Tissue == "Liver"]
  f_int_liv <- OrganFractions$Interstitial[OrganFractions$Tissue == "Liver"]
  f_cell_liv <- OrganFractions$Cellular[OrganFractions$Tissue == "Liver"]
  f_vas_pan <- OrganFractions$Vascular[OrganFractions$Tissue == "Pancreas"]
  f_int_pan <- OrganFractions$Interstitial[OrganFractions$Tissue == "Pancreas"]
  f_cell_pan <- OrganFractions$Cellular[OrganFractions$Tissue == "Pancreas"]
  f_vas_spl <- OrganFractions$Vascular[OrganFractions$Tissue == "Spleen"]
  f_int_spl <- OrganFractions$Interstitial[OrganFractions$Tissue == "Spleen"]
  f_cell_spl <- OrganFractions$Cellular[OrganFractions$Tissue == "Spleen"]
  f_vas_thr <- OrganFractions$Vascular[OrganFractions$Tissue == "Thyroid"]
  f_int_thr <- OrganFractions$Interstitial[OrganFractions$Tissue == "Thyroid"]
  f_cell_thr <- OrganFractions$Cellular[OrganFractions$Tissue == "Thyroid"]
  f_vas_kid <- OrganFractions$Vascular[OrganFractions$Tissue == "Kidneys"]
  f_int_kid <- OrganFractions$Interstitial[OrganFractions$Tissue == "Kidneys"]
  f_cell_kid <- OrganFractions$Cellular[OrganFractions$Tissue == "Kidneys"]
  f_vas_adi <- OrganFractions$Vascular[OrganFractions$Tissue == "Adipose"]
  f_int_adi <- OrganFractions$Interstitial[OrganFractions$Tissue == "Adipose"]
  f_cell_adi <- OrganFractions$Cellular[OrganFractions$Tissue == "Adipose"]
  f_vas_bone <- OrganFractions$Vascular[OrganFractions$Tissue == "Bones"]
  f_int_bone <- OrganFractions$Interstitial[OrganFractions$Tissue == "Bones"]
  f_cell_bone <- OrganFractions$Cellular[OrganFractions$Tissue == "Bones"]
  f_vas_brn <- OrganFractions$Vascular[OrganFractions$Tissue == "Brain"]
  f_int_brn <- OrganFractions$Interstitial[OrganFractions$Tissue == "Brain"]
  f_cell_brn <- OrganFractions$Cellular[OrganFractions$Tissue == "Brain"]
  f_vas_gon <- OrganFractions$Vascular[OrganFractions$Tissue == "Gonads"]
  f_int_gon <- OrganFractions$Interstitial[OrganFractions$Tissue == "Gonads"]
  f_cell_gon <- OrganFractions$Cellular[OrganFractions$Tissue == "Gonads"]
  f_vas_hrt <- OrganFractions$Vascular[OrganFractions$Tissue == "Heart"]
  f_int_hrt <- OrganFractions$Interstitial[OrganFractions$Tissue == "Heart"]
  f_cell_hrt <- OrganFractions$Cellular[OrganFractions$Tissue == "Heart"]
  f_vas_mus <- OrganFractions$Vascular[OrganFractions$Tissue == "Muscle"]
  f_int_mus <- OrganFractions$Interstitial[OrganFractions$Tissue == "Muscle"]
  f_cell_mus <- OrganFractions$Cellular[OrganFractions$Tissue == "Muscle"]
  f_vas_skin <- OrganFractions$Vascular[OrganFractions$Tissue == "Skin"]
  f_int_skin <- OrganFractions$Interstitial[OrganFractions$Tissue == "Skin"]
  f_cell_skin <- OrganFractions$Cellular[OrganFractions$Tissue == "Skin"]
  f_vas_thy <- OrganFractions$Vascular[OrganFractions$Tissue == "Thymus"]
  f_int_thy <- OrganFractions$Interstitial[OrganFractions$Tissue == "Thymus"]
  f_cell_thy <- OrganFractions$Cellular[OrganFractions$Tissue == "Thymus"]
  f_vas_bre <- OrganFractions$Vascular[OrganFractions$Tissue == "Breast"]
  f_int_bre <- OrganFractions$Interstitial[OrganFractions$Tissue == "Breast"]
  f_cell_bre <- OrganFractions$Cellular[OrganFractions$Tissue == "Breast"]
  f_vas_lung <- OrganFractions$Vascular[OrganFractions$Tissue == "Lungs"]
  f_int_lung <- OrganFractions$Interstitial[OrganFractions$Tissue == "Lungs"]
  f_cell_lung <- OrganFractions$Cellular[OrganFractions$Tissue == "Lungs"]

  # Sheet 3: INTEGRA 2.0
  liver_density_full <- c(
    as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "liver_density")]),
    as.numeric(physiological_parameters$stddev[which(physiological_parameters$`Parameter name` == "liver_density")]),
    as.numeric(physiological_parameters$Min[which(physiological_parameters$`Parameter name` == "liver_density")]),
    as.numeric(physiological_parameters$Max[which(physiological_parameters$`Parameter name` == "liver_density")])
  )
  liver_density <- liver_density_full[1]  # only the value element survives downstream - confirmed via repo-wide trace
  GFR <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "GRFC_males")])  # hardcoded to males row
  hepatocytes_gLiver <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "hepatocytes_gLiver")])
  protein_hepatocytes <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "protein_hepatocytes")])
  PTCs_gKidney <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "PTCs_gKidney")])
  kidney_density <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "kidney_density")])
  a_ptc <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "a_ptc")])
  protein_PTCs <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "protein_PTCs")])

  # --- Step 3: independent literals ---
  Q_TOT_coef1 <- 60 * 0.2519
  Q_TOT_coef2 <- 0.7609

  V_art  <- 0.691
  V_ven  <- 0.691
  V_GI   <- 1.737
  V_pv   <- 1.037
  V_liv  <- 2.357
  V_pan  <- 0.00148
  V_spl  <- 0.0021
  V_thr  <- 0.000274
  V_kid  <- 0.438
  V_adi  <- 14.360
  V_bone <- 11.818
  V_brn  <- 1.508
  V_gon  <- 0.040
  V_hrt  <- 0.417
  V_mus  <- 32.338
  V_skin <- 0.600
  V_thy  <- 0.02439024
  V_bre  <- 0.000342 / (1 + exp(-1.42 * 25 + 20.1))  # age=25 hardcoded - flagged for researcher, not fixed here
  V_lung <- 1.294
  V_GFR  <- 0.0004

  k_SA  <- 950000
  kvoid <- 1.5 / 24  # daily urine volume rate (L/hr)

  SF1 <- 0.008
  SF2 <- 0.005

  k_Efflux_bile  <- 0.195
  k_unabsorption <- 6E-07
  k_absorption   <- 3
  k_derm_abs     <- 0.212 / 24
  F_abs          <- 0.016368  # dermal-route fraction, distinct from f_abs (inhalation route, set below)
  k_URN          <- 0.06
  k_bile         <- 0.0035
  k_sto          <- 2
  k_Feces        <- 1.40
  K_diff_kid     <- 0.001
  K_Efflux_kid   <- 1.05

  # --- Step 4: km_*/vmax_* (depends on MW) ---
  # Liver uptake transporters — Zhao et al. (2017) Toxicol Sci 156(1):84-95, Table 3
  km_OATP1B1   <- c(23, 6) * MW          # uM * MW -> ug/L
  vmax_OATP1B1 <- c(800, 70)             # 0.80 +/- 0.07 nmol/min/mg -> pmol/min/mg
  km_OATP1B3   <- c(32, 19) * MW         # uM * MW -> ug/L
  vmax_OATP1B3 <- c(1020, 240)           # 1.02 +/- 0.24 nmol/min/mg -> pmol/min/mg
  km_OATP2B1   <- c(48, 19) * MW         # uM * MW -> ug/L
  vmax_OATP2B1 <- c(4730, 650)           # 4.73 +/- 0.65 nmol/min/mg -> pmol/min/mg
  # Liver NTCP — Zhao et al. (2015) Toxicol Sci 146(2):363-373, Table 2
  km_NTCP      <- c(130, 32.9) * MW      # uM * MW -> ug/L
  vmax_NTCP    <- c(30700, 3200)         # 30.7 +/- 3.2 nmol/min/mg -> pmol/min/mg

  # Kidney basolateral transporters
  # hOAT1 — Niu et al. (2026) Environ Health 4:2150-2157, Fig 2f (sensitivity option: vmax = 0 per Louisse 2024)
  km_OAT1      <- c(12.6, NA) * MW       # uM * MW -> ug/L
  vmax_OAT1    <- c(674, NA)             # pmol/min/mg
  # hOAT3 — Louisse et al. (2024) Toxicology 509:153961, Table 1 (no substantial transport; km=1 avoids 0/0)
  km_OAT3      <- c(1, NA) * MW
  vmax_OAT3    <- c(0, NA)

  # Kidney apical reabsorption transporters — Louisse et al. (2023) Arch Toxicol 97:685-696, Table 1 & p. 689
  km_OAT4      <- c(48, 24) * MW         # uM * MW -> ug/L
  vmax_OAT4    <- c(2200, 400)           # 2.2 +/- 0.4 nmol/min/mg -> pmol/min/mg
  # hURAT1 — no appreciable transport; km=1 avoids 0/0
  km_URAT1     <- c(1, NA) * MW
  vmax_URAT1   <- c(0, NA)

  # --- Step 5: PartitionCoefficients() (depends on fu) ---
  # Rodgers & Rowland (2006) strong acid (ion_type = 3); logP_octanol = 3.6 is a placeholder
  # verified insensitive (ratio = 1.00000 across logP -1 to 5 at pKa_acid = -3.27).
  # BP = 0.67 from Jin et al. (2016) Table 1 (mean serum:whole blood 1.5 +/- 0.42, n = 60).
  PCs <- PartitionCoefficients(ion_type = 3, logP_octanol = 3.6, logP_vegoil = NULL,
                               fu_plasma = fu, pKa_acid = -3.27, pKa_base = NULL, BP = 0.67)

  # --- Step 6: permeability_estimator() (depends on MW) ---
  PS <- lapply(MW, permeability_estimator)
  PS <- PS[[1]]

  # --- Assemble final params vector ---
  params <- c(
    BW = Body$BW[Age], HCT = Body$HCT[Age],
    Q_TOT_coef1 = Q_TOT_coef1, Q_TOT_coef2 = Q_TOT_coef2,
    k_SA = k_SA, kvoid = kvoid, GFR = GFR,
    liver_density = liver_density,
    protein_hepatocytes = protein_hepatocytes, hepatocytes_gLiver = hepatocytes_gLiver,
    PTCs_gKidney = PTCs_gKidney, kidney_density = kidney_density,
    a_ptc = a_ptc, protein_PTCs = protein_PTCs,

    MW = MW, fu = fu,

    V_art = V_art, V_ven = V_ven, V_GI = V_GI, V_pv = V_pv, V_liv = V_liv,
    V_pan = V_pan, V_spl = V_spl, V_thr = V_thr, V_kid = V_kid, V_adi = V_adi,
    V_bone = V_bone, V_brn = V_brn, V_gon = V_gon, V_hrt = V_hrt, V_mus = V_mus,
    V_skin = V_skin, V_bre = V_bre, V_lung = V_lung, V_GFR = V_GFR, V_thy = V_thy,

    Q_sto = Q_sto, Q_sin = Q_sin, Q_lin = Q_lin, Q_pan = Q_pan, Q_spl = Q_spl,
    Q_liv = Q_liv, Q_thr = Q_thr, Q_kid = Q_kid, Q_adi = Q_adi, Q_brm = Q_brm,
    Q_btb = Q_btb, Q_bcb = Q_bcb, Q_bos = Q_bos, Q_brn = Q_brn, Q_gon = Q_gon,
    Q_hrt = Q_hrt, Q_mus = Q_mus, Q_skin = Q_skin, Q_thy = Q_thy, Q_bre = Q_bre,

    f_vas_GI = f_vas_GI, f_int_GI = f_int_GI, f_cell_GI = f_cell_GI,
    f_vas_liv = f_vas_liv, f_int_liv = f_int_liv, f_cell_liv = f_cell_liv,
    f_vas_pan = f_vas_pan, f_int_pan = f_int_pan, f_cell_pan = f_cell_pan,
    f_vas_spl = f_vas_spl, f_int_spl = f_int_spl, f_cell_spl = f_cell_spl,
    f_vas_thr = f_vas_thr, f_int_thr = f_int_thr, f_cell_thr = f_cell_thr,
    f_vas_kid = f_vas_kid, f_int_kid = f_int_kid, f_cell_kid = f_cell_kid,
    f_vas_adi = f_vas_adi, f_int_adi = f_int_adi, f_cell_adi = f_cell_adi,
    f_vas_bone = f_vas_bone, f_int_bone = f_int_bone, f_cell_bone = f_cell_bone,
    f_vas_brn = f_vas_brn, f_int_brn = f_int_brn, f_cell_brn = f_cell_brn,
    f_vas_gon = f_vas_gon, f_int_gon = f_int_gon, f_cell_gon = f_cell_gon,
    f_vas_hrt = f_vas_hrt, f_int_hrt = f_int_hrt, f_cell_hrt = f_cell_hrt,
    f_vas_mus = f_vas_mus, f_int_mus = f_int_mus, f_cell_mus = f_cell_mus,
    f_vas_skin = f_vas_skin, f_int_skin = f_int_skin, f_cell_skin = f_cell_skin,
    f_vas_thy = f_vas_thy, f_int_thy = f_int_thy, f_cell_thy = f_cell_thy,
    f_vas_bre = f_vas_bre, f_int_bre = f_int_bre, f_cell_bre = f_cell_bre,
    f_vas_lung = f_vas_lung, f_int_lung = f_int_lung, f_cell_lung = f_cell_lung,

    SF1 = SF1, SF2 = SF2,

    km_OATP1B1 = km_OATP1B1[1], vmax_OATP1B1 = vmax_OATP1B1[1],
    km_OATP1B3 = km_OATP1B3[1], vmax_OATP1B3 = vmax_OATP1B3[1],
    km_OATP2B1 = km_OATP2B1[1], vmax_OATP2B1 = vmax_OATP2B1[1],
    km_NTCP = km_NTCP[1], vmax_NTCP = vmax_NTCP[1],
    km_OAT1 = km_OAT1[1], vmax_OAT1 = vmax_OAT1[1],
    km_OAT3 = km_OAT3[1], vmax_OAT3 = vmax_OAT3[1],
    km_OAT4 = km_OAT4[1], vmax_OAT4 = vmax_OAT4[1],
    km_URAT1 = km_URAT1[1], vmax_URAT1 = vmax_URAT1[1],

    k_Efflux_bile = k_Efflux_bile, k_unabsorption = k_unabsorption,
    k_absorption = k_absorption, k_URN = k_URN, k_bile = k_bile,
    k_sto = k_sto, k_Feces = k_Feces, K_diff_kid = K_diff_kid,
    K_Efflux_kid = K_Efflux_kid, k_derm_abs = k_derm_abs, F_abs = F_abs,

    Krbc = PCs$Krbc, K_GI = PCs$K_GI, K_liv = PCs$K_liv, K_pan = PCs$K_pan,
    K_spl = PCs$K_spl, K_thr = PCs$K_thr, K_kid = PCs$K_kid, K_adi = PCs$K_adi,
    K_bone = PCs$K_bone, K_brn = PCs$K_brn, K_gon = PCs$K_gon, K_hrt = PCs$K_hrt,
    K_mus = PCs$K_mus, K_skin = PCs$K_skin, K_thy = PCs$K_thy, K_bre = PCs$K_bre,
    K_lung = PCs$K_lung,

    PS_rbc_GI = unname(PS["GIT"]), PS_rbc_pv = unname(PS["PV"]),
    PS_rbc_liv = unname(PS["Liv"]), PS_rbc_pan = unname(PS["Pan"]),
    PS_rbc_spl = unname(PS["Spl"]), PS_rbc_thr = unname(PS["Thr"]),
    PS_rbc_kid = unname(PS["Kid"]), PS_rbc_adi = unname(PS["Adi"]),
    PS_rbc_bone = unname(PS["Bon"]), PS_rbc_brn = unname(PS["Brn"]),
    PS_rbc_gon = unname(PS["Gon"]), PS_rbc_hrt = unname(PS["Hrt"]),
    PS_rbc_mus = unname(PS["Mus"]), PS_rbc_skin = unname(PS["Skn"]),
    PS_rbc_thy = unname(PS["Thy"]), PS_rbc_bre = unname(PS["Bre"]),
    PS_rbc_lung = unname(PS["Lng"]), PS_rbc_art = unname(PS["ArBl"]),
    PS_rbc_ven = unname(PS["Vbl"]),

    PS_cell_GI = unname(PS["GIT"]), PS_cell_liv = unname(PS["Liv"]),
    PS_cell_pan = unname(PS["Pan"]), PS_cell_spl = unname(PS["Spl"]),
    PS_cell_thr = unname(PS["Thr"]), PS_cell_kid = unname(PS["Kid"]),
    PS_cell_adi = unname(PS["Adi"]), PS_cell_bone = unname(PS["Bon"]),
    PS_cell_brn = unname(PS["Brn"]), PS_cell_gon = unname(PS["Gon"]),
    PS_cell_hrt = unname(PS["Hrt"]), PS_cell_mus = unname(PS["Mus"]),
    PS_cell_skin = unname(PS["Skn"]), PS_cell_thy = unname(PS["Thy"]),
    PS_cell_bre = unname(PS["Bre"]), PS_cell_lung = unname(PS["Lng"])
  )

  params["f_dep"] <- 1.0
  params["f_abs"] <- 1.0
  params["dust_oral_rate"] <- 0 # optional: direct dust ingestion input (µg/h), default 0

  params
}
