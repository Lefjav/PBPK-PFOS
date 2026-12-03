# Implementation of the Rodgers & Rowland tissue:plasma water partition coefficient (Kpu) prediction methods in R.
# Based on:
# - Rodgers T, Leahy D, Rowland M. J Pharm Sci 2005;94(6):1259–1276.
# - Rodgers T, Rowland M. J Pharm Sci 2006;95(6):1238–1257.
PartitionCoefficients <- function(ion_type, logP_octanol, logP_vegoil, fu_plasma, pKa_acid, pKa_base, BP) {
  
  # ion_type: MODERATE_STRONG_BASE = 1, VERY_WEAK_BASE = 2, ACID = 3, NEUTRAL = 4, ZWITTERION_GROUP1 = 5, and ZWITTERION_GROUP2 = 6
  
  #----------------------------------------------------------------------------#
  # Enumerations and data structures
  IonizationType <- list(MODERATE_STRONG_BASE = "moderate_strong_base", VERY_WEAK_BASE = "very_weak_base", ACID = "acid", NEUTRAL = "neutral", ZWITTERION_GROUP1 = "zwitterion_group1", ZWITTERION_GROUP2 = "zwitterion_group2")
  TissueComposition <- function(name, f_iw, f_ew, f_nl, f_np, ap_conc = 0.0, albumin_ratio = 0.0, lipoprotein_ratio = 0.0) {list(name = name, f_iw = f_iw, f_ew = f_ew, f_nl = f_nl, f_np = f_np, ap_conc = ap_conc, albumin_ratio = albumin_ratio, lipoprotein_ratio = lipoprotein_ratio)}
  
  # define ion_type
  if (!ion_type %in% c(1:6)) {stop("Check ion_type. ")}
  ion_type <- IonizationType[[ion_type]]
  
  #----------------------------------------------------------------------------#
  # Global physiological constants (rat; from the papers)
  PH_PLASMA_DEFAULT <- 7.4     # pHp
  PH_IW_DEFAULT     <- 7.0     # intracellular water pH
  PH_BC_DEFAULT     <- 7.22    # blood cell pH
  
  F_NL_PLASMA_DEFAULT <- 0.0023
  F_NP_PLASMA_DEFAULT <- 0.0013
  
  HEMATOCRIT_DEFAULT <- 0.45
  
  #----------------------------------------------------------------------------#
  # Helper numeric utilities
  pow10 <- function(x) {10^x}
  log10_to_linear <- function(log10_value) {pow10(log10_value)}
  
  #----------------------------------------------------------------------------#
  # X and Y factors (Henderson–Hasselbalch forms)
  compute_X_Y <- function(ion_type, pKa_acid = NULL, pKa_base = NULL, pH_iw, pH_plasma) {
    if (ion_type == IonizationType$VERY_WEAK_BASE) {
      if (is.null(pKa_base)) {stop("pKa_base must be provided for VERY_WEAK_BASE.")}
      X <- 1 + pow10(pKa_base - pH_iw)
      Y <- 1 + pow10(pKa_base - pH_plasma)
      
    } else if (ion_type == IonizationType$ACID) {
      if (is.null(pKa_acid)) {stop("pKa_acid must be provided for ACID.")}
      X <- 1 + pow10(pH_iw - pKa_acid)
      Y <- 1 + pow10(pH_plasma - pKa_acid)
      
    } else if (ion_type == IonizationType$NEUTRAL) {
      X <- 1
      Y <- 1
      
    } else if (ion_type %in% c(IonizationType$ZWITTERION_GROUP1, IonizationType$ZWITTERION_GROUP2)) {
      if (is.null(pKa_acid) || is.null(pKa_base)) {stop("Both pKa_acid and pKa_base are required for zwitterions.")}
      X <- 1 + pow10(pKa_base - pH_iw) + pow10(pH_iw - pKa_acid)
      Y <- 1 + pow10(pKa_base - pH_plasma) + pow10(pH_plasma - pKa_acid)
      
    } else {
      stop(sprintf("X/Y not defined for ion_type=%s.", ion_type))
    }
    list(X = X, Y = Y)
  }
  
  #----------------------------------------------------------------------------#
  # 2005 – Moderate-to-strong bases (Eq. 19 & 20)
  calc_kpu_moderate_strong_base <- function(tissue, P, pKa_base, Ka_AP, pH_plasma = PH_PLASMA_DEFAULT, pH_iw = PH_IW_DEFAULT) {
    denom <- 1 + pow10(pKa_base - pH_plasma)
    iw_term <- (1 + pow10(pKa_base - pH_iw))/denom*tissue$f_iw
    ap_term <- Ka_AP*tissue$ap_conc*pow10(pKa_base - pH_iw)/denom
    lipid_term <- (P*tissue$f_nl + (0.3*P + 0.7)*tissue$f_np)/denom
    return(tissue$f_ew + iw_term + ap_term + lipid_term)
  }
  calc_kpu_bc_from_fu_and_bp <- function(fu_plasma, bp_ratio, hematocrit = HEMATOCRIT_DEFAULT) {(bp_ratio - (1 - hematocrit))/(hematocrit * fu_plasma)}
  calc_ka_ap_from_blood_cells_base <- function(P, pKa_base, kpu_bc, bc_tissue, pH_plasma = PH_PLASMA_DEFAULT, pH_bc = PH_BC_DEFAULT) {
    denom <- 1 + pow10(pKa_base - pH_plasma)
    term_iw <- (1 + pow10(pKa_base - pH_bc))*bc_tissue$f_iw
    term_lipids <- P*bc_tissue$f_nl + (0.3*P + 0.7)*bc_tissue$f_np
    num <- kpu_bc*denom - term_iw - term_lipids
    ka_ap <- num/(bc_tissue$ap_conc*pow10(pKa_base - pH_bc))
    return(ka_ap)
  }
  
  #----------------------------------------------------------------------------#
  # 2006 – Acids, very weak bases, neutrals, zwitterions (Eq. 10 & 14)
  calc_kpu_rr2006_eq14 <- function(tissue, ion_type, P, fu_plasma, pKa_acid = NULL, pKa_base = NULL, pH_plasma = PH_PLASMA_DEFAULT, pH_iw = PH_IW_DEFAULT, fNL_plasma = F_NL_PLASMA_DEFAULT, fNP_plasma = F_NP_PLASMA_DEFAULT) {
    if (!(ion_type %in% c(IonizationType$ACID, IonizationType$VERY_WEAK_BASE, IonizationType$NEUTRAL, IonizationType$ZWITTERION_GROUP2))) {stop("calc_kpu_rr2006_eq14 is intended for acids, very weak bases, neutrals and group 2 zwitterions.")}
    xy <- compute_X_Y(ion_type, pKa_acid = pKa_acid, pKa_base = pKa_base, pH_iw = pH_iw, pH_plasma = pH_plasma)
    X <- xy$X
    Y <- xy$Y
    
    # Albumin vs lipoprotein binding
    if (ion_type %in% c(IonizationType$ACID, IonizationType$VERY_WEAK_BASE, IonizationType$ZWITTERION_GROUP2)) {
      pr_ratio <- tissue$albumin_ratio
    } else {
      pr_ratio <- tissue$lipoprotein_ratio
    }
    water_term  <- X*tissue$f_iw/Y + tissue$f_ew
    lipid_term  <- (P*tissue$f_nl + (0.3*P + 0.7)*tissue$f_np)/Y
    binding_term <- ((1/fu_plasma) - 1 - P*fNL_plasma/Y - (0.3*P + 0.7)*fNP_plasma/Y)*pr_ratio
    water_term + lipid_term + binding_term
  }
  calc_ka_ap_from_blood_cells_zwitterion_group1 <- function(P, pKa_base, pKa_acid, kpu_bc, bc_tissue, pH_plasma = PH_PLASMA_DEFAULT, pH_bc = PH_BC_DEFAULT) {
    xy <- compute_X_Y(IonizationType$ZWITTERION_GROUP1, pKa_acid = pKa_acid, pKa_base = pKa_base, pH_iw = pH_bc, pH_plasma = pH_plasma)
    X_BC <- xy$X
    Y <- xy$Y
    L_BC <- pow10(pKa_base - pH_bc) + pow10(pH_bc - pKa_acid)
    lipid_term <- P*bc_tissue$f_nl + (0.3*P + 0.7)*bc_tissue$f_np
    num   <- kpu_bc*Y - X_BC*bc_tissue$f_iw - lipid_term
    ka_ap <- num / (bc_tissue$ap_conc * L_BC)
    ka_ap
  }
  calc_kpu_group1_zwitterion <- function(tissue, P, pKa_base, pKa_acid, Ka_AP, pH_plasma = PH_PLASMA_DEFAULT, pH_iw = PH_IW_DEFAULT) {
    xy <- compute_X_Y(IonizationType$ZWITTERION_GROUP1, pKa_acid = pKa_acid, pKa_base = pKa_base, pH_iw = pH_iw, pH_plasma = pH_plasma)
    X <- xy$X
    Y <- xy$Y
    L_tissue <- pow10(pKa_base - pH_iw) + pow10(pH_iw - pKa_acid)
    water_term <- tissue$f_ew + X*tissue$f_iw/Y
    lipid_term <- (P*tissue$f_nl + (0.3*P + 0.7)*tissue$f_np)/Y
    ap_term <- Ka_AP*tissue$ap_conc*L_tissue/Y
    return(water_term + lipid_term + ap_term)
  }
  
  #----------------------------------------------------------------------------#
  # Convert Kpu <-> Kp (Rodgers 2005, Eq. 21)
  kpu_to_kp <- function(Kpu, fu_plasma) {fu_plasma*Kpu}
  kp_to_kpu <- function(Kp, fu_plasma) {Kp/fu_plasma}
  
  #----------------------------------------------------------------------------#
  # Default rat tissue composition (Rodgers 2005/2006)
  RAT_TISSUES <- list(
    blood_cells = TissueComposition(name = "blood_cells", f_iw = 0.603, f_ew = 0.0, f_nl = 0.0017, f_np = 0.0029, ap_conc = 0.50, albumin_ratio = 0.0, lipoprotein_ratio = 0.0),
    adipose = TissueComposition(name = "adipose", f_nl = 0.853, f_np = 0.0016, f_ew = 0.135, f_iw = 0.017, ap_conc = 0.40, albumin_ratio = 0.049, lipoprotein_ratio = 0.068),
    bone = TissueComposition(name = "bone", f_nl = 0.017, f_np = 0.0017, f_ew = 0.100, f_iw = 0.346, ap_conc = 0.67, albumin_ratio = 0.100, lipoprotein_ratio = 0.050),
    brain = TissueComposition(name = "brain", f_nl = 0.039, f_np = 0.0015, f_ew = 0.162, f_iw = 0.620, ap_conc = 0.40, albumin_ratio = 0.048, lipoprotein_ratio = 0.041),
    gut = TissueComposition(name = "gut", f_nl = 0.038, f_np = 0.0125, f_ew = 0.282, f_iw = 0.475, ap_conc = 2.41, albumin_ratio = 0.158, lipoprotein_ratio = 0.141),
    heart = TissueComposition(name = "heart", f_nl = 0.014, f_np = 0.0111, f_ew = 0.320, f_iw = 0.456, ap_conc = 2.25, albumin_ratio = 0.157, lipoprotein_ratio = 0.160),
    kidney = TissueComposition(name = "kidney", f_nl = 0.012, f_np = 0.0242, f_ew = 0.273, f_iw = 0.483, ap_conc = 5.03, albumin_ratio = 0.130, lipoprotein_ratio = 0.137),
    liver = TissueComposition(name = "liver", f_nl = 0.014, f_np = 0.0240, f_ew = 0.161, f_iw = 0.573, ap_conc = 4.56, albumin_ratio = 0.086, lipoprotein_ratio = 0.161),
    lung = TissueComposition(name = "lung", f_nl = 0.022, f_np = 0.0128, f_ew = 0.336, f_iw = 0.446, ap_conc = 3.91, albumin_ratio = 0.212, lipoprotein_ratio = 0.168),
    muscle = TissueComposition(name = "muscle", f_nl = 0.010, f_np = 0.0072, f_ew = 0.118, f_iw = 0.630, ap_conc = 1.53, albumin_ratio = 0.064, lipoprotein_ratio = 0.059),
    pancreas = TissueComposition(name = "pancreas", f_nl = 0.041, f_np = 0.0093, f_ew = 0.120, f_iw = 0.664, ap_conc = 1.67, albumin_ratio = 0.060, lipoprotein_ratio = 0.060),
    skin = TissueComposition(name = "skin", f_nl = 0.060, f_np = 0.0044, f_ew = 0.382, f_iw = 0.291, ap_conc = 1.32, albumin_ratio = 0.277, lipoprotein_ratio = 0.096),
    spleen = TissueComposition(name = "spleen", f_nl = 0.0077, f_np = 0.0113, f_ew = 0.207, f_iw = 0.579, ap_conc = 3.18, albumin_ratio = 0.097, lipoprotein_ratio = 0.207),
    thymus = TissueComposition(name = "thymus", f_nl = 0.017, f_np = 0.0092, f_ew = 0.150, f_iw = 0.626, ap_conc = 2.30, albumin_ratio = 0.075, lipoprotein_ratio = 0.075)
  )
  
  # Other relevant tissues for the PBPK model
  RAT_TISSUES$gonads <- TissueComposition(name = "gonads", f_iw = 0.579, f_ew = 0.207, f_nl = 0.0077, f_np = 0.0113, ap_conc = 3.18, albumin_ratio = 0.097, lipoprotein_ratio = 0.207) # similar to spleen
  RAT_TISSUES$thyroid <- TissueComposition(name = "thyroid", f_iw = RAT_TISSUES$pancreas$f_iw, f_ew = RAT_TISSUES$pancreas$f_ew, f_nl = RAT_TISSUES$pancreas$f_nl, f_np = RAT_TISSUES$pancreas$f_np, ap_conc = RAT_TISSUES$pancreas$ap_conc, albumin_ratio = RAT_TISSUES$pancreas$albumin_ratio, lipoprotein_ratio = RAT_TISSUES$pancreas$lipoprotein_ratio) # similar to pancreas
  RAT_TISSUES$breast <- TissueComposition(name = "breast", f_iw = RAT_TISSUES$adipose$f_iw, f_ew = RAT_TISSUES$adipose$f_ew, f_nl = RAT_TISSUES$adipose$f_nl, f_np = RAT_TISSUES$adipose$f_np, ap_conc = RAT_TISSUES$adipose$ap_conc, albumin_ratio = RAT_TISSUES$adipose$albumin_ratio, lipoprotein_ratio = RAT_TISSUES$adipose$lipoprotein_ratio) # similar to adipose
  
  #----------------------------------------------------------------------------#
  # Convenience wrappers for common workflows
  predict_kpu_rr2005_for_all_tissues <- function(logP_octanol, logP_vegoil = NULL, pKa_base, fu_plasma, bp_ratio = NULL, kpu_bc = NULL, hematocrit = HEMATOCRIT_DEFAULT, pH_plasma = PH_PLASMA_DEFAULT, pH_iw = PH_IW_DEFAULT, pH_bc = PH_BC_DEFAULT, tissues = NULL) {
    if (is.null(tissues)) {tissues <- RAT_TISSUES}
    P_oct <- log10_to_linear(logP_octanol)
    P_vo  <- if (!is.null(logP_vegoil)) log10_to_linear(logP_vegoil) else NULL
    # Step 1: get Kpu_BC
    if (is.null(kpu_bc)) {
      if (is.null(bp_ratio)) {stop("Either kpu_bc or bp_ratio must be supplied.")}
      kpu_bc <- calc_kpu_bc_from_fu_and_bp(fu_plasma, bp_ratio, hematocrit)
    }
    
    # Step 2: Ka_AP from blood cells (Eq. 20)
    bc_tissue <- tissues[["blood_cells"]]
    Ka_AP <- calc_ka_ap_from_blood_cells_base(P = P_oct, pKa_base = pKa_base, kpu_bc = kpu_bc, bc_tissue = bc_tissue, pH_plasma = pH_plasma, pH_bc = pH_bc)
    
    # Step 3: Kpu in each tissue (Eq. 19)
    kpu_values <- c()
    for (name in names(tissues)) {
      t <- tissues[[name]]
      if (name == "blood_cells") {
        kpu_values[name] <- kpu_bc
        next
      }
      if (tolower(name) == "adipose" && !is.null(P_vo)) {
        P_tissue <- P_vo
      } else {
        P_tissue <- P_oct
      }
      kpu_values[name] <- calc_kpu_moderate_strong_base(tissue = t, P = P_tissue, pKa_base = pKa_base, Ka_AP = Ka_AP, pH_plasma = pH_plasma, pH_iw = pH_iw
      )
    }
    return(kpu_values)
  }
  predict_kpu_rr2006_for_all_tissues <- function(ion_type, logP_octanol, logP_vegoil = NULL, fu_plasma, pKa_acid = NULL, pKa_base = NULL, bp_ratio = NULL, kpu_bc = NULL, hematocrit = HEMATOCRIT_DEFAULT, pH_plasma = PH_PLASMA_DEFAULT, pH_iw = PH_IW_DEFAULT, tissues = NULL) {
    if (is.null(tissues)) {tissues <- RAT_TISSUES}
    P_oct <- log10_to_linear(logP_octanol)
    P_vo  <- if (!is.null(logP_vegoil)) log10_to_linear(logP_vegoil) else NULL
    kpu_values   <- c()
    Ka_AP        <- NULL
    kpu_bc_local <- NULL
    
    # Group 1 zwitterions need Ka_AP from blood cells
    if (ion_type == IonizationType$ZWITTERION_GROUP1) {
      if (is.null(pKa_acid) || is.null(pKa_base)) {stop("pKa_acid and pKa_base are required for group 1 zwitterions.")}
      if (is.null(kpu_bc)) {
        if (is.null(bp_ratio)) {stop("For ZWITTERION_GROUP1, either kpu_bc or bp_ratio must be supplied.")}
        kpu_bc_local <- calc_kpu_bc_from_fu_and_bp(fu_plasma, bp_ratio, hematocrit)
      } else {
        kpu_bc_local <- kpu_bc
      }
      bc_tissue <- tissues[["blood_cells"]]
      Ka_AP <- calc_ka_ap_from_blood_cells_zwitterion_group1(P = P_oct, pKa_base = pKa_base, pKa_acid = pKa_acid, kpu_bc = kpu_bc_local, bc_tissue = bc_tissue, pH_plasma = pH_plasma, pH_bc = PH_BC_DEFAULT)
      kpu_values["blood_cells"] <- kpu_bc_local
    }
    for (name in names(tissues)) {
      t <- tissues[[name]]
      
      # Skip blood cells here (already handled or not used)
      if (name == "blood_cells") {next}
      if (tolower(name) == "adipose" && !is.null(P_vo)) {P_tissue <- P_vo} else {P_tissue <- P_oct}
      if (ion_type == IonizationType$ZWITTERION_GROUP1) {
        kpu_values[name] <- calc_kpu_group1_zwitterion(tissue = t, P = P_tissue, pKa_base = pKa_base, pKa_acid = pKa_acid, Ka_AP = Ka_AP, pH_plasma = pH_plasma, pH_iw = pH_iw)
      } else {
        kpu_values[name] <- calc_kpu_rr2006_eq14(tissue = t, ion_type = ion_type, P = P_tissue, fu_plasma = fu_plasma, pKa_acid = pKa_acid, pKa_base = pKa_base, pH_plasma = pH_plasma, pH_iw = pH_iw, fNL_plasma = F_NL_PLASMA_DEFAULT, fNP_plasma = F_NP_PLASMA_DEFAULT)
      }
    }
    return(kpu_values)
  }
  
  #----------------------------------------------------------------------------#
  # Helper for red blood cells
  calc_rbc_partition_from_fu_bp <- function(fu_plasma, bp_ratio, hematocrit = 0.45) {
    if (!(fu_plasma > 0 && fu_plasma <= 1)) {stop("fu_plasma must be in (0, 1].")}
    if (!(hematocrit > 0 && hematocrit < 1)) {stop("hematocrit must be between 0 and 1.")}
    H <- hematocrit
    kp_bc <- (bp_ratio - (1 - H))/H
    kpu_bc <- kp_bc / fu_plasma
    return(list(kp_bc = kp_bc, kpu_bc = kpu_bc))
  }
  
  #----------------------------------------------------------------------------#
  # perform the Kp approximations
  kpu_all <- predict_kpu_rr2006_for_all_tissues(ion_type = ion_type, logP_octanol = logP_octanol, logP_vegoil = logP_vegoil, fu_plasma = fu_plasma, pKa_acid = pKa_acid, pKa_base = pKa_base)
  kpu_all <- kpu_all*fu_plasma
  
  # Partition coefficients for red blood cells
  Krbc <- calc_rbc_partition_from_fu_bp(fu_plasma = fu_plasma, bp_ratio = BP, hematocrit = 0.45)
  Krbc <- Krbc$kp_bc
  
  # prepare the list to be returned
  PCs <- list(K_GI = unname(kpu_all["gut"]),
              K_liv = unname(kpu_all["liver"]),
              K_pan = unname(kpu_all["pancreas"]),
              K_spl = unname(kpu_all["spleen"]),
              K_thr = unname(kpu_all["thyroid"]),
              K_kid = unname(kpu_all["kidney"]),
              K_adi = unname(kpu_all["adipose"]),
              K_bone = unname(kpu_all["bone"]),
              K_brn = unname(kpu_all["brain"]),
              K_gon = unname(kpu_all["gonads"]),
              K_hrt = unname(kpu_all["heart"]),
              K_mus = unname(kpu_all["muscle"]),
              K_skin = unname(kpu_all["skin"]),
              K_thy = unname(kpu_all["thymus"]),
              K_bre = unname(kpu_all["breast"]),
              K_lung = unname(kpu_all["lung"]),
              Krbc = Krbc)
  return(PCs)
}








# PartitionCoefficients(ion_type = 3, logP_octanol = 3.6, logP_vegoil = NULL, fu_plasma = 0.0048, pKa_acid = 3.8, pKa_base = NULL, BP = 0.55025)
# 
# 
# # ---------------------------------------------------------------------------
# # Example usage (equivalent to your Python example at the bottom)
# # ---------------------------------------------------------------------------
# 
# # Given data
# logP      <- 3.6
# fu_plasma <- 0.0048
# BP        <- 0.5515
# pKa       <- 3.8
# ion_type  <- 3#IonizationType$ACID  # monoprotic acid
# 
# # Kpu for all tissues (Rodgers & Rowland 2006, acids)
# 
# 
# cat("Tissue Kpu and Kp (tissue/plasma total):\n")
# for (tissue in names(kpu_all)) {
#   kpu <- kpu_all[[tissue]]
#   kp  <- fu_plasma * kpu  # Kp = fu_plasma * Kpu
#   cat(sprintf("%-10s  Kpu = %10.3f   Kp = %10.3f\n", tissue, kpu, kp))
# }
# 
# # 3) Partition coefficients for red blood cells
# rbc <- calc_rbc_partition_from_fu_bp(fu_plasma = fu_plasma, bp_ratio = BP, hematocrit = 0.45)
# 
# cat("\nRed blood cells:\n")
# cat(sprintf("Kp_BC   (blood cells / plasma total) = %.4f\n", rbc$kp_bc))
# cat(sprintf("Kpu_BC  (blood cells / plasma water) = %.3f\n", rbc$kpu_bc))
