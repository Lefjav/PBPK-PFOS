# Adapted from pfoa/model/335-67-1_pfoa_ps.R (pbpk-modelling@e1dc074) for PFOS (CAS 1763-23-1).
# Preserves the parameter_specification(params) interface verbatim pending ODE/renal structure freeze.
parameter_specification <- function(params) {
  
  # volumetric flows specification
  Q_TOT <- unname(params["Q_TOT_coef1"]*params["BW"]**params["Q_TOT_coef2"])
  params["Q_TOT"] <- Q_TOT - 2.5*0.01*Q_TOT - 0.3*0.01*Q_TOT - 0.06*0.01*Q_TOT - 1.389*0.01*Q_TOT
  
  params["Q_sto"] <- unname(params["Q_sto"]*0.01*params["Q_TOT"])                                   # (l/h) Stomach and oesophagus
  params["Q_sin"] <- unname(params["Q_sin"]*0.01*params["Q_TOT"])                                   # (l/h) Small intestine
  params["Q_lin"] <- unname(params["Q_lin"]*0.01*params["Q_TOT"])                                   # (l/h) Large intestine
  params["Q_GI"] <- unname(params["Q_sin"] + params["Q_lin"] + params["Q_sto"])                     # (l/h) GI Tract
  params["Q_pv"] <- unname(params["Q_GI"])                                                          # (l/h) Portal Vein
  params["Q_pan"] <- unname(params["Q_pan"]*0.01*params["Q_TOT"])                                   # (l/h) Pancreas
  params["Q_spl"] <- unname(params["Q_spl"]*0.01*params["Q_TOT"])                                   # (l/h) Spleen
  params["Q_liv"] <- unname(params["Q_liv"]*0.01*params["Q_TOT"])                                   # (l/h) Liver
  params["Q_thr"] <- unname(params["Q_thr"]*0.01*params["Q_TOT"])                                   # (l/h) Thyroid
  params["Q_kid"] <- unname(params["Q_kid"]*0.01*params["Q_TOT"])                                   # (l/h) Kidney
  params["Q_adi"] <- unname(params["Q_adi"]*0.01*params["Q_TOT"])                                   # (l/h) Adipose
  params["Q_brm"] <- unname(params["Q_brm"]*0.01*params["Q_TOT"])                                   # (l/h) Bones: Red Marrow
  params["Q_btb"] <- unname(params["Q_btb"]*0.01*params["Q_TOT"])                                   # (l/h) Bones: Trabecular bone
  params["Q_bcb"] <- unname(params["Q_bcb"]*0.01*params["Q_TOT"])                                   # (l/h) Bones: Cortical bone
  params["Q_bos"] <- unname(params["Q_bos"]*0.01*params["Q_TOT"])                                   # (l/h) Bones: Other skeleton
  params["Q_bone"] <- unname(params["Q_brm"] + params["Q_btb"] + params["Q_bcb"] + params["Q_bos"]) # (l/h) Bones
  params["Q_brn"] <- unname(params["Q_brn"]*0.01*params["Q_TOT"])                                   # (l/h) Brain
  params["Q_gon"] <- unname(params["Q_gon"]*0.01*params["Q_TOT"])                                   # (l/h) Gonads
  params["Q_hrt"] <- unname(params["Q_hrt"]*0.01*params["Q_TOT"])                                   # (l/h) Heart
  params["Q_mus"] <- unname(params["Q_mus"]*0.01*params["Q_TOT"])                                   # (l/h) Muscles
  params["Q_skin"] <- unname(params["Q_skin"]*0.01*params["Q_TOT"])                                 # (l/h) Skin
  params["Q_thy"] <- unname(params["Q_thy"]*0.01*params["Q_TOT"])                                   # (l/h) Thymus
  params["Q_bre"] <- unname(params["Q_bre"]*0.01*params["Q_TOT"])                                   # (l/h) Breast
  params["Q_lung"] <- unname(params["Q_pv"] + params["Q_liv"] + params["Q_pan"] + params["Q_spl"] + params["Q_thr"] + params["Q_kid"] + params["Q_adi"] + params["Q_bone"] + params["Q_brn"] + params["Q_gon"] + params["Q_hrt"] + params["Q_mus"] + params["Q_skin"] + params["Q_thy"] + params["Q_bre"])
  params["Q_TOT"] <- unname(params["Q_pv"] + params["Q_liv"] + params["Q_pan"] + params["Q_spl"] + params["Q_thr"] + params["Q_kid"] + params["Q_adi"] + params["Q_bone"] + params["Q_brn"] + params["Q_gon"] + params["Q_hrt"] + params["Q_mus"] + params["Q_skin"] + params["Q_thy"] + params["Q_bre"])
  
  # define tissue volumes according to bodyweight
  params["V_art"] <- unname(params["V_art"]*params["BW"]/70)                                    # Arterial Blood
  params["V_ven"] <- unname(params["V_art"])                                                    # Venous Blood
  params["V_GI"] <- unname(params["V_GI"]*(unname(params["BW"])/70))                            # GI Tract
  params["V_pv"] <- unname(params["V_pv"]*(unname(params["BW"])/70))                            # Portal Vein
  params["V_liv"] <- unname(params["V_liv"]*(unname(params["BW"])/70))                          # Liver
  params["V_pan"] <- unname(params["V_pan"]*unname(params["BW"]))                               # Pancreas: https://doi.org/10.1016/j.yrtph.2013.10.005
  params["V_spl"] <- unname(params["V_spl"]*unname(params["BW"]))                               # Spleen: https://doi.org/10.1016/j.yrtph.2010.01.005
  params["V_thr"] <- unname(params["V_thr"]*unname(params["BW"]))                               # Thyroid: https://doi.org/10.1016/j.yrtph.2010.01.005
  params["V_kid"] <- unname(params["V_kid"]*(unname(params["BW"])/70))                          # Kidneys
  params["V_adi"] <- unname(params["V_adi"]*(unname(params["BW"])/70))                          # Adipose
  params["V_bone"] <- unname(params["V_bone"]*(unname(params["BW"])/70))                        # Bones
  params["V_brn"] <- unname(params["V_brn"]*(unname(params["BW"])/70))                          # Brain
  params["V_gon"] <- unname(params["V_gon"]*(unname(params["BW"])/70))                          # Gonads
  params["V_hrt"] <- unname(params["V_hrt"]*(unname(params["BW"])/70))                          # Heart
  params["V_mus"] <- unname(params["V_mus"]*(unname(params["BW"])/70))                          # Muscle
  params["V_skin"] <- unname(params["V_skin"]*(unname(params["BW"])/70))                        # Skin
  params["V_bre"] <- 0.000342/(1 + exp(-1.42*25 + 20.1))                                        # Breast
  params["V_lung"] <- unname(params["V_lung"]*(unname(params["BW"])/70))                        # Lungs
  params["V_GFR"] <- unname(params["V_GFR"]*unname(params["BW"]))                               # filtrate volume (GFR): http://dx.doi.org/10.1016/j.taap.2017.07.001
  
  # Partial Volume fractions (L)
  # Option B (Exact Rodgers & Rowland 2006 alignment with 3-compartment ODEs):
  #   1. Scale pure interstitial fraction f_int by tissue-specific R&R albumin ratio (AR / f_ew),
  #      keeping vascular plasma f_vas * (1 - HCT) unscaled.
  #   2. Replace whole-tissue Kp on m_cell_* with R&R intracellular-only K_cell_*
  #      = fu * (X * f_iw / Y + (P * f_nl + (0.3 * P + 0.7) * f_np) / Y), avoiding
  #      double-counting extracellular water (f_ew) and interstitial albumin (AR).
  rr_tissues <- list(
    GI   = c(f_iw = 0.475, f_ew = 0.282, f_nl = 0.0380, f_np = 0.0125, ar = 0.158),
    liv  = c(f_iw = 0.573, f_ew = 0.161, f_nl = 0.0140, f_np = 0.0240, ar = 0.086),
    pan  = c(f_iw = 0.664, f_ew = 0.120, f_nl = 0.0410, f_np = 0.0093, ar = 0.060),
    spl  = c(f_iw = 0.579, f_ew = 0.207, f_nl = 0.0077, f_np = 0.0113, ar = 0.097),
    thr  = c(f_iw = 0.664, f_ew = 0.120, f_nl = 0.0410, f_np = 0.0093, ar = 0.060),
    kid  = c(f_iw = 0.483, f_ew = 0.273, f_nl = 0.0120, f_np = 0.0242, ar = 0.130),
    adi  = c(f_iw = 0.017, f_ew = 0.135, f_nl = 0.8530, f_np = 0.0016, ar = 0.049),
    bone = c(f_iw = 0.346, f_ew = 0.100, f_nl = 0.0170, f_np = 0.0017, ar = 0.100),
    brn  = c(f_iw = 0.620, f_ew = 0.162, f_nl = 0.0390, f_np = 0.0015, ar = 0.048),
    gon  = c(f_iw = 0.579, f_ew = 0.207, f_nl = 0.0077, f_np = 0.0113, ar = 0.097),
    hrt  = c(f_iw = 0.456, f_ew = 0.320, f_nl = 0.0140, f_np = 0.0111, ar = 0.157),
    mus  = c(f_iw = 0.630, f_ew = 0.118, f_nl = 0.0100, f_np = 0.0072, ar = 0.064),
    skin = c(f_iw = 0.291, f_ew = 0.382, f_nl = 0.0600, f_np = 0.0044, ar = 0.277),
    thy  = c(f_iw = 0.626, f_ew = 0.150, f_nl = 0.0170, f_np = 0.0092, ar = 0.075),
    bre  = c(f_iw = 0.017, f_ew = 0.135, f_nl = 0.8530, f_np = 0.0016, ar = 0.049),
    lung = c(f_iw = 0.446, f_ew = 0.336, f_nl = 0.0220, f_np = 0.0128, ar = 0.212)
  )
  fu_rr  <- unname(params["fu"])
  pKa_rr <- -3.27
  P_rr   <- 10^3.6
  X_rr   <- 1 + 10^(7.0 - pKa_rr)
  Y_rr   <- 1 + 10^(7.4 - pKa_rr)

  params["V_rbc_art"] <- unname(params["V_art"]*params["HCT"])                                                   # Arterial Blood
  params["V_pls_art"] <- unname(params["V_art"]*(1-params["HCT"]))
  params["V_rbc_pv"]  <- unname(params["V_pv"]*params["HCT"])                                                    # Portal Vein
  params["V_pls_pv"]  <- unname(params["V_pv"]*(1-params["HCT"]))
  params["V_rbc_ven"] <- unname(params["V_ven"]*params["HCT"])                                                   # Venous blood
  params["V_pls_ven"] <- unname(params["V_ven"]*(1-params["HCT"]))

  for (tname in names(rr_tissues)) {
    tr <- rr_tissues[[tname]]
    ar_scale <- unname(tr["ar"] / tr["f_ew"])
    params[paste0("V_rbc_", tname)]  <- unname(params[paste0("f_vas_", tname)] * params[paste0("V_", tname)] * params["HCT"])
    params[paste0("V_int_", tname)]  <- unname(params[paste0("V_", tname)] * (ar_scale * params[paste0("f_int_", tname)] + params[paste0("f_vas_", tname)] * (1 - params["HCT"])))
    params[paste0("V_cell_", tname)] <- unname(params[paste0("f_cell_", tname)] * params[paste0("V_", tname)])
    params[paste0("K_", tname)]      <- unname(fu_rr * (X_rr * tr["f_iw"] / Y_rr + (P_rr * tr["f_nl"] + (0.3 * P_rr + 0.7) * tr["f_np"]) / Y_rr))
  }
  
  # Surface Areas
  params["S_rbc_GI"] <- unname(params["k_SA"]*params["V_rbc_GI"])                # GI Tract
  params["S_rbc_pv"] <- unname(params["k_SA"]*params["V_rbc_pv"])                # Portal Vein
  params["S_rbc_liv"] <- unname(params["k_SA"]*params["V_rbc_liv"])              # Liver
  params["S_rbc_pan"] <- unname(params["k_SA"]*params["V_rbc_pan"])              # Pancreas
  params["S_rbc_spl"] <- unname(params["k_SA"]*params["V_rbc_spl"])              # Spleen
  params["S_rbc_thr"] <- unname(params["k_SA"]*params["V_rbc_thr"])              # Thyroid
  params["S_rbc_kid"] <- unname(params["k_SA"]*params["V_rbc_kid"])              # Kidney
  params["S_rbc_adi"] <- unname(params["k_SA"]*params["V_rbc_adi"])              # Adipose
  params["S_rbc_bone"] <- unname(params["k_SA"]*params["V_rbc_bone"])            # Bones
  params["S_rbc_brn"] <- unname(params["k_SA"]*params["V_rbc_brn"])              # Brain
  params["S_rbc_gon"] <- unname(params["k_SA"]*params["V_rbc_gon"])              # Gonads
  params["S_rbc_hrt"] <- unname(params["k_SA"]*params["V_rbc_hrt"])              # Heart
  params["S_rbc_mus"] <- unname(params["k_SA"]*params["V_rbc_mus"])              # Muscles
  params["S_rbc_skin"] <- unname(params["k_SA"]*params["V_rbc_skin"])            # Skin
  params["S_rbc_thy"] <- unname(params["k_SA"]*params["V_rbc_thy"])              # Thymus
  params["S_rbc_bre"] <- unname(params["k_SA"]*params["V_rbc_bre"])              # Breast
  params["S_rbc_lung"] <- unname(params["k_SA"]*params["V_rbc_lung"])            # Lungs
  params["S_rbc_art"] <- unname(params["k_SA"]*params["V_rbc_art"])              # Arterial Blood
  params["S_rbc_ven"] <- unname(params["k_SA"]*params["V_rbc_ven"])              # Venous Blood
  
  params["S_cell_GI"] <- unname(params["k_SA"]*params["V_cell_GI"])              # GI Tract
  params["S_cell_liv"] <- unname(params["k_SA"]*params["V_cell_liv"])            # Liver
  params["S_cell_pan"] <- unname(params["k_SA"]*params["V_cell_pan"])            # Pancreas
  params["S_cell_spl"] <- unname(params["k_SA"]*params["V_cell_spl"])            # Spleen
  params["S_cell_thr"] <- unname(params["k_SA"]*params["V_cell_thr"])            # Thyroid
  params["S_cell_kid"] <- unname(params["k_SA"]*params["V_cell_kid"])            # Kidney
  params["S_cell_adi"] <- unname(params["k_SA"]*params["V_cell_adi"])            # Adipose
  params["S_cell_bone"] <- unname(params["k_SA"]*params["V_cell_bone"])          # Bones
  params["S_cell_brn"] <- unname(params["k_SA"]*params["V_cell_brn"])            # Brain
  params["S_cell_gon"] <- unname(params["k_SA"]*params["V_cell_gon"])            # Gonads
  params["S_cell_hrt"] <- unname(params["k_SA"]*params["V_cell_hrt"])            # Heart
  params["S_cell_mus"] <- unname(params["k_SA"]*params["V_cell_mus"])            # Muscles
  params["S_cell_skin"] <- unname(params["k_SA"]*params["V_cell_skin"])          # SKin
  params["S_cell_thy"] <- unname(params["k_SA"]*params["V_cell_thy"])            # Thymus
  params["S_cell_bre"] <- unname(params["k_SA"]*params["V_cell_bre"])            # Breast
  params["S_cell_lung"] <- unname(params["k_SA"]*params["V_cell_lung"])          # Lungs
  
  # fix density values to kg/L
  params["kidney_density"] <- unname(params["kidney_density"])/1000
  params["liver_density"] <- unname(params["liver_density"])/1000
  
  # rest of the physiological parameters
  params["GFR"] <- unname(params["BW"]*params["GFR"])
  
  # liver-specific transporters
  params["vmax_OATP1B1"] <- unname(6E-14*params["vmax_OATP1B1"]*params["SF1"]*params["protein_hepatocytes"]*params["MW"]*params["hepatocytes_gLiver"]*params["liver_density"]*params["V_liv"]) # (ug/h). 
  params["vmax_OATP1B3"] <- unname(6E-14*params["vmax_OATP1B3"]*params["SF1"]*params["protein_hepatocytes"]*params["MW"]*params["hepatocytes_gLiver"]*params["liver_density"]*params["V_liv"]) # (ug/h).
  params["vmax_OATP2B1"] <- unname(6E-14*params["vmax_OATP2B1"]*params["SF1"]*params["protein_hepatocytes"]*params["MW"]*params["hepatocytes_gLiver"]*params["liver_density"]*params["V_liv"]) # (ug/h).
  params["vmax_NTCP"] <- unname(6E-14*params["vmax_NTCP"]*params["SF1"]*params["protein_hepatocytes"]*params["MW"]*params["hepatocytes_gLiver"]*params["liver_density"]*params["V_liv"])          # (ug/h).
  
  # kidney-specific transporters
  params["vmax_OAT1"] <- unname(6E-05*params["vmax_OAT1"]*params["SF2"]*params["protein_PTCs"]*params["MW"]*params["kidney_density"]*params["PTCs_gKidney"]*params["V_kid"])      # (ug/h).
  params["vmax_OAT3"] <- unname(6E-05*params["vmax_OAT3"]*params["SF2"]*params["protein_PTCs"]*params["MW"]*params["kidney_density"]*params["PTCs_gKidney"]*params["V_kid"])      # (ug/h).
  params["vmax_OAT4"] <- unname(6E-05*params["vmax_OAT4"]*params["SF2"]*params["protein_PTCs"]*params["MW"]*params["kidney_density"]*params["PTCs_gKidney"]*params["V_kid"])      # (ug/h)
  params["vmax_URAT1"] <- unname(6E-05*params["vmax_URAT1"]*params["SF2"]*params["protein_PTCs"]*params["MW"]*params["kidney_density"]*params["PTCs_gKidney"]*params["V_kid"])   # (ug/h).
  
  # bodyweight adjusted chemical specific parameters
  params["k_Efflux_bile"] <- unname(params["k_Efflux_bile"]*(params["BW"]**(-0.25)))                                     # rate of clearance of PFOA from bile to blood
  params["k_unabsorption"] <- unname(params["k_unabsorption"]*params["BW"]**(-0.25))                                     # rate of unabsorbed dose to appear in feces (1/(h*BW^-0.25)) (fit to data)
  params["k_absorption"] <- unname(params["k_absorption"]*params["BW"]**(-0.25))                                         # rate of absorbed dose from GI Tract to blood
  params["k_URN"] <- unname(params["k_URN"]*(params["BW"]**(-0.25)))                                                     # rate of urine elimination from urine storage (male) (1/(h*BW^-0.25))(fit to data)
  params["k_bile"] <- unname(params["k_bile"]*params["BW"]**(-0.25))*unname(params["V_int_liv"]/params["V_cell_liv"])    # biliary elimination rate ((male); liver to feces storage (1/(h*BW^-0.25)); fit to data
  params["k_sto"] <- unname(params["k_sto"]*params["BW"]**(-0.25))                                                       # absorption rate to stomach (1/(h*BW^-0.25)); fit to data
  params["k_Feces"] <- unname(params["k_Feces"]*params["BW"]**(-0.25))                                                   # excretion rate to feces (1/(h*BW^-0.25)); fit to data
  params["K_Efflux_kid"] <- unname(params["K_Efflux_kid"]*params["BW"]**(-0.25))
  
  
  # Permeability-surface area product of tissues
  # Red blood cells
  params["PS_rbc_GI"] <- unname(params["S_rbc_GI"]*params["PS_rbc_GI"])           # GI Tract
  params["PS_rbc_pv"] <- unname(params["S_rbc_pv"]*params["PS_rbc_pv"])           # Portal Vein
  params["PS_rbc_liv"] <- unname(params["S_rbc_liv"]*params["PS_rbc_liv"])        # Liver
  params["PS_rbc_pan"] <- unname(params["S_rbc_pan"]*params["PS_rbc_pan"])        # Pancreas
  params["PS_rbc_spl"] <- unname(params["S_rbc_spl"]*params["PS_rbc_spl"])        # Spleen
  params["PS_rbc_thr"] <- unname(params["S_rbc_thr"]*params["PS_rbc_thr"])        # Thyroid
  params["PS_rbc_kid"] <- unname(params["S_rbc_kid"]*params["PS_rbc_kid"])        # Kidney
  params["PS_rbc_adi"] <- unname(params["S_rbc_adi"]*params["PS_rbc_adi"])        # Adipose
  params["PS_rbc_bone"] <- unname(params["S_rbc_bone"]*params["PS_rbc_bone"])     # Bones
  params["PS_rbc_brn"] <- unname(params["S_rbc_brn"]*params["PS_rbc_brn"])        # Brain
  params["PS_rbc_gon"] <- unname(params["S_rbc_gon"]*params["PS_rbc_gon"])        # Gonads
  params["PS_rbc_hrt"] <- unname(params["S_rbc_hrt"]*params["PS_rbc_hrt"])        # Heart
  params["PS_rbc_mus"] <- unname(params["S_rbc_mus"]*params["PS_rbc_mus"])        # Muscles
  params["PS_rbc_skin"] <- unname(params["S_rbc_skin"]*params["PS_rbc_skin"])     # Skin
  params["PS_rbc_thy"] <- unname(params["S_rbc_thy"]*params["PS_rbc_thy"])        # Thymus
  params["PS_rbc_bre"] <- unname(params["S_rbc_bre"]*params["PS_rbc_bre"])        # Breast
  params["PS_rbc_lung"] <- unname(params["S_rbc_lung"]*params["PS_rbc_lung"])     # Lungs
  params["PS_rbc_art"] <- unname(params["S_rbc_art"]*params["PS_rbc_art"])        # Arterial Blood
  params["PS_rbc_ven"] <- unname(params["S_rbc_ven"]*params["PS_rbc_ven"])        # Venous Blood
  
  # Cellular
  params["PS_cell_GI"] <- unname(params["S_cell_GI"]*params["PS_cell_GI"])        # GI Tract
  params["PS_cell_liv"] <- unname(params["S_cell_liv"]*params["PS_cell_liv"])     # Liver
  params["PS_cell_pan"] <- unname(params["S_cell_pan"]*params["PS_cell_pan"])     # Pancreas
  params["PS_cell_spl"] <- unname(params["S_cell_spl"]*params["PS_cell_spl"])     # Spleen
  params["PS_cell_thr"] <- unname(params["S_cell_thr"]*params["PS_cell_thr"])     # Thyroid
  params["PS_cell_kid"] <- unname(params["S_cell_kid"]*params["PS_cell_kid"])     # Kidney
  params["PS_cell_adi"] <- unname(params["S_cell_adi"]*params["PS_cell_adi"])     # Adipose
  params["PS_cell_bone"] <- unname(params["S_cell_bone"]*params["PS_cell_bone"])  # Bones
  params["PS_cell_brn"] <- unname(params["S_cell_brn"]*params["PS_cell_brn"])     # Brain
  params["PS_cell_gon"] <- unname(params["S_cell_gon"]*params["PS_cell_gon"])     # Gonads
  params["PS_cell_hrt"] <- unname(params["S_cell_hrt"]*params["PS_cell_hrt"])     # Heart
  params["PS_cell_mus"] <- unname(params["S_cell_mus"]*params["PS_cell_mus"])     # Muscles
  params["PS_cell_skin"] <- unname(params["S_cell_skin"]*params["PS_cell_skin"])  # SKin
  params["PS_cell_thy"] <- unname(params["S_cell_thy"]*params["PS_cell_thy"])     # Thymus
  params["PS_cell_bre"] <- unname(params["S_cell_bre"]*params["PS_cell_bre"])     # Breast
  params["PS_cell_lung"] <- unname(params["S_cell_lung"]*params["PS_cell_lung"])  # Lungs
  return(params)
}
