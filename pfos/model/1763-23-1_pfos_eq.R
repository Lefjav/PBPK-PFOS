# 1763-23-1_pfos_eq.R
# Adapted from pfoa/model/335-67-1_pfoa_eq.R for PFOS (CAS 1763-23-1).
# Equations preserved intact.
PBPK_equations <- function(time, y, parms) {
  with(as.list(c(parms, y)), {
    
    #--------------------- Define Concentrations ------------------------------#
    
    # GI Tract
    C_rbc_GI <- m_rbc_GI/V_rbc_GI
    C_int_GI <- m_int_GI/V_int_GI
    C_cell_GI <- m_cell_GI/V_cell_GI
    
    # Portal Vein
    C_rbc_pv <- m_rbc_pv/V_rbc_pv
    C_pls_pv <- m_pls_pv/V_pls_pv
    
    # Liver
    C_rbc_liv <- m_rbc_liv/V_rbc_liv
    C_int_liv <- m_int_liv/V_int_liv
    C_cell_liv <- m_cell_liv/V_cell_liv
    
    # Pancreas
    C_rbc_pan <- m_rbc_pan/V_rbc_pan
    C_int_pan <- m_int_pan/V_int_pan
    C_cell_pan <- m_cell_pan/V_cell_pan
    
    # Spleen
    C_rbc_spl <- m_rbc_spl/V_rbc_spl
    C_int_spl <- m_int_spl/V_int_spl
    C_cell_spl <- m_cell_spl/V_cell_spl                                     
    
    # Kidneys
    C_rbc_kid <- m_rbc_kid/V_rbc_kid
    C_int_kid <- m_int_kid/V_int_kid
    C_cell_kid <- m_cell_kid/(V_cell_kid*(1-a_ptc))
    C_ptc_kid <- m_ptc_kid/(V_cell_kid*a_ptc)
    C_GFR <- m_GFR/V_GFR
    
    # Thyroid
    C_rbc_thr <- m_rbc_thr/V_rbc_thr
    C_int_thr <- m_int_thr/V_int_thr
    C_cell_thr <- m_cell_thr/V_cell_thr
    
    # Adipose
    C_rbc_adi <- m_rbc_adi/V_rbc_adi
    C_int_adi <- m_int_adi/V_int_adi
    C_cell_adi <- m_cell_adi/V_cell_adi
    
    # Bones
    C_rbc_bone <- m_rbc_bone/V_rbc_bone
    C_int_bone <- m_int_bone/V_int_bone
    C_cell_bone <- m_cell_bone/V_cell_bone
    
    # Brain 
    C_rbc_brn <- m_rbc_brn/V_rbc_brn
    C_int_brn <- m_int_brn/V_int_brn
    C_cell_brn <- m_cell_brn/V_cell_brn
    
    # Gonads
    C_rbc_gon <- m_rbc_gon/V_rbc_gon
    C_int_gon <- m_int_gon/V_int_gon
    C_cell_gon <- m_cell_gon/V_cell_gon
    
    # Heart
    C_rbc_hrt <- m_rbc_hrt/V_rbc_hrt
    C_int_hrt <- m_int_hrt/V_int_hrt
    C_cell_hrt <- m_cell_hrt/V_cell_hrt
    
    # Muscle
    C_rbc_mus <- m_rbc_mus/V_rbc_mus
    C_int_mus <- m_int_mus/V_int_mus
    C_cell_mus <- m_cell_mus/V_cell_mus
    
    # Skin
    C_rbc_skin <- m_rbc_skin/V_rbc_skin
    C_int_skin <- m_int_skin/V_int_skin
    C_cell_skin <- m_cell_skin/V_cell_skin
    
    # Thymus
    C_rbc_thy <- m_rbc_thy/V_rbc_thy
    C_int_thy <- m_int_thy/V_int_thy
    C_cell_thy <- m_cell_thy/V_cell_thy
    
    # Breast
    C_rbc_bre <- m_rbc_bre/V_rbc_bre
    C_int_bre <- m_int_bre/V_int_bre
    C_cell_bre <- m_cell_bre/V_cell_bre
    
    # Lungs
    C_rbc_lung <- m_rbc_lung/V_rbc_lung
    C_int_lung <- m_int_lung/V_int_lung
    C_cell_lung <- m_cell_lung/V_cell_lung
    
    # Arterial Blood
    C_rbc_art <- m_rbc_art/V_rbc_art
    C_pls_art <- m_pls_art/V_pls_art
    
    # Venous Blood
    C_rbc_ven <- m_rbc_ven/V_rbc_ven
    C_pls_ven <- m_pls_ven/V_pls_ven
    # end of concentrations definition
    
    
    #----------------- PBPK Mass Balance Equations ----------------------------#
    
    # introduce the exposure routes
    dxdt_oral <- 0
    
    dxdt_inhalation <- 0
    inh_abs_flux     <- f_abs*f_dep*m_inhalation
    inh_swallow_flux <- (1 - f_abs)*f_dep*m_inhalation
    
    dxdt_dermal <- -k_derm_abs*m_dermal
    dermal_flux <- F_abs*k_derm_abs*m_dermal
    
    # GI Tract
    dxdt_stomach <- m_oral + dust_oral_rate + inh_swallow_flux - k_sto*m_stomach
    dxdt_intestine <- k_sto*m_stomach - k_absorption*m_intestine - k_unabsorption*m_intestine
    
    dxdt_rbc_GI <- Q_GI*HCT*(C_rbc_art-C_rbc_GI) + PS_rbc_GI*fu*(C_int_GI - C_rbc_GI/Krbc)
    dxdt_int_GI <- Q_GI*(1-HCT)*(C_pls_art-C_int_GI) - PS_cell_GI*fu*(C_int_GI-C_cell_GI/K_GI) - PS_rbc_GI*fu*(C_int_GI-C_rbc_GI/Krbc) + k_absorption*m_intestine + k_Efflux_bile*m_Bile
    dxdt_cell_GI <- PS_cell_GI*fu*(C_int_GI-C_cell_GI/K_GI)
    dxdt_Feces <- k_Feces*m_Bile + k_unabsorption*m_intestine
    
    # Portal Vein
    dxdt_rbc_pv <- Q_GI*HCT*(C_rbc_GI-C_rbc_pv) + PS_rbc_pv*fu*(C_pls_pv-C_rbc_pv/Krbc)
    dxdt_pls_pv <- Q_GI*(1-HCT)*(C_int_GI-C_pls_pv) - PS_rbc_pv*fu*(C_pls_pv-C_rbc_pv/Krbc)
    
    # Pancreas
    dxdt_rbc_pan <- Q_pan*HCT*(C_rbc_art-C_rbc_pan) + PS_rbc_pan*fu*(C_int_pan-C_rbc_pan/Krbc)
    dxdt_int_pan <- Q_pan*(1-HCT)*(C_pls_art-C_int_pan) - PS_cell_pan*fu*(C_int_pan-C_cell_pan/K_pan) - PS_rbc_pan*fu*(C_int_pan-C_rbc_pan/Krbc)
    dxdt_cell_pan <- PS_cell_pan*fu*(C_int_pan-C_cell_pan/K_pan)
    
    # Spleen
    dxdt_rbc_spl <- Q_spl*HCT*(C_rbc_art-C_rbc_spl) + PS_rbc_spl*fu*(C_int_spl-C_rbc_spl/Krbc)
    dxdt_int_spl <- Q_spl*(1-HCT)*(C_pls_art-C_int_spl) - PS_cell_spl*fu*(C_int_spl-C_cell_spl/K_spl) - PS_rbc_spl*fu*(C_int_spl-C_rbc_spl/Krbc)
    dxdt_cell_spl <- PS_cell_spl*fu*(C_int_spl-C_cell_spl/K_spl)
    
    # Liver
    AmountToCells_liver <- vmax_OATP1B1*C_int_liv*fu/(km_OATP1B1+C_int_liv*fu) + vmax_OATP1B3*C_int_liv*fu/(km_OATP1B3+C_int_liv*fu) + vmax_OATP2B1*C_int_liv*fu/(km_OATP2B1+C_int_liv*fu) + vmax_NTCP*C_int_liv*fu/(km_NTCP+C_int_liv*fu)
    Bile_mass <- k_bile*C_cell_liv*V_cell_liv*fu
    
    dxdt_rbc_liv <- HCT*(Q_liv*C_rbc_art+Q_pv*C_rbc_pv+Q_pan*C_rbc_pan+Q_spl*C_rbc_spl) - (Q_liv+Q_pv+Q_pan+Q_spl)*HCT*C_rbc_liv + PS_rbc_liv*fu*(C_int_liv-C_rbc_liv/Krbc)
    dxdt_int_liv <- (Q_liv*C_pls_art+Q_pv*C_pls_pv+Q_pan*C_int_pan+Q_spl*C_int_spl)*(1-HCT) - (Q_liv+Q_pv+Q_pan+Q_spl)*(1-HCT)*C_int_liv - PS_cell_liv*fu*(C_int_liv-C_cell_liv/K_liv) - PS_rbc_liv*fu*(C_int_liv-C_rbc_liv/Krbc) - AmountToCells_liver
    dxdt_cell_liv <- PS_cell_liv*fu*(C_int_liv - C_cell_liv/K_liv) + AmountToCells_liver - Bile_mass
    dxdt_Bile <- Bile_mass - k_Feces*m_Bile - k_Efflux_bile*m_Bile
    
    # Kidneys
    AmountToCells_Basolateral <- vmax_OAT1*C_int_kid*fu/(km_OAT1+C_int_kid*fu) + vmax_OAT3*C_int_kid*fu/(km_OAT3+C_int_kid*fu)
    AmountToCells_Apical <- vmax_OAT4*C_GFR/(km_OAT4+C_GFR) + vmax_URAT1*C_GFR/(km_URAT1+C_GFR)
    
    dxdt_rbc_kid <- Q_kid*HCT*(C_rbc_art-C_rbc_kid) + PS_rbc_kid*fu*(C_int_kid-C_rbc_kid/Krbc)
    dxdt_int_kid <- Q_kid*(1-HCT)*(C_pls_art-C_int_kid) - PS_cell_kid*fu*(C_int_kid-C_cell_kid/K_kid) - PS_rbc_kid*fu*(C_int_kid-C_rbc_kid/Krbc) - C_int_kid*GFR*fu - AmountToCells_Basolateral - K_diff_kid*(C_int_kid-C_ptc_kid) + K_Efflux_kid*m_ptc_kid
    dxdt_cell_kid <- PS_cell_kid*fu*(C_int_kid-C_cell_kid/K_kid)
    dxdt_ptc_kid <- K_diff_kid*(C_int_kid-C_ptc_kid) + AmountToCells_Basolateral + AmountToCells_Apical - K_Efflux_kid*m_ptc_kid
    dxdt_GFR <- C_int_kid*GFR*fu - AmountToCells_Apical - k_URN*m_GFR
    dxdt_URN <- k_URN*m_GFR
    
    # Thyroid
    dxdt_rbc_thr <- Q_thr*HCT*(C_rbc_art-C_rbc_thr) + PS_rbc_thr*fu*(C_int_thr-C_rbc_thr/Krbc)
    dxdt_int_thr <- Q_thr*(1-HCT)*(C_pls_art-C_int_thr) - PS_cell_thr*fu*(C_int_thr-C_cell_thr/K_thr) - PS_rbc_thr*fu*(C_int_thr-C_rbc_thr/Krbc)
    dxdt_cell_thr <- PS_cell_thr*fu*(C_int_thr-C_cell_thr/K_thr)
    
    # Adipose
    dxdt_rbc_adi <- Q_adi*HCT*(C_rbc_art-C_rbc_adi) + PS_rbc_adi*fu*(C_int_adi-C_rbc_adi/Krbc)
    dxdt_int_adi <- Q_adi*(1-HCT)*(C_pls_art-C_int_adi) - PS_cell_adi*fu*(C_int_adi-C_cell_adi/K_adi) - PS_rbc_adi*fu*(C_int_adi-C_rbc_adi/Krbc)
    dxdt_cell_adi <- PS_cell_adi*fu*(C_int_adi-C_cell_adi/K_adi)
    
    # Bones
    dxdt_rbc_bone <- Q_bone*HCT*(C_rbc_art-C_rbc_bone) + PS_rbc_bone*fu*(C_int_bone-C_rbc_bone/Krbc)
    dxdt_int_bone <- Q_bone*(1-HCT)*(C_pls_art-C_int_bone) - PS_cell_bone*fu*(C_int_bone-C_cell_bone/K_bone) - PS_rbc_bone*fu*(C_int_bone-C_rbc_bone/Krbc)
    dxdt_cell_bone <- PS_cell_bone*fu*(C_int_bone-C_cell_bone/K_bone)
    
    # Brain 
    dxdt_rbc_brn <- Q_brn*HCT*(C_rbc_art-C_rbc_brn) + PS_rbc_brn*fu*(C_int_brn-C_rbc_brn/Krbc)
    dxdt_int_brn <- Q_brn*(1-HCT)*(C_pls_art-C_int_brn) - PS_cell_brn*fu*(C_int_brn-C_cell_brn/K_brn) - PS_rbc_brn*fu*(C_int_brn-C_rbc_brn/Krbc)
    dxdt_cell_brn <- PS_cell_brn*fu*(C_int_brn-C_cell_brn/K_brn)
    
    # Gonads
    dxdt_rbc_gon <- Q_gon*HCT*(C_rbc_art-C_rbc_gon) + PS_rbc_gon*fu*(C_int_gon-C_rbc_gon/Krbc)
    dxdt_int_gon <- Q_gon*(1-HCT)*(C_pls_art-C_int_gon) - PS_cell_gon*fu*(C_int_gon-C_cell_gon/K_gon) - PS_rbc_gon*fu*(C_int_gon-C_rbc_gon/Krbc)
    dxdt_cell_gon <- PS_cell_gon*fu*(C_int_gon-C_cell_gon/K_gon)
    
    # Heart
    dxdt_rbc_hrt <- Q_hrt*HCT*(C_rbc_art-C_rbc_hrt) + PS_rbc_hrt*fu*(C_int_hrt-C_rbc_hrt/Krbc)
    dxdt_int_hrt <- Q_hrt*(1-HCT)*(C_pls_art-C_int_hrt) - PS_cell_hrt*fu*(C_int_hrt-C_cell_hrt/K_hrt) - PS_rbc_hrt*fu*(C_int_hrt-C_rbc_hrt/Krbc)
    dxdt_cell_hrt <- PS_cell_hrt*fu*(C_int_hrt-C_cell_hrt/K_hrt)
    
    # Muscle
    dxdt_rbc_mus <- Q_mus*HCT*(C_rbc_art-C_rbc_mus) + PS_rbc_mus*fu*(C_int_mus-C_rbc_mus/Krbc)
    dxdt_int_mus <- Q_mus*(1-HCT)*(C_pls_art-C_int_mus) - PS_cell_mus*fu*(C_int_mus-C_cell_mus/K_mus) - PS_rbc_mus*fu*(C_int_mus-C_rbc_mus/Krbc)
    dxdt_cell_mus <- PS_cell_mus*fu*(C_int_mus-C_cell_mus/K_mus)
    
    # Skin
    dxdt_rbc_skin <- Q_skin*HCT*(C_rbc_art-C_rbc_skin) + PS_rbc_skin*fu*(C_int_skin-C_rbc_skin/Krbc)
    dxdt_int_skin <- Q_skin*(1-HCT)*(C_pls_art-C_int_skin) - PS_cell_skin*fu*(C_int_skin-C_cell_skin/K_skin) - PS_rbc_skin*fu*(C_int_skin-C_rbc_skin/Krbc) + dermal_flux
    dxdt_cell_skin <- PS_cell_skin*fu*(C_int_skin-C_cell_skin/K_skin)
    
    # Thymus
    dxdt_rbc_thy <- Q_thy*HCT*(C_rbc_art-C_rbc_thy) + PS_rbc_thy*fu*(C_int_thy-C_rbc_thy/Krbc)
    dxdt_int_thy <- Q_thy*(1-HCT)*(C_pls_art-C_int_thy) - PS_cell_thy*fu*(C_int_thy-C_cell_thy/K_thy) - PS_rbc_thy*fu*(C_int_thy-C_rbc_thy/Krbc)
    dxdt_cell_thy <- PS_cell_thy*fu*(C_int_thy-C_cell_thy/K_thy)
    
    # Breast
    dxdt_rbc_bre <- Q_bre*HCT*(C_rbc_art-C_rbc_bre) + PS_rbc_bre*fu*(C_int_bre-C_rbc_bre/Krbc)
    dxdt_int_bre <- Q_bre*(1-HCT)*(C_pls_art-C_int_bre) - PS_cell_bre*fu*(C_int_bre-C_cell_bre/K_bre) - PS_rbc_bre*fu*(C_int_bre-C_rbc_bre/Krbc)
    dxdt_cell_bre <- PS_cell_bre*fu*(C_int_bre-C_cell_bre/K_bre)
    
    # Lungs
    dxdt_rbc_lung <- Q_TOT*HCT*(C_rbc_ven-C_rbc_lung) + PS_rbc_lung*fu*(C_int_lung-C_rbc_lung/Krbc)
    dxdt_int_lung <- Q_TOT*(1-HCT)*(C_pls_ven - C_int_lung) - PS_cell_lung*fu*(C_int_lung-C_cell_lung/K_lung) - PS_rbc_lung*fu*(C_int_lung-C_rbc_lung/Krbc) + inh_abs_flux
    dxdt_cell_lung <- PS_cell_lung*fu*(C_int_lung-C_cell_lung/K_lung)
    
    # Arterial Blood
    dxdt_rbc_art <- (Q_lung*C_rbc_lung - Q_TOT*C_rbc_art)*HCT + PS_rbc_art*fu*(C_pls_art-C_rbc_art/Krbc)
    dxdt_pls_art <- (Q_lung*C_int_lung - Q_TOT*C_pls_art)*(1-HCT) - PS_rbc_art*fu*(C_pls_art-C_rbc_art/Krbc)
    
    # Venous Blood
    dxdt_rbc_ven <- (Q_kid*C_rbc_kid + Q_hrt*C_rbc_hrt + Q_gon*C_rbc_gon + Q_brn*C_rbc_brn + Q_mus*C_rbc_mus + Q_adi*C_rbc_adi + Q_bone*C_rbc_bone + Q_skin*C_rbc_skin + Q_bre*C_rbc_bre + Q_thy*C_rbc_thy + Q_thr*C_rbc_thr + (Q_liv+Q_pv+Q_pan+Q_spl)*C_rbc_liv - Q_lung*C_rbc_ven)*HCT + PS_rbc_ven*fu*(C_pls_ven-C_rbc_ven/Krbc)
    dxdt_pls_ven <- (Q_kid*C_int_kid + Q_hrt*C_int_hrt + Q_gon*C_int_gon + Q_brn*C_int_brn + Q_mus*C_int_mus + Q_adi*C_int_adi + Q_bone*C_int_bone + Q_skin*C_int_skin + Q_bre*C_int_bre + Q_thy*C_int_thy + Q_thr*C_int_thr + (Q_liv+Q_pv+Q_pan+Q_spl)*C_int_liv - Q_lung*C_pls_ven)*(1-HCT) - PS_rbc_ven*fu*(C_pls_ven-C_rbc_ven/Krbc)
    # end of PBPK equations
    
    
    #----------------- list of elements to be returned ------------------------#
    return(list(c(dxdt_oral,     dxdt_inhalation, dxdt_dermal,   dxdt_stomach, dxdt_intestine,     # exposure inputs
                  dxdt_rbc_GI,   dxdt_int_GI,     dxdt_cell_GI,  dxdt_Feces,                       # GI Tract
                  dxdt_rbc_pv,   dxdt_pls_pv,                                                      # Portal Vein
                  dxdt_rbc_liv,  dxdt_int_liv,    dxdt_cell_liv, dxdt_Bile,                        # Liver
                  dxdt_rbc_pan,  dxdt_int_pan,    dxdt_cell_pan,                                   # Pancreas
                  dxdt_rbc_spl,  dxdt_int_spl,    dxdt_cell_spl,                                   # Spleen
                  dxdt_rbc_kid,  dxdt_int_kid,    dxdt_cell_kid, dxdt_ptc_kid, dxdt_GFR, dxdt_URN, # Kidneys
                  dxdt_rbc_thr,  dxdt_int_thr,    dxdt_cell_thr,                                   # Thyroid
                  dxdt_rbc_adi,  dxdt_int_adi,    dxdt_cell_adi,                                   # Adipose
                  dxdt_rbc_bone, dxdt_int_bone,   dxdt_cell_bone,                                  # Bones
                  dxdt_rbc_brn,  dxdt_int_brn,    dxdt_cell_brn,                                   # Brain 
                  dxdt_rbc_gon,  dxdt_int_gon,    dxdt_cell_gon,                                   # Gonads
                  dxdt_rbc_hrt,  dxdt_int_hrt,    dxdt_cell_hrt,                                   # Heart
                  dxdt_rbc_mus,  dxdt_int_mus,    dxdt_cell_mus,                                   # Muscle
                  dxdt_rbc_skin, dxdt_int_skin,   dxdt_cell_skin,                                  # Skin
                  dxdt_rbc_thy,  dxdt_int_thy,    dxdt_cell_thy,                                   # Thymus
                  dxdt_rbc_bre,  dxdt_int_bre,    dxdt_cell_bre,                                   # Breast
                  dxdt_rbc_lung, dxdt_int_lung,   dxdt_cell_lung,                                  # Lungs
                  dxdt_rbc_art,  dxdt_pls_art,                                                     # Arterial Blood
                  dxdt_rbc_ven,  dxdt_pls_ven),                                                    # Venous Blood 
                c("C_rbc_GI" = C_rbc_GI,     "C_int_GI" = C_int_GI,     "C_cell_GI" = C_cell_GI,
                  "C_rbc_pv" = C_rbc_pv,     "C_pls_pv" = C_pls_pv,
                  "C_rbc_liv" = C_rbc_liv,   "C_int_liv" = C_int_liv,   "C_cell_liv" = C_cell_liv,
                  "C_rbc_pan" = C_rbc_pan,   "C_int_pan" = C_int_pan,   "C_cell_pan" = C_cell_pan,
                  "C_rbc_spl" = C_rbc_spl,   "C_int_spl" = C_int_spl,   "C_cell_spl" = C_cell_spl,
                  "C_rbc_kid" = C_rbc_kid,   "C_int_kid" = C_int_kid,   "C_cell_kid" = C_cell_kid, "C_ptc_kid" = C_ptc_kid, "C_GFR" = C_GFR,
                  "C_rbc_thr" = C_rbc_thr,   "C_int_thr" = C_int_thr,   "C_cell_thr" = C_cell_thr,
                  "C_rbc_adi" = C_rbc_adi,   "C_int_adi" = C_int_adi,   "C_cell_adi" = C_cell_adi,
                  "C_rbc_bone" = C_rbc_bone, "C_int_bone" = C_int_bone, "C_cell_bone" = C_cell_bone,
                  "C_rbc_brn" = C_rbc_brn,   "C_int_brn" = C_int_brn,   "C_cell_brn" = C_cell_brn,
                  "C_rbc_gon" = C_rbc_gon,   "C_int_gon" = C_int_gon,   "C_cell_gon" = C_cell_gon,
                  "C_rbc_hrt" = C_rbc_hrt,   "C_int_hrt" = C_int_hrt,   "C_cell_hrt" = C_cell_hrt,
                  "C_rbc_mus" = C_rbc_mus,   "C_int_mus" = C_int_mus,   "C_cell_mus" = C_cell_mus,
                  "C_rbc_skin" = C_rbc_skin, "C_int_skin" = C_int_skin, "C_cell_skin" = C_cell_skin,
                  "C_rbc_thy" = C_rbc_thy,   "C_int_thy" = C_int_thy,   "C_cell_thy" = C_cell_thy,
                  "C_rbc_bre" = C_rbc_bre,   "C_int_bre" = C_int_bre,   "C_cell_bre" = C_cell_bre,
                  "C_rbc_lung" = C_rbc_lung, "C_int_lung" = C_int_lung, "C_cell_lung" = C_cell_lung,
                  "C_rbc_art" = C_rbc_art,   "C_pls_art" = C_pls_art,
                  "C_rbc_ven"  = C_rbc_ven,  "C_pls_ven" = C_pls_ven)))
  })
}