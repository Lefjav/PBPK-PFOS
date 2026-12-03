rm(list = ls())
gc()
cat("\014")
Sys.setenv("SHLIB_CFLAGS" = "-O3")

#---------------------- Libraries ---------------------------------------------#
suppressMessages(suppressPackageStartupMessages(suppressWarnings({
  library(deSolve)
  library(MCSimMod)
  library(BayesianTools)
  library(ggplot2)
  library(extrafont)
  library(dplyr)
  library(tibble)
  library(dplyr)
  library(lubridate)
  library(coda)
  library(readr)
  library(jsonlite)
  library(compiler)
  library(flextable)
  library(stringr)
})))
suppressMessages(loadfonts(device = "win"))


#----------------- Add the paths to data --------------------------------------#

# import the path by using here package
if (Sys.info()[[4]] == "581122ADE616") {
  
  path_to_INTEGRA <- "E:/Dropbox/Projects/Parc/WP8/INTEGRA/"
  path_to_folder <- "E:/Dropbox/Projects/Envesome/Inform Doses/"
} else if (Sys.info()[[4]] == "LAPTOP-40OE00LB") {
  
  path_to_INTEGRA <- "C:/Users/karak/Dropbox/Projects/Parc/WP8/INTEGRA/"
  path_to_folder <- "C:/Users/karak/Dropbox/Projects/Envesome/Inform Doses/"
} else if (Sys.info()[[4]] == "LAPTOP-UOMUPJCN") {
  
  path_to_INTEGRA <- "C:/Users/mertz/Dropbox/INTEGRA/"
  path_to_folder <- "C:/Users/mertz/Dropbox/Inform Doses/"
} else {
  
}

#----------------- Data definition --------------------------------------------#

# define the model that will be used
model <- "335-67-1_pfoa"

# define chemical
chemical <- "PFOA"

# define the free cores
free_cores <- 2L

# initial conditions specification
ini_conds <- c(m_oral = 0, m_inhalation = 0, m_dermal = 0, m_stomach = 0, m_intestine = 0, m_rbc_GI = 0, m_int_GI = 0, m_cell_GI = 0, m_Feces = 0, m_rbc_pv = 0, m_pls_pv = 0, m_rbc_liv = 0, m_int_liv = 0, m_cell_liv = 0, m_Bile = 0, m_rbc_pan = 0, m_int_pan = 0, m_cell_pan = 0, m_rbc_spl = 0, m_int_spl = 0, m_cell_spl = 0, m_rbc_kid = 0, m_int_kid = 0, m_cell_kid = 0, m_ptc_kid = 0, m_GFR = 0, m_URN = 0, m_rbc_thr = 0, m_int_thr = 0, m_cell_thr = 0, m_rbc_adi = 0, m_int_adi = 0, m_cell_adi = 0, m_rbc_bone = 0, m_int_bone = 0, m_cell_bone = 0, m_rbc_brn = 0, m_int_brn = 0, m_cell_brn = 0, m_rbc_gon = 0, m_int_gon = 0, m_cell_gon = 0, m_rbc_hrt = 0, m_int_hrt = 0, m_cell_hrt = 0, m_rbc_mus = 0, m_int_mus = 0, m_cell_mus = 0, m_rbc_skin = 0, m_int_skin = 0, m_cell_skin = 0, m_rbc_thy = 0, m_int_thy = 0, m_cell_thy = 0, m_rbc_bre = 0, m_int_bre = 0, m_cell_bre = 0, m_rbc_lung = 0, m_int_lung = 0, m_cell_lung = 0, m_rbc_art = 0, m_pls_art = 0, m_rbc_ven = 0, m_pls_ven = 0)

# size value for plots
size <- 20

#----------------- Load and import functions ----------------------------------#

# import the PBPK model
source(file.path("pfoa", "model", paste0(model, "_eq.R")))

# import INTEGRA fuctionalities
source(file.path("functions", "functions.R"))              # PBPK functions
source(file.path("functions", "PartitionCoefficients.R"))   # Partition Coefficients estimation
source(file.path("functions", "PS_Estimation.R"))           # Permeability estimation

# this function is used to specify the parameter values to run the model
source(file.path("pfoa", "model", paste0(model, "_ps.R")))


#----------------- Load Physiological data ------------------------------------#

# define Gender
Gender <- 1

# define Age
Age <- 25

# import physiological parameters
physiological_parameters <- readxl::read_xlsx(file.path("pfoa", "calibration", "PHYSIOLOGICAL.xlsx"), sheet = "INTEGRA 2.0")

# Execute the function and store the results in the list "Body"
Body <- generate_body_data(Gender = Gender, path_to_folder = file.path("pfoa", "calibration"))
suppressWarnings(remove(generate_body_data))

# import cardiac output fractions in order to calculate volumetric flows
CardiacOutputFractions <- readxl::read_xlsx(file.path("pfoa", "calibration", "PHYSIOLOGICAL.xlsx"), sheet = "% cardiac output")

Q_TOT_coef1 <- 60*0.2519
Q_TOT_coef2 <- 0.7609
Q_sto <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Stomach and oesophagus"), "Males"]))   #  Stomach and oesophagus coefficient
Q_sin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Small intestine"), "Males"]))          #  Small intestine coefficient
Q_lin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Large intestine"), "Males"]))          #  Large intestine coefficient
Q_pan <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Pancreas"), "Males"]))                 #  Pancreas coefficient
Q_spl <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Spleen"), "Males"]))                   #  Spleen coefficient
Q_liv <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Liver"), "Males"]))                    #  Liver coefficient
Q_thr <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Thyroid"), "Males"]))                  #  Thyroid coefficient
Q_kid <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Kidneys"), "Males"]))                  #  Kidney coefficient
Q_adi <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Adipose"), "Males"]))                  #  Adipose coefficient
Q_brm <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Red Marrow"), "Males"]))        #  Bones: Red Marrow coefficient
Q_btb <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Trabecular bone"), "Males"]))   #  Bones: Trabecular bone coefficient
Q_bcb <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Cortical bone"), "Males"]))     #  Bones: Cortical bone coefficient
Q_bos <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Other skeleton"), "Males"]))    #  Bones: Other skeleton coefficient
Q_brn <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Brain"), "Males"]))                    #  Brain coefficient
Q_gon <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Gonads"), "Males"]))                   #  Gonads coefficient
Q_hrt <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Coronary tissue"), "Males"]))          #  Heart coefficient
Q_mus <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skeletal muscle"), "Males"]))          #  Muscles coefficient
Q_skin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skin"), "Males"]))                    #  Skin coefficient
Q_thy <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Lymph nodes"), "Males"]))              #  Thymus coefficient
Q_bre <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Breast"), "Males"]))                   #  Breast coefficient


#--- partial tissue fractions
# import the organs compostion
OrganFractions <- readxl::read_xlsx(file.path("pfoa", "calibration", "PHYSIOLOGICAL.xlsx"), sheet = "OrganFractions")

# define fractions
f_vas_GI <- OrganFractions$Vascular[OrganFractions$Tissue == "GI Tract"]        # GI Tract
f_int_GI <- OrganFractions$Interstitial[OrganFractions$Tissue == "GI Tract"]
f_cell_GI <- OrganFractions$Cellular[OrganFractions$Tissue == "GI Tract"]

f_vas_liv <- OrganFractions$Vascular[OrganFractions$Tissue == "Liver"]          # Liver
f_int_liv <- OrganFractions$Interstitial[OrganFractions$Tissue == "Liver"]
f_cell_liv <- OrganFractions$Cellular[OrganFractions$Tissue == "Liver"]    

f_vas_pan <- OrganFractions$Vascular[OrganFractions$Tissue == "Pancreas"]       # Pancreas
f_int_pan <- OrganFractions$Interstitial[OrganFractions$Tissue == "Pancreas"]
f_cell_pan <- OrganFractions$Cellular[OrganFractions$Tissue == "Pancreas"]    

f_vas_spl <- OrganFractions$Vascular[OrganFractions$Tissue == "Spleen"]         # Spleen
f_int_spl <- OrganFractions$Interstitial[OrganFractions$Tissue == "Spleen"]
f_cell_spl <- OrganFractions$Cellular[OrganFractions$Tissue == "Spleen"]    

f_vas_thr <- OrganFractions$Vascular[OrganFractions$Tissue == "Thyroid"]        # Thyroid
f_int_thr <- OrganFractions$Interstitial[OrganFractions$Tissue == "Thyroid"]
f_cell_thr <- OrganFractions$Cellular[OrganFractions$Tissue == "Thyroid"]    

f_vas_kid <- OrganFractions$Vascular[OrganFractions$Tissue == "Kidneys"]        # Kidneys
f_int_kid <- OrganFractions$Interstitial[OrganFractions$Tissue == "Kidneys"]
f_cell_kid <- OrganFractions$Cellular[OrganFractions$Tissue == "Kidneys"]

f_vas_adi <- OrganFractions$Vascular[OrganFractions$Tissue == "Adipose"]        # Adipose
f_int_adi <- OrganFractions$Interstitial[OrganFractions$Tissue == "Adipose"]
f_cell_adi <- OrganFractions$Cellular[OrganFractions$Tissue == "Adipose"]  

f_vas_bone <- OrganFractions$Vascular[OrganFractions$Tissue == "Bones"]         # Bones
f_int_bone <- OrganFractions$Interstitial[OrganFractions$Tissue == "Bones"]  
f_cell_bone <- OrganFractions$Cellular[OrganFractions$Tissue == "Bones"] 

f_vas_brn <- OrganFractions$Vascular[OrganFractions$Tissue == "Brain"]          # Brain 
f_int_brn <- OrganFractions$Interstitial[OrganFractions$Tissue == "Brain"] 
f_cell_brn <- OrganFractions$Cellular[OrganFractions$Tissue == "Brain"]      

f_vas_gon <- OrganFractions$Vascular[OrganFractions$Tissue == "Gonads"]         # Gonads
f_int_gon <- OrganFractions$Interstitial[OrganFractions$Tissue == "Gonads"]
f_cell_gon <- OrganFractions$Cellular[OrganFractions$Tissue == "Gonads"]

f_vas_hrt <- OrganFractions$Vascular[OrganFractions$Tissue == "Heart"]          # Heart
f_int_hrt <- OrganFractions$Interstitial[OrganFractions$Tissue == "Heart"]
f_cell_hrt <- OrganFractions$Cellular[OrganFractions$Tissue == "Heart"]

f_vas_mus <- OrganFractions$Vascular[OrganFractions$Tissue == "Muscle"]         # Muscle
f_int_mus <- OrganFractions$Interstitial[OrganFractions$Tissue == "Muscle"]
f_cell_mus <- OrganFractions$Cellular[OrganFractions$Tissue == "Muscle"]

f_vas_skin <- OrganFractions$Vascular[OrganFractions$Tissue == "Skin"]          # Skin
f_int_skin <- OrganFractions$Interstitial[OrganFractions$Tissue == "Skin"]
f_cell_skin <- OrganFractions$Cellular[OrganFractions$Tissue == "Skin"]

f_vas_thy <- OrganFractions$Vascular[OrganFractions$Tissue == "Thymus"]         # Thymus
f_int_thy <- OrganFractions$Interstitial[OrganFractions$Tissue == "Thymus"] 
f_cell_thy <- OrganFractions$Cellular[OrganFractions$Tissue == "Thymus"]

f_vas_bre <- OrganFractions$Vascular[OrganFractions$Tissue == "Breast"]         # Breast
f_int_bre <- OrganFractions$Interstitial[OrganFractions$Tissue == "Breast"]
f_cell_bre <- OrganFractions$Cellular[OrganFractions$Tissue == "Breast"]

f_vas_lung <- OrganFractions$Vascular[OrganFractions$Tissue == "Lungs"]         # Lungs
f_int_lung <- OrganFractions$Interstitial[OrganFractions$Tissue == "Lungs"]
f_cell_lung <- OrganFractions$Cellular[OrganFractions$Tissue == "Lungs"] 
rm(OrganFractions)


#--- Tissue Volume coefficients
V_art <- 0.691                                  # Arterial Blood
V_ven <- 0.691                                  # Venous Blood
V_GI <- 1.737                                   # GI Tract
V_pv <- 1.037                                   # Portal Vein
V_liv <- 2.357                                  # Liver
V_pan <- 0.00148                                # Pancreas: https://doi.org/10.1016/j.yrtph.2013.10.005
V_spl <- 0.0021                                 # Spleen: https://doi.org/10.1016/j.yrtph.2010.01.005
V_thr <- 0.000274                               # Thyroid: https://doi.org/10.1016/j.yrtph.2010.01.005
V_kid <- 0.438                                  # Kidneys
V_adi <- 14.360                                 # Adipose
V_bone <- 11.818                                # Bones
V_brn <- 1.508                                  # Brain
V_gon <- 0.040                                  # Gonads
V_hrt <- 0.417                                  # Heart
V_mus <- 32.338                                 # Muscle
V_skin <- 0.600                                 # Skin
V_thy <- 0.02439024                             # Thymus
V_bre <- 0.000342/(1 + exp(-1.42*25 + 20.1))    # Breast
V_lung <- 1.294                                 # Lungs
V_GFR <- 0.0004                                 # filtrate volume (GFR): http://dx.doi.org/10.1016/j.taap.2017.07.001

# introduce urine void
kvoid <- 1.5/24 # daily urine volume rate (L/hr); https://www.google.com/search?q=what+is+the+daily+void+volume+for+an+individual%3F+in+L%2Fday.+An+average+value&rlz=1C1FHFK_enGR1138GR1138&oq=what+is+the+daily+void+volume+for+an+individual%3F+in+L%2Fday.+An+average+value&gs_lcrp=EgZjaHJvbWUyBggAEEUYOTIHCAEQIRiPAtIBBzI0N2owajeoAgCwAgA&sourceid=chrome&ie=UTF-8

# liver density [1]: value, [2]:sd, [3]: min, [4]: max
liver_density <- c(as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "liver_density")]), as.numeric(physiological_parameters$stddev[which(physiological_parameters$`Parameter name` == "liver_density")]), as.numeric(physiological_parameters$Min[which(physiological_parameters$`Parameter name` == "liver_density")]), as.numeric(physiological_parameters$Max[which(physiological_parameters$`Parameter name` == "liver_density")]))

#--- Rest of the physiological parameters
GFR <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "GRFC_males")])                          # (L/h/kg). Glomerular filtration. 
hepatocytes_gLiver <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "hepatocytes_gLiver")])   # hepatocytes/g liver
protein_hepatocytes <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "protein_hepatocytes")]) # pg protein/hepatocyte
PTCs_gKidney <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "PTCs_gKidney")])               # Amount of PTCs/g Kidney
kidney_density <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "kidney_density")])           # (g/L). Kidney density
a_ptc <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "a_ptc")])                             # volume of proximal tubule cells (L/g kidney) (60 million PTC cells/gram kidney, 1 PTC = 2250 um3) CHECK
protein_PTCs <- as.numeric(physiological_parameters$value[which(physiological_parameters$`Parameter name` == "protein_PTCs")])               # mg protein/PTC



#----------------- Chemical specific parameters -------------------------------#

#--- Chemical specific parameters
# molecular weight
MW <- 414.07 # (g/mol).

# fraction unbound
fu <- 0.001 # (unitless).

# rate of clearance of PFOA from bile to blood
k_Efflux_bile <- 0.195

# rate of unabsorbed dose to appear in feces (1/(h*BW^-0.25)) (fit to data)
k_unabsorption <- 6E-07

# rate of absorbed dose from GI Tract to blood
k_absorption <- 3

# rate of absorbed dose from dermal (Abraham 2022: 10.1016/j.envint.2022.107549)
k_derm_abs <- 0.212/24   # 1/h
F_abs <- 0.016368

# rate of urine elimination from urine storage (male) (1/(h*BW^-0.25))(fit to data)
k_URN <- 0.06

# biliary elimination rate ((male); liver to feces storage (1/(h*BW^-0.25)); fit to data
k_bile <- 0.0035

# absorption rate to stomach (1/(h*BW^-0.25)); fit to data
k_sto <- 2

# excretion rate to feces (1/(h*BW^-0.25)); fit to data
k_Feces <- 1.40

# diffusion rate from proximal tubule cells 
K_diff_kid <- 0.001 # (L/h)
K_Efflux_kid <- 1.05


# estimate partition coefficients with Rodgers and Rowland method. 
PCs <- PartitionCoefficients(ion_type = 3, logP_octanol = 3.6, logP_vegoil = NULL, fu_plasma = fu, pKa_acid = 3.8, pKa_base = NULL, BP = 0.55025)

K_GI <- PCs$K_GI     # GI tract
K_liv <- PCs$K_liv   # liver
K_pan <- PCs$K_pan   # pancreas
K_spl <- PCs$K_spl   # spleen
K_thr <- PCs$K_thr   # thyroid
K_kid <- PCs$K_kid   # kidney
K_adi <- PCs$K_adi   # adipose
K_bone <- PCs$K_bone # bones
K_brn <- PCs$K_brn   # brain
K_gon <- PCs$K_gon   # gonads 
K_hrt <- PCs$K_hrt   # heart
K_mus <- PCs$K_mus   # muscle
K_skin <- PCs$K_skin # skin
K_thy <- PCs$K_thy   # thymus
K_bre <- PCs$K_bre   # breast
K_lung <- PCs$K_lung # lungs
Krbc <- PCs$Krbc     # Red blood cells


# import scale factors for transporters (dimensionless)
SF1 <- 0.008
SF2 <- 0.005


#--- Liver Transporter kinetics

# Michaelis-Menten constant in OATP1B1
km_OATP1B1 <- c(52.65,	23.28)                       # (umol/L); mean value and standard deviation
km_OATP1B1 <- km_OATP1B1*MW                          # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in OATP1B1
vmax_OATP1B1 <- c(2305,	295)                         # (pmol/mg protein/min); mean value and standard deviation

# Michaelis-Menten constant in km_OATP1B3
km_OATP1B3 <- c(91.61, 47.7)                         # (umol/L); mean value and standard deviation
km_OATP1B3 <- km_OATP1B3*MW                          # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in vmax_OATP1B3
vmax_OATP1B3 <- c(2694, 470)                         # (pmol/mg protein/min); mean value and standard deviation

# Michaelis-Menten constant in OATP2B1
km_OATP2B1 <- c(148.68, 132.89)                      # (umol/L); mean value and standard deviation
km_OATP2B1 <- km_OATP2B1*MW                          # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in OATP2B1
vmax_OATP2B1 <- c(1493, 543)                         # (pmol/mg protein/min); mean value and standard deviation

# Michaelis-Menten constant in NTCP
km_NTCP <- c(458.72, 362.09)                         # (umol/L); mean value and standard deviation
km_NTCP <- km_NTCP*MW                                # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in NTCP
vmax_NTCP <- c(2995, 1482)                           # (pmol/mg protein/min); mean value and standard deviation


#--- Kidney Transporter kinetics

# Michaelis-Menten constant in OAT1
km_OAT1 <- c(48, 6.4)                                # (umol/L); mean value and standard deviation
km_OAT1 <- km_OAT1*MW                                # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in OAT1
vmax_OAT1 <- c(479.3, 19.9)                          # (pmol/mg protein/min); mean value and standard deviation

# Michaelis-Menten constant in OAT3
km_OAT3 <- c(49.1, 21.4)                             # (umol/L); mean value and standard deviation
km_OAT3 <- km_OAT3*MW                                # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in OAT3
vmax_OAT3 <- c(399.1, 54)                            # (pmol/mg protein/min); mean value and standard deviation

# Michaelis-Menten constant in OAT4
km_OAT4 <- c(310.3, 30.1)                            # (umol/L); mean value and standard deviation
km_OAT4 <- km_OAT4*MW                                # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in OAT4
vmax_OAT4 <- c(37400, 12500)                         # (pmol/mg protein/min); mean value and standard deviation

# Michaelis-Menten constant in URAT1
km_URAT1 <- c(64.1, 30.5)                            # (umol/L); mean value and standard deviation
km_URAT1 <- km_URAT1*MW                              # (ug/L); mean value and standard deviation

# Michaelis-Menten maximal velocity in URAT1
vmax_URAT1 <- c(323600, 89800)                       # (pmol/mg protein/min); mean value and standard deviation


#--- Permeability surface areas
# introduce permeabilities
PS <- lapply(MW, permeability_estimator)
PS <- PS[[1]]

# Red Blood Cells
PS_rbc_GI <- unname(PS["GIT"])     # GI Tract
PS_rbc_pv <- unname(PS["PV"])      # Portal Vein
PS_rbc_liv <- unname(PS["Liv"])    # Liver
PS_rbc_pan <- unname(PS["Pan"])    # Pancreas
PS_rbc_spl <- unname(PS["Spl"])    # Spleen
PS_rbc_thr <- unname(PS["Thr"])    # Thyroid
PS_rbc_kid <- unname(PS["Kid"])    # Kidney
PS_rbc_adi <- unname(PS["Adi"])    # Adipose
PS_rbc_bone <- unname(PS["Bon"])   # Bones
PS_rbc_brn <- unname(PS["Brn"])    # Brain
PS_rbc_gon <- unname(PS["Gon"])    # Gonads
PS_rbc_hrt <- unname(PS["Hrt"])    # Heart
PS_rbc_mus <- unname(PS["Mus"])    # Muscles
PS_rbc_skin <- unname(PS["Skn"])   # Skin
PS_rbc_thy <- unname(PS["Thy"])    # Thymus
PS_rbc_bre <- unname(PS["Bre"])    # Breast
PS_rbc_lung <- unname(PS["Lng"])   # Lungs
PS_rbc_art <- unname(PS["ArBl"])   # Arterial Blood
PS_rbc_ven <- unname(PS["Vbl"])    # Venous Blood

# Cellular
PS_cell_GI <- unname(PS["GIT"])    # GI Tract
PS_cell_liv <- unname(PS["Liv"])   # Liver
PS_cell_pan <- unname(PS["Pan"])   # Pancreas
PS_cell_spl <- unname(PS["Spl"])   # Spleen
PS_cell_thr <- unname(PS["Thr"])   # Thyroid
PS_cell_kid <- unname(PS["Kid"])   # Kidney
PS_cell_adi <- unname(PS["Adi"])   # Adipose
PS_cell_bone <- unname(PS["Bon"])  # Bones
PS_cell_brn <- unname(PS["Brn"])   # Brain
PS_cell_gon <- unname(PS["Gon"])   # Gonads
PS_cell_hrt <- unname(PS["Hrt"])   # Heart
PS_cell_mus <- unname(PS["Mus"])   # Muscles
PS_cell_skin <- unname(PS["Skn"])  # Skin
PS_cell_thy <- unname(PS["Thy"])   # Thymus
PS_cell_bre <- unname(PS["Bre"])   # Breast
PS_cell_lung <- unname(PS["Lng"])  # Lungs
rm(PS)


#----------------- data specification for fitting -----------------------------#

# parameters specification (mean/median values)
params <- c(# physiological parameters
  BW = Body$BW[Age], Q_TOT_coef1 = Q_TOT_coef1, Q_TOT_coef2 = Q_TOT_coef2, HCT = Body$HCT[Age], k_SA = 950000, kvoid = kvoid, GFR = GFR, liver_density = liver_density[1], protein_hepatocytes = protein_hepatocytes, hepatocytes_gLiver = hepatocytes_gLiver,
  protein_PTCs = protein_PTCs, kidney_density = kidney_density, PTCs_gKidney = PTCs_gKidney, a_ptc = a_ptc,
  f_vas_GI = f_vas_GI, f_vas_liv = f_vas_liv, f_vas_pan = f_vas_pan, f_vas_spl = f_vas_spl, f_vas_thr = f_vas_thr, f_vas_kid = f_vas_kid, f_vas_adi = f_vas_adi, f_vas_bone = f_vas_bone, f_vas_brn = f_vas_brn, f_vas_gon = f_vas_gon, f_vas_hrt = f_vas_hrt, f_vas_mus = f_vas_mus, f_vas_skin = f_vas_skin, f_vas_thy = f_vas_thy, f_vas_bre = f_vas_bre, f_vas_lung = f_vas_lung, 
  f_int_GI = f_int_GI, f_int_liv = f_int_liv, f_int_pan = f_int_pan, f_int_spl = f_int_spl, f_int_thr = f_int_thr, f_int_kid = f_int_kid, f_int_adi = f_int_adi, f_int_bone = f_int_bone, f_int_brn = f_int_brn, f_int_gon = f_int_gon, f_int_hrt = f_int_hrt, f_int_mus = f_int_mus, f_int_skin = f_int_skin, f_int_thy = f_int_thy, f_int_bre = f_int_bre, f_int_lung = f_int_lung, 
  f_cell_GI = f_cell_GI, f_cell_liv = f_cell_liv, f_cell_pan = f_cell_pan, f_cell_spl = f_cell_spl, f_cell_thr = f_cell_thr, f_cell_kid = f_cell_kid, f_cell_adi = f_cell_adi, f_cell_bone = f_cell_bone, f_cell_brn = f_cell_brn, f_cell_gon = f_cell_gon, f_cell_hrt = f_cell_hrt, f_cell_mus = f_cell_mus, f_cell_skin = f_cell_skin, f_cell_thy = f_cell_thy, f_cell_bre = f_cell_bre, f_cell_lung = f_cell_lung,
  V_art = V_art, V_ven = V_ven, V_GI = V_GI, V_pv = V_pv, V_liv = V_liv, V_pan = V_pan, V_spl = V_spl, V_thr = V_thr, V_kid = V_kid, V_adi = V_adi, V_bone = V_bone, V_brn = V_brn, V_gon = V_gon, V_hrt = V_hrt, V_mus = V_mus, V_skin = V_skin, V_bre = V_bre, V_lung = V_lung, V_GFR = V_GFR, V_thy = V_thy,
  Q_sto = Q_sto, Q_sin = Q_sin, Q_lin = Q_lin, Q_pan = Q_pan, Q_spl = Q_spl, Q_liv = Q_liv, Q_thr = Q_thr, Q_kid = Q_kid, Q_adi = Q_adi, Q_brm = Q_brm, Q_btb = Q_btb, Q_bcb = Q_bcb, Q_bos = Q_bos, Q_brn = Q_brn, Q_gon = Q_gon, Q_hrt = Q_hrt, Q_mus = Q_mus, Q_skin = Q_skin, Q_thy = Q_thy, Q_bre = Q_bre,
  
  # toxicokinetics
  MW = MW, fu = fu,
  Krbc = Krbc, K_GI = K_GI, K_liv = K_liv, K_pan = K_pan, K_spl = K_spl, K_thr = K_thr, K_kid = K_kid, K_adi = K_adi, K_bone = K_bone, K_brn = K_brn, K_gon = K_gon, K_hrt = K_hrt, K_mus = K_mus, K_skin = K_skin, K_thy = K_thy, K_bre = K_bre, K_lung = K_lung,
  SF1 = SF1, # SF_vmax_OATP1B1 = SF_vmax_OATP1B1, SF_vmax_OATP1B3 = SF_vmax_OATP1B3, SF_vmax_OATP2B1 = SF_vmax_OATP2B1, SF_vmax_NTCP = SF_vmax_NTCP,
  SF2 = SF2, # SF_vmax_OAT1 = SF_vmax_OAT1, SF_vmax_OAT3 = SF_vmax_OAT3, SF_vmax_OAT4 = SF_vmax_OAT4, SF_vmax_URAT1 = SF_vmax_URAT1,
  km_OATP1B1 = km_OATP1B1[1], vmax_OATP1B1 = vmax_OATP1B1[1], km_OATP1B3 = km_OATP1B3[1], vmax_OATP1B3 = vmax_OATP1B3[1], km_OATP2B1 = km_OATP2B1[1], vmax_OATP2B1 = vmax_OATP2B1[1], km_NTCP = km_NTCP[1], vmax_NTCP = vmax_NTCP[1],
  km_OAT1 = km_OAT1[1], vmax_OAT1 = vmax_OAT1[1], km_OAT3 = km_OAT3[1], vmax_OAT3 = vmax_OAT3[1], km_OAT4 = km_OAT4[1], vmax_OAT4 = vmax_OAT4[1], km_URAT1 = km_URAT1[1], vmax_URAT1 = vmax_URAT1[1], 
  
  PS_rbc_GI = PS_rbc_GI, PS_rbc_pv = PS_rbc_pv, PS_rbc_liv = PS_rbc_liv, PS_rbc_pan = PS_rbc_pan, PS_rbc_spl = PS_rbc_spl, PS_rbc_thr = PS_rbc_thr, PS_rbc_kid = PS_rbc_kid, PS_rbc_adi = PS_rbc_adi, PS_rbc_bone = PS_rbc_bone, PS_rbc_brn = PS_rbc_brn, PS_rbc_gon = PS_rbc_gon, PS_rbc_hrt = PS_rbc_hrt, PS_rbc_mus = PS_rbc_mus, PS_rbc_skin = PS_rbc_skin, PS_rbc_thy = PS_rbc_thy, PS_rbc_bre = PS_rbc_bre, PS_rbc_lung = PS_rbc_lung, PS_rbc_art = PS_rbc_art, PS_rbc_ven = PS_rbc_ven,
  PS_cell_GI = PS_cell_GI, PS_cell_liv = PS_cell_liv, PS_cell_pan = PS_cell_pan, PS_cell_spl = PS_cell_spl, PS_cell_thr = PS_cell_thr, PS_cell_kid = PS_cell_kid, PS_cell_adi = PS_cell_adi, PS_cell_bone = PS_cell_bone, PS_cell_brn = PS_cell_brn, PS_cell_gon = PS_cell_gon, PS_cell_hrt = PS_cell_hrt, PS_cell_mus = PS_cell_mus, PS_cell_skin = PS_cell_skin, PS_cell_thy = PS_cell_thy, PS_cell_bre = PS_cell_bre, PS_cell_lung = PS_cell_lung,
  
  k_Efflux_bile = k_Efflux_bile, k_unabsorption = k_unabsorption, k_absorption = k_absorption, k_URN = k_URN, k_bile = k_bile, k_sto = k_sto, k_Feces = k_Feces, K_diff_kid = K_diff_kid, K_Efflux_kid = K_Efflux_kid, k_derm_abs = k_derm_abs, F_abs = F_abs)

params["f_dep"] <- 1.0    # fraction of inhaled PFOA retained/deposited (0–1); remainder is exhaled
params["f_abs"] <- 1.0    # fraction of deposited PFOA absorbed through lung to systemic (0–1)
params["dust_oral_rate"] <- 0 # optional: direct dust ingestion input (µg/h), default 0


# remove parameters to buy some space
rm(Age, Body, CardiacOutputFractions, f_cell_adi, f_cell_bone, f_cell_bre, f_cell_brn, f_cell_GI, f_cell_gon, f_cell_hrt, f_cell_kid, f_cell_liv, f_cell_lung, f_cell_mus, f_cell_pan, f_cell_skin, f_cell_spl, f_cell_thr, f_cell_thy, f_int_adi, f_int_bone, f_int_bre, f_int_brn, f_int_GI, f_int_gon, f_int_hrt, f_int_kid)
rm(f_int_liv, f_int_lung, f_int_mus, f_int_pan, f_int_skin, f_int_spl, f_int_thr, f_int_thy, f_vas_adi, f_vas_bone, f_vas_bre, f_vas_brn, f_vas_GI, f_vas_gon, f_vas_hrt, f_vas_kid, f_vas_liv, f_vas_lung, f_vas_mus, f_vas_pan, f_vas_skin, f_vas_spl, f_vas_thr, f_vas_thy, fu, GFR, hepatocytes_gLiver, k_absorption, K_adi, k_bile, K_bone, K_bre, K_brn, k_Efflux_bile, k_Feces, K_GI, K_gon, K_hrt)
rm(K_kid, K_liv, K_lung, K_mus, K_pan, K_skin, K_spl, k_sto, K_thr, K_thy, k_unabsorption, k_URN, km_NTCP, km_OATP1B1, km_OATP1B3, km_OATP2B1, kvoid, liver_density, MW, permeability_estimator, physiological_parameters, protein_hepatocytes, PS_cell_adi, PS_cell_bone, V_thy)
rm(PS_cell_bre, PS_cell_brn, PS_cell_GI, PS_cell_gon, PS_cell_hrt, PS_cell_kid, PS_cell_liv, PS_cell_lung, PS_cell_mus, PS_cell_pan, PS_cell_skin, PS_cell_spl, PS_cell_thr, PS_cell_thy, PS_rbc_adi, PS_rbc_art, PS_rbc_bone, PS_rbc_bre, PS_rbc_brn, PS_rbc_GI, PS_rbc_gon, PS_rbc_hrt, PS_rbc_kid, PS_rbc_liv, PS_rbc_lung, PS_rbc_mus, PS_rbc_pan, PS_rbc_pv, PS_rbc_skin, PS_rbc_spl)
rm(PS_rbc_thr, PS_rbc_thy, PS_rbc_ven, Q_TOT_coef1, Q_TOT_coef2, SF1, V_adi, V_art, V_bone, V_bre, V_brn, V_GFR, V_GI, V_gon, V_hrt, V_kid, V_liv, V_lung, V_mus, V_pan, V_pv, V_skin, V_spl, V_thr, V_ven, vmax_NTCP, vmax_OATP1B1, vmax_OATP1B3, vmax_OATP2B1)
rm(Q_sto, Q_sin, Q_lin, Q_pan, Q_spl, Q_liv, Q_thr, Q_kid, Q_adi, Q_brm, Q_btb, Q_bcb, Q_bos, Q_brn, Q_gon, Q_hrt, Q_mus, Q_skin, Q_thy, Q_bre, K_Efflux_kid)
rm(a_ptc, Gender, SF2, vmax_OAT1, vmax_OAT3, vmax_OAT4, vmax_URAT1, protein_PTCs, PTCs_gKidney, kidney_density, K_diff_kid, km_OAT1, km_OAT3, km_OAT4, km_URAT1)

#----------------- mass balance check -----------------------------------------#

tmp <- mass_balance_residual(PBPK_equations, ini_conds, parameter_specification, params)
rm(tmp)


#------------------ conversion to MCSim ---------------------------------------#

# convert deSolve code to MCSim
mod_name <- deSolve2MCSim(file.path("pfoa", "model", paste0(model, "_eq.R")), ini_conds)

# add parameters to MCSim model
mod_string <- add_parameters2MCSim(mod_name, parameter_specification, params)

# load the MCSim model
pbpk_mod <- createModel(mString = mod_string)
pbpk_mod$loadModel()   # translates+compiles+loads model

# define simulation time
times_full <- seq(0, 24000, by = 2400)

# introduce the events for the model
events <- data.frame(var = c("m_stomach"), time = c(0), value = c(1), method = c("add"))

# MCSim implementation
out_before1 <- pbpk_mod$runModel(times_full, events = list(data = events))

# deSolve implementation
out_before2 <- ode(y = ini_conds, times = times_full, func = PBPK_equations, parms = parameter_specification(params = params), method = "lsoda", events = list(data = events))
out_before2 <- tibble::as_tibble(out_before2)

# Plot baseline (pre-calibration) vs observed data
df_model1 <- as.data.frame(out_before1)
df_model2 <- as.data.frame(out_before2)

plt_ <- ggplot() +
  geom_line(data = df_model1, aes(x = time, y = C_pls_ven, colour = "MCSim"), linewidth = 1) +
  geom_line(data = df_model2, aes(x = time, y = C_pls_ven, colour = "deSolve"), linewidth = 1) +
  labs(x = "Time (h)", y = "Concentration (μg/L)", title = "Venous blood") +
  theme_bw() +
  theme(plot.title = element_text(family = "Times New Roman", hjust = 0.5, size = size, color = "black"),
        axis.text = element_text(family = "Times New Roman", size = size-8, color = "black"),
        axis.title = element_text(family = "Times New Roman", size = size-8, color = "black"),
        panel.background = element_rect(fill = "transparent", color = NA),
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent"),#, color = "white"), # get rid of legend bg
        legend.box.background = element_rect(fill = "transparent", colour = NA),# color = "white"), # get rid of lege
        legend.key.size = unit(0.5, 'cm'), # change legend key size
        legend.key.height = unit(0.5, 'cm'), # change legend key height
        legend.key.width = unit(0.5, 'cm'), # change legend key width
        legend.title = element_blank(), # change legend title font size
        legend.text = element_text(family="Times New Roman", size = size-10), # change legend text font size
        legend.key = element_rect(fill = NA, colour = NA), # remove grey color from legend points
        legend.position = "bottom")
ggsave(plt_, filename = paste0(path_to_folder, "Figures/Conversion/", chemical, ".png"),  bg = "white", width = 3840, height = 2160, units = c("px"), dpi = 600, limitsize = FALSE)
rm(times_full, events, out_before2, out_before1, df_model1, df_model2, plt_)


#==============================================================================#
#--- study from Li et al. (2022) --------- doi:10.1016/j.envint.2022.107198 ---#
#==============================================================================#


# Fit parameter names
gc()
fit_par_names <- c("k_Efflux_bile","k_unabsorption","k_absorption","k_URN","k_bile","k_sto","k_Feces","K_diff_kid","K_Efflux_kid","SF1","SF2","fu","sigma_serum","sigma_urine","sigma_fractions")#,"SF_dose") # "sigma_feces",

# import fitting data
data <- readxl::read_xlsx(paste0(path_to_folder, "Literature/PFOA/Fitting/Ronneby/Data.xlsx"), sheet = "test")
data <- data %>% add_row(.before = 1) %>% add_row(.before = 1)
data$SamplingDate[1] <- as.Date("1985-01-01")
data$SamplingDate[2] <- as.Date("2014-01-01")
data$Biomarker[1] <- "Exposure Starts"
data$Biomarker[2] <- "Exposure Ends"

data$time <- NA
data$time[1] <- 0
data$time[2:nrow(data)] <- unlist((lapply(2:nrow(data), function(i) {as.numeric(difftime(data$SamplingDate[i], data$SamplingDate[1], units = "days"))*24})))

serum <- data[which(stringr::fixed(data$Biomarker) == stringr::fixed("Serum (ug/L)")), ]
serum <- serum[, 3:ncol(serum)]

urine <- data[which(stringr::fixed(data$Biomarker) == stringr::fixed("Urine (ug/L)")), ]
urine <- urine[, 4:ncol(urine)]
urine[, 1:6] <- urine[, 1:6]*1.03 # density adjusted

# Times needed by likelihood
times_sim_eval <- sort(unique(c(0, data$time)))
times_sim_eval <- c(times_sim_eval, urine$time-4)
times_sim_eval <- sort(unique(times_sim_eval))

# likelihood function
loglik_single <- function(par_vec) {
  names(par_vec) <- fit_par_names
  
  # Transform log-scale parameters back
  par_vec <- exp(par_vec)
  if (any(!is.finite(par_vec)) || any(par_vec <= 0)) return(-1e10)
  
  # Extract fitted sigmas
  sigma_serum <- unname(par_vec["sigma_serum"])
  sigma_urine <- unname(par_vec["sigma_urine"])
  # sigma_feces <- unname(par_vec["sigma_feces"])
  sigma_fractions <- unname(par_vec["sigma_fractions"])
  SF <- 1.80#unname(par_vec["SF_dose"])
  
  # define the exposure scenario
  events_df <- data.frame(var = "m_oral", time = c(0, data$time[data$Biomarker == "Exposure Ends"]), value = c((100*SF/1000)/24 + 0.51*unname(params["BW"])/1000/24, 0.51*unname(params["BW"])/1000/24), method = c("rep","rep"), stringsAsFactors = FALSE)
  
  # PBPK parameters
  par_model <- par_vec[setdiff(names(par_vec), c("sigma_serum","sigma_urine","sigma_feces","sigma_fractions","SF_dose"))]
  
  # Update PBPK parameters & reset ICs
  new_parms <- params
  new_parms[names(par_model)] <- unname(par_model)
  pbpk_mod$updateParms(parameter_specification(new_parms))
  pbpk_mod$updateY0(ini_conds)
  
  # Simulate only the needed times
  sim <- pbpk_mod$runModel(times = times_sim_eval, events = list(data = events_df), rtol = 1E-06, atol = 1E-08)
  sim <- as.data.frame(sim)
  
  # Exact row lookup
  idx_serum <- match(serum$time, sim$time)
  
  idx_urine <- match(urine$time, sim$time)
  idx_urine0<- match(urine$time-4, sim$time)
  
  idx_fractions <- serum$time[which(serum$time %in% urine$time)]
  idx_fractions <- match(idx_fractions, sim$time)
  
  # serum likelihood 
  ll_serum <- dnorm(log(serum$Median + 1E-10), mean = log(sim$C_pls_ven[idx_serum] + 1E-10), sd = sigma_serum, log = TRUE)
  ll_serum[1] <- ll_serum[1]
  ll_serum <- sum(ll_serum)
  
  # urine likelihood
  dm_urine <- sim$m_URN[idx_urine]-sim$m_URN[idx_urine0]
  dm_urine <- dm_urine/(4*unname(params["kvoid"]))
  
  ll_urine <- dnorm(log(urine$Median + 1E-10), mean = log(dm_urine + 1E-10), sd = sigma_urine, log = TRUE)
  ll_urine <- sum(ll_urine)
  
  # urine serum likelihood
  ll_fractions <- dnorm(log(c(0.0023, 0.0021, 0.0022) + 1E-10), mean = log(dm_urine/sim$C_pls_ven[idx_fractions] + 1E-10), sd = sigma_fractions, log = TRUE)
  ll_fractions <- sum(ll_fractions)
  
  # returned likelihood
  return(ll_serum+ll_urine+ll_fractions)
}
loglik_single <- compiler::cmpfun(loglik_single)

loglik_bt <- function(par) {
  if (is.matrix(par)) apply(par, 1, loglik_single) else loglik_single(par)
}
loglik_bt <- compiler::cmpfun(loglik_bt)

# Priors (uniform in log-space; order must match fit_par_names)
lower <- c(k_Efflux_bile = 1E-10, k_unabsorption = 1E-10, k_absorption = 1E-10, k_URN = 1E-10, k_bile = 1E-04, k_sto = 1E-10, k_Feces = 1E-10, K_diff_kid = 1E-07, K_Efflux_kid = 1E-10, SF1 = 1E-10, SF2 = 1E-10, fu = 7E-04, sigma_serum = 1E-05, sigma_urine = 1E-05, sigma_feces = 1E-05, sigma_fractions = 1E-05)#, SF_dose = 1.62)
upper <- c(k_Efflux_bile = 5*0.39, k_unabsorption = 5*1.2E-06, k_absorption = 5*6, k_URN = 0.05*0.12, k_bile = 10000*0.007, k_sto = 4, k_Feces = 5*2.8, K_diff_kid = 5*0.0011, K_Efflux_kid = 0.5*1.155, SF1 = 0.1, SF2 = 0.1, fu = 0.02, sigma_serum = 1, sigma_urine = 1, sigma_feces = 1, sigma_fractions = 1)#, SF_dose = 3) # 1.98

lower <- log(lower[fit_par_names])
upper <- log(upper[fit_par_names])

# Bayesian calibration
if (!file.exists(paste0(path_to_folder, "Fitted Parameters/", chemical, "/BayesianCalibration1.rds"))) {
  n_workers <- max(1L, parallel::detectCores() - free_cores)
  Npop      <- max(2L, n_workers)
  Npop_num  <- as.numeric(Npop)
  
  opts <- list(packages = list("MCSimMod","deSolve","BayesianTools","compiler"), variables = list("pbpk_mod","params","ini_conds","parameter_specification","times_sim_eval","data","serum","urine","fit_par_names","loglik_single","loglik_bt"), dlls = "all")
  bayesSetup <- createBayesianSetup(likelihood = loglik_bt, lower = lower, upper = upper, parallel = n_workers, parallelOptions = opts)
  
  # helper functions for robust DEzs 
  thin_Z <- function(Z, max_rows = 5000000L) {
    Z <- as.matrix(Z)
    Z <- Z[complete.cases(Z), , drop = FALSE]
    if (nrow(Z) <= max_rows) return(Z)
    Z[sample.int(nrow(Z), size = max_rows), , drop = FALSE]
  }
  init_from_Z <- function(Z, Npop) {
    Z <- as.matrix(Z)
    if (nrow(Z) < Npop) stop("Z has fewer rows than Npop; increase pilot iterations or reduce Npop.")
    Z[sample.int(nrow(Z), size = Npop), , drop = FALSE]
  }
  fix_iterations_for_Z <- function(iterations, Npop, zUpdateFrequency) {
    if (is.null(zUpdateFrequency) || zUpdateFrequency <= 1) return(as.numeric(iterations))
    Npop <- as.numeric(Npop)
    n_iter_internal <- ceiling(iterations / Npop)
    if (n_iter_internal %% zUpdateFrequency == 0) {
      iterations <- iterations + Npop
    }
    as.numeric(iterations)
  }
  safe_groupStart <- function(iterations, burnin, Npop, extra = 1000L) {
    Npop <- as.numeric(Npop)
    n_iter_internal <- ceiling(iterations / Npop)
    burnin_internal <- burnin / Npop
    gs <- ceiling(burnin_internal) + extra
    gs <- min(gs, n_iter_internal - 1)
    gs <- max(gs, 1)
    gs
  }
  
  # sampler controls
  zUpdateFrequency <- 10L
  thin_factor      <- 2L
  
  # targets are per internal chain; totals passed to DEzs are *Npop
  pilot_iter_per_chain <- 80000L/4
  pilot_burn_per_chain <- 25000L/4
  
  prod_iter_per_chain  <- 200000L/4
  prod_burn_per_chain  <- 60000L/4
  
  final_iter_per_chain <- 200000L/4
  final_burn_per_chain <- 60000L/4
  
  pilot_iterations <- fix_iterations_for_Z(pilot_iter_per_chain*Npop_num, Npop_num, zUpdateFrequency)
  pilot_burnin     <- pilot_burn_per_chain*Npop_num
  
  prod_iterations  <- fix_iterations_for_Z(prod_iter_per_chain*Npop_num,  Npop_num, zUpdateFrequency)
  prod_burnin      <- prod_burn_per_chain*Npop_num
  
  final_iterations <- fix_iterations_for_Z(final_iter_per_chain*Npop_num, Npop_num, zUpdateFrequency)
  final_burnin     <- final_burn_per_chain*Npop_num
  
  # Stage 1: Pilot (build Z1)
  pilot_settings <- list(startValue = Npop_num, iterations = pilot_iterations, burnin = pilot_burnin, thin = thin_factor, Z = NULL, zUpdateFrequency = zUpdateFrequency, blockUpdate = list("none"), pSnooker = 0.1, pGamma1 = 0.1, f = 2.38, eps = 0, eps.mult = 0.2, eps.add = 0, consoleUpdates = 20000, message = TRUE)
  stop("STOP - path fix check")
  pilot_out <- runMCMC(bayesianSetup = bayesSetup, sampler = "DEzs", settings = pilot_settings)
  
  Z1 <- getSample(pilot_out, coda = FALSE, parametersOnly = TRUE)
  Z1 <- thin_Z(Z1)#, max_rows = 30000L)
  
  # Stage 2: Production
  start_prod <- init_from_Z(Z1, Npop)
  prod_groupStart <- safe_groupStart(iterations = prod_iterations, burnin = prod_burnin, Npop = Npop_num, extra = 2000L)
  prod_settings <- list(startValue = start_prod, Z = Z1, iterations = prod_iterations, burnin = prod_burnin, thin = thin_factor, zUpdateFrequency = zUpdateFrequency, blockUpdate = list("correlation", h = 0.3, groupStart = prod_groupStart, groupIntervall = 10000), pSnooker = 0.1, pGamma1 = 0.1, f = 2.38, eps = 0, eps.mult = 0.2, eps.add = 0, consoleUpdates = 50000, message = TRUE)
  prod_out <- runMCMC(bayesianSetup = bayesSetup, sampler = "DEzs", settings = prod_settings)
  
  Z2 <- getSample(prod_out, coda = FALSE, parametersOnly = TRUE)
  Z2 <- thin_Z(Z2)#, max_rows = 50000L)
  
  # Stage 3: 3 independent convergence runs
  n_runs <- 50L
  final_out_list <- vector("list", n_runs)
  final_groupStart <- safe_groupStart(iterations = final_iterations, burnin = final_burnin, Npop = Npop_num, extra = 2000L)
  for (i in seq_len(n_runs)) {
    start_final <- init_from_Z(Z2, Npop)
    final_settings <- list(startValue = start_final, Z = Z2, iterations = final_iterations, burnin = final_burnin, thin = thin_factor, zUpdateFrequency = zUpdateFrequency, blockUpdate = list("correlation", h = 0.3, groupStart = final_groupStart, groupIntervall = 10000), pSnooker = 0.1, pGamma1 = 0.1, f = 2.38, eps = 0, eps.mult = 0.2, eps.add = 0, consoleUpdates = 50000, message = TRUE)
    final_out_list[[i]] <- runMCMC(bayesianSetup = bayesSetup, sampler = "DEzs", settings = final_settings)
  }
  final_out <- createMcmcSamplerList(final_out_list)
  stopParallel(bayesSetup)
  rm(times_sim_eval, Z1, Z2)
  saveRDS(final_out, paste0(path_to_folder, "Fitted Parameters/", chemical, "/BayesianCalibration1.rds"))
} else {
  final_out <- readRDS(paste0(path_to_folder, "Fitted Parameters/", chemical, "/BayesianCalibration1.rds"))
}

# plot the calibration output
if (!file.exists(paste0(path_to_folder, "Figures/Calibration/", chemical, "/RonnebyCallibration.png"))) {
  # define simulation time
  times_sim_obs <- seq(0, max(data$time)+24*365, 1)
  
  # posterior samples
  post_samp <- getSample(final_out, coda = FALSE, parametersOnly = TRUE)
  post_samp <- apply(post_samp, 2, exp)
  colnames(post_samp) <- fit_par_names
  
  n_pred <- 5000
  pred_mat       <- matrix(NA_real_, nrow = length(times_sim_obs), ncol = n_pred)
  pred_mat_URN   <- matrix(NA_real_, nrow = length(times_sim_obs), ncol = n_pred)
  for (j in seq_len(n_pred)) {
  
    # update PBPK parameters for this draw
    print(j)
    tmp_params <- params
    tmp_params[fit_par_names] <- unname(post_samp[j, fit_par_names])
    SF <- sample(runif(1000, 1.4, 2.5), 1) # 1.8
    events_df_tmp <- data.frame(var = "m_oral", time = c(0, data$time[data$Biomarker == "Exposure Ends"]), value = c((100*SF/1000)/24 + 0.51*unname(params["BW"])/1000/24, 0.51*unname(params["BW"])/1000/24), method = c("rep","rep"), stringsAsFactors = FALSE)
  
    tmp_params <- tmp_params[!names(tmp_params) %in% c("sigma_serum","sigma_urine","sigma_feces","sigma_fractions","SF_dose")]
    pbpk_mod$updateParms(parameter_specification(tmp_params))
    pbpk_mod$updateY0(ini_conds)
  
    sim_j <- pbpk_mod$runModel(times = times_sim_obs, events = list(data = events_df_tmp), rtol = 1E-06, atol = 1E-08)
    sim_j <- as.data.frame(sim_j)
    sim_j <- tibble::as_tibble(sim_j)
  
    # serum concentration
    pred_mat[, j] <- sim_j[["C_pls_ven"]]
  
    # urine concentration
    pred_mat_URN[, j] <- sim_j[["m_URN"]]
    rm(tmp_params, events_df_tmp)
  }
  
  # summarize 95% posterior predictive intervals
  df_post <- tibble::tibble(time = times_sim_obs, Cc_med = apply(pred_mat, 1, median,   na.rm = TRUE), Cc_low = apply(pred_mat, 1, quantile, probs = 0.025, na.rm = TRUE), Cc_high = apply(pred_mat, 1, quantile, probs = 0.975, na.rm = TRUE))
  
  df_post_URN <- pred_mat_URN
  df_post_URN <- cbind(data.frame(time = times_sim_obs), df_post_URN)
  df_post_URN <- tibble::as_tibble(df_post_URN)
  df_post_URN <- df_post_URN %>% filter(time %% 4 == 0) %>% arrange(time) %>% mutate(across(-time, ~ . - lag(., default = 0), .names = "{.col}"))
  df_post_URN <- df_post_URN %>% mutate(across(-time, ~ ./unname(params["kvoid"])/4))
  df_post_URN <- tibble(time = df_post_URN$time, Cc_med = apply(df_post_URN[, 2:ncol(df_post_URN)], 1, median, na.rm = TRUE), Cc_low = apply(df_post_URN[, 2:ncol(df_post_URN)], 1, quantile, probs = 0.025, na.rm = TRUE), Cc_high = apply(df_post_URN[, 2:ncol(df_post_URN)], 1, quantile, probs = 0.975, na.rm = TRUE))
  
  # map_par is named by fit_par_names
  map_res <- MAP(final_out)
  map_par <- map_res$parametersMAP  # parameter vector on the scale sampled
  map_par <- exp(map_par)
  params_map <- params
  params_map[fit_par_names] <- map_par
  params_map["SF_dose"] <- 1.80
  
  # define the exposure scenario
  events_df <- data.frame(var = "m_oral", time = c(0, data$time[data$Biomarker == "Exposure Ends"]), value = c((100*unname(params_map["SF_dose"])/1000)/24 + 0.51*unname(params["BW"])/1000/24, 0.51*unname(params["BW"])/1000/24), method = c("rep","rep"), stringsAsFactors = FALSE)
  params_map <- params_map[!names(params_map) %in% c("sigma_serum","sigma_urine","sigma_fractions","SF_dose")]
  
  # Simulate using the best set of parameters
  pbpk_mod$updateParms(parameter_specification(params_map))
  pbpk_mod$updateY0(ini_conds)
  out <- pbpk_mod$runModel(times_sim_obs, events = list(data = events_df))
  out <- as.data.frame(out)
  out <- tibble::as_tibble(out)
  
  out_u <- out %>% select(time, m_URN) %>% filter(time %% 4 == 0) %>% arrange(time) %>% mutate(m_URN = m_URN - lag(m_URN, default = 0))
  out_u$C_URN <- out_u$m_URN/unname(params["kvoid"])/4
  
  out_f <- out %>% select(time, m_Feces) %>% filter(time %% 24 == 0) %>% arrange(time) %>% mutate(m_Feces = m_Feces - lag(m_Feces, default = 0))
  
}

# set bayesian calibration output 1 and rm
BayesianCalibration1 <- final_out
suppressWarnings(rm(plt1, plt2, audit, audit_pbpk_calibration, bayesSetup, data, df_post, df_post_URN, estimate_Kp_RodgersRowland, events_df, export_pbpk_calibration_audit, F_abs, final_burn_per_chain, final_burnin, final_groupStart, final_iter_per_chain, final_iterations, final_out, final_out_list, final_settings, fix_iterations_for_Z, generate_intake_time_series, generate_microenvironment_schedule, i, init_from_Z, j))
suppressWarnings(rm(times_sim_eval, k_derm_abs, Krbc, loglik_bt, loglik_single, lower, map_par, map_res, mass_balance_residual, n_pred, n_runs, n_workers, Npop, Npop_num, opts, out, out_f, out_u, PCs, pilot_burn_per_chain, pilot_burnin, pilot_iter_per_chain, pilot_iterations, pilot_out, pilot_settings, plt1, plt2, post_samp, pred_mat, pred_mat_URN, prod_burn_per_chain, prod_burnin, prod_groupStart, prod_iter_per_chain, prod_iterations, prod_out, prod_settings, safe_groupStart, serum, SF, sim_j, start_final, start_prod, thin_factor, thin_Z, times_sim_obs, upper, urine, zUpdateFrequency))


#==============================================================================#
#--- study from Fredberg et al. (2010) --------- doi:10.1021/es102033 ---------#
#==============================================================================#

# introduce serum data
gc()
freberg_serum <- data.frame(SamplingDate = as.Date(c("2008-03-15", "2008-11-15", "2009-03-15")), Median  = c(50, 53, 57), Min = c(20, 15, 20), Max = c(174, 173, 162), stringsAsFactors = FALSE)
freberg_serum <- freberg_serum[2:3, ]
freberg_serum$time <- c(0, as.numeric(difftime(as.Date("2009-03-15"), as.Date("2008-11-15"), units = "days"))*24)

# map_par is named by fit_par_names
map_res <- MAP(BayesianCalibration1)
map_par <- map_res$parametersMAP  # parameter vector on the scale sampled
map_par <- exp(map_par)
params_map <- params
params_map[fit_par_names] <- map_par


# map_par is named by fit_par_names
map_res <- MAP(BayesianCalibration1)
map_par <- map_res$parametersMAP  # parameter vector on the scale sampled
map_par <- exp(map_par)
params_map <- params
params_map[fit_par_names] <- map_par
params_map <- params_map[!names(params_map) %in% c("sigma_serum","sigma_urine","sigma_fractions","SF_dose")]

pbpk_mod$updateParms(parameter_specification(params_map))
pbpk_mod$updateY0(ini_conds)
out <- pbpk_mod$runModel(seq(0, 88800*2, 2400), events = list(data = data.frame(var = "m_oral", time = c(0), value = c(0.03042), method = c("rep"), stringsAsFactors = FALSE)))
out <- as.data.frame(out)
out <- tibble::as_tibble(out)

ini_conds <- unlist(out[nrow(out), stringr::fixed(substr(colnames(out), 1, 2)) == "m_"])
ini_conds["m_oral"] <- 0
ini_conds["m_inhalation"] <- 0
ini_conds["m_dermal"] <- 0
ini_conds["m_stomach"] <- 0
ini_conds["m_intestine"] <- 0
rm(out)


#=========================
gc()
t_end_h <- as.numeric(difftime(as.Date("2009-03-15"), as.Date("2008-11-15"), units = "days")) * 24
m_oral_bg_ug_h <- (0.28*unname(params["BW"]))/1000/24  # ng/kg/day -> ug/h

# Inhalation during waxing hours (Freberg air conc). 0PFOA in air: 11,12,14 ng/m3 (resp/thor/inhalable); use 14 as default :contentReference[oaicite:5]{index=5}
C_air_ng_m3 <- 14
VE_m3_h <- 1.2  # choose physiology assumption (m3/h)
m_inh_work_ug_h <- (C_air_ng_m3*VE_m3_h)/1000  # ng/m3 * m3/h -> ng/h -> ug/h

# Dust during waxing hours (Freberg Table 3 dust composition). PFOA in dust: median 15 mg/g dust (range ~5-35; similar across fractions)
C_dust_mg_g <- 15*1000 # ug/g

# You MUST set this scenario input (mg dust/day ingested on waxing days).
# This is not a fitted PBPK parameter; it is your exposure assumption.
dust_ingestion_mg_day <- 0.235/1000   # <-- set >0 to include dust (e.g., 5, 10, 20 g/day)

wax_start_hour <- 9
wax_hours      <- 7
days_per_week  <- 5  # 6 = Mon-Sat; 5 = Mon-Fri; 7 = every day

# Convert dust ingestion to a dust oral rate during waxing hours
# With C_dust in mg/g, the unit conversion simplifies to: ug/day = (mg dust/day) * (mg PFOA/g dust) then deliver during wax_hours:
m_oral_dust_work_ug_h <- ((dust_ingestion_mg_day*C_dust_mg_g)/24)*wax_hours  # ug/h during waxing

# ---- Build workday schedule (base R; no packages) ----
all_days <- seq(as.Date("2008-11-15"), as.Date("2009-03-15") - 1, by = "day")  # exclude post-sample day
wday <- as.POSIXlt(all_days)$wday  # 0=Sun ... 6=Sat

keep <- switch(as.character(days_per_week), "7" = rep(TRUE, length(all_days)), "6" = (wday != 0), "5" = !(wday %in% c(0, 6)), stop("days_per_week must be 5, 6, or 7"))
work_days <- all_days[keep]
to_h <- function(d, origin) as.numeric(difftime(as.Date(d), origin, units="days")) * 24

t_on  <- to_h(work_days, as.Date("2008-11-15")) + wax_start_hour
t_off <- t_on + wax_hours

# Events: m_inhalation 
events_inh <- data.frame(var = rep("m_inhalation", 2*length(t_on) + 2), time = c(0, as.vector(rbind(t_on, t_off)), t_end_h), value = c(0, as.vector(rbind(rep(m_inh_work_ug_h, length(t_on)), rep(0, length(t_on)))), 0), method = "rep", stringsAsFactors = FALSE)

# Events: m_oral background always; add dust only during waxing hours
events_oral <- data.frame(var = rep("m_oral", 2*length(t_on) + 2), time = c(0, as.vector(rbind(t_on, t_off)), t_end_h), value = c(m_oral_bg_ug_h, as.vector(rbind(rep(m_oral_bg_ug_h + m_oral_dust_work_ug_h, length(t_on)), rep(m_oral_bg_ug_h, length(t_on)))), m_oral_bg_ug_h), method = "rep", stringsAsFactors = FALSE)

# Combine and sort
events_df <- rbind(events_oral, events_inh)
events_df <- events_df[order(events_df$time, events_df$var), ]
row.names(events_df) <- NULL

# Fit parameter names
gc()
fit_par_names_inh <- c("f_abs", "f_dep")

# Times needed by likelihood
times_sim_eval <- sort(unique(c(0, events_df$time)))

# Priors (uniform in log-space; order must match fit_par_names_inh)
lower_nat <- c(f_abs = 1E-04, f_dep = 1E-04)
upper_nat <- c(f_abs = 1.0,  f_dep = 1.0)

lower <- log(lower_nat[fit_par_names_inh])
upper <- log(upper_nat[fit_par_names_inh])

# Monte Carlo size for marginalization over systemic oral posterior
M <- 50L  # as you specified
seed_mc <- 123  # fix for deterministic likelihood (important for MCMC stability)

# Helper: stable log-mean-exp
logmeanexp <- function(x) {
  m <- max(x)
  m + log(mean(exp(x - m)))
}

# Helper: robust time matching
match_time <- function(target, sim_time, tol = 1e-8) {
  idx <- match(target, sim_time)
  if (anyNA(idx)) {
    miss <- which(is.na(idx))
    for (k in miss) {
      j <- which.min(abs(sim_time - target[k]))
      if (is.finite(j) && abs(sim_time[j] - target[k]) <= tol) idx[k] <- j
    }
  }
  idx
}

# Build the FIXED systemic draw set from BayesianCalibration1 (oral posterior). -joint draws (preserve correlations). -include the draw closest to the oral MAP ("best-like")
post_log_all <- BayesianTools::getSample(BayesianCalibration1, parametersOnly = TRUE, coda = FALSE)
post_log_all <- as.matrix(post_log_all)

# Align column names robustly
if (is.null(colnames(post_log_all)) || !all(fit_par_names %in% colnames(post_log_all))) {
  if (ncol(post_log_all) != length(fit_par_names)) {stop("Posterior draw matrix has ", ncol(post_log_all)," cols but fit_par_names has ", length(fit_par_names),". Cannot safely assign colnames.")}
  colnames(post_log_all) <- fit_par_names
}
post_log_all <- post_log_all[, fit_par_names, drop = FALSE]

# systemic names = oral-fit parameters excluding likelihood-only sigmas etc.
exclude_oral <- c("sigma_serum","sigma_urine","sigma_fractions","sigma_feces","SF_dose")
sys_names <- setdiff(fit_par_names, exclude_oral)

# keep only those that exist in your parameter vector (safety)
sys_names <- intersect(sys_names, names(params_map))

# also ensure we don't accidentally overwrite inhalation params if names overlap
sys_names <- setdiff(sys_names, fit_par_names_inh)

if (length(sys_names) == 0) stop("sys_names is empty: nothing to marginalize over from BayesianCalibration1.")

post_log_sys <- post_log_all[, sys_names, drop = FALSE]

# MAP in log-space from oral calibration (BayesianTools MAP is on sampled scale)
map_log <- BayesianTools::MAP(BayesianCalibration1)$parametersMAP
names(map_log) <- fit_par_names
map_log_sys <- map_log[sys_names]

# find posterior draw closest to MAP (Euclidean distance in log-space)
mat_map <- matrix(map_log_sys, nrow = nrow(post_log_sys), ncol = length(sys_names), byrow = TRUE)
d2 <- rowSums((post_log_sys - mat_map)^2)
idx_best <- which.min(d2)

# pick M draws ONCE, forcing idx_best included
M <- min(M, nrow(post_log_sys))
set.seed(seed_mc)
idx_rand <- sample(setdiff(seq_len(nrow(post_log_sys)), idx_best), size = M - 1L, replace = FALSE)
idx_mc <- c(idx_best, idx_rand)

# natural-scale systemic draws used inside the likelihood
sys_draws <- exp(post_log_sys[idx_mc, , drop = FALSE])
colnames(sys_draws) <- sys_names

# Optional summaries (informers) – keep them if you like, but do NOT use to sample independently
fit_params_summary_log <- apply(post_log_sys, 2, function(x) c(mean = mean(x), median = median(x), sd = sd(x)))
fit_params_summary_nat <- apply(exp(post_log_sys), 2, function(x) c(mean = mean(x), median = median(x), sd = sd(x)))

# Observation + sigma from min/max (n=13 waxers). By default: use ONLY the post-season point (row 2), matching your original code.
eps <- 1e-10
n_waxers <- 13L
q_denom <- (stats::qnorm(n_waxers/(n_waxers+1)) - stats::qnorm(1/(n_waxers+1)))
obs_rows <- 2L  

y_obs <- freberg_serum$Median[obs_rows]
y_min <- freberg_serum$Min[obs_rows]
y_max <- freberg_serum$Max[obs_rows]

sigma_obs <- (log(y_max + eps) - log(y_min + eps)) / q_denom
if (any(!is.finite(sigma_obs)) || any(sigma_obs <= 0)) stop("sigma_obs invalid; check freberg_serum Min/Max.")

# Observation times:
# Prefer explicit times from freberg_serum$time; else fall back to last time in times_sim_eval
t_obs <- freberg_serum$time[obs_rows]

# Make sure we simulate the observation time(s)
times_sim_eval <- sort(unique(c(times_sim_eval, events_df$time, t_obs, 0)))

# Likelihood: MC marginalization over systemic oral posterior
params <- params_map  # baseline full vector (template)

loglik_single <- function(par_vec_log) {
  names(par_vec_log) <- fit_par_names_inh
  
  # back-transform from log-space
  theta_inh <- exp(par_vec_log)
  if (any(!is.finite(theta_inh)) || any(theta_inh <= 0)) return(-1e10)
  
  # enforce fractions <= 1
  if (any(theta_inh > 1)) return(-1e10)
  
  ll_m <- rep(-1e10, M)
  
  for (m in seq_len(M)) {
    
    tmp_params <- params
    
    # plug in systemic (oral) posterior draw
    tmp_params[sys_names] <- unname(sys_draws[m, sys_names])
    
    # plug in inhalation parameters being estimated
    tmp_params[fit_par_names_inh] <- unname(theta_inh)
    
    pbpk_mod$updateParms(parameter_specification(tmp_params))
    pbpk_mod$updateY0(ini_conds)
    
    sim <- tryCatch(pbpk_mod$runModel(times = times_sim_eval, events = list(data = events_df), rtol = 1e-6, atol = 1e-8), error = function(e) NULL)
    if (is.null(sim)) { ll_m[m] <- -1e10; next }
    
    sim <- as.data.frame(sim)
    
    idx <- match_time(t_obs, sim$time, tol = 1e-8)
    if (anyNA(idx)) { ll_m[m] <- -1e10; next }
    
    pred <- sim$C_pls_ven[idx]
    if (any(!is.finite(pred)) || any(pred <= 0)) { ll_m[m] <- -1e10; next }
    
    # likelihood on log-scale using sigma derived from min/max
    ll_m[m] <- sum(stats::dnorm(log(y_obs + eps), mean = log(pred + eps), sd = sigma_obs, log = TRUE))
  }
  
  # MC-averaged likelihood (log scale)
  logmeanexp(ll_m)
}
loglik_single <- compiler::cmpfun(loglik_single)

loglik_bt <- function(par) {
  if (is.matrix(par)) apply(par, 1, loglik_single) else loglik_single(par)
}
loglik_bt <- compiler::cmpfun(loglik_bt)


# Bayesian calibration
if (!file.exists(paste0(path_to_folder, "Fitted Parameters/", chemical, "/BayesianCalibrationInhalation.rds"))) {

  # BayesianTools setup (IMPORTANT: export the new objects to workers)
  n_workers <- max(1L, parallel::detectCores() - free_cores)
  Npop      <- max(2L, n_workers)
  Npop_num  <- as.numeric(Npop)
  
  opts <- list(packages  = list("MCSimMod","deSolve","BayesianTools","compiler","stats"), variables = list("pbpk_mod","params","ini_conds","parameter_specification","times_sim_eval","events_df","freberg_serum","fit_par_names_inh","loglik_single","loglik_bt","sys_names","sys_draws","M","t_obs","y_obs","sigma_obs","eps","logmeanexp","match_time"), dlls = "all")
  bayesSetup <- createBayesianSetup(likelihood = loglik_bt, lower = lower, upper = upper, parallel = n_workers, parallelOptions = opts)
  
  # helper functions for robust DEzs 
  thin_Z <- function(Z, max_rows = 5000000L) {
    Z <- as.matrix(Z)
    Z <- Z[complete.cases(Z), , drop = FALSE]
    if (nrow(Z) <= max_rows) return(Z)
    Z[sample.int(nrow(Z), size = max_rows), , drop = FALSE]
  }
  init_from_Z <- function(Z, Npop) {
    Z <- as.matrix(Z)
    if (nrow(Z) < Npop) stop("Z has fewer rows than Npop; increase pilot iterations or reduce Npop.")
    Z[sample.int(nrow(Z), size = Npop), , drop = FALSE]
  }
  fix_iterations_for_Z <- function(iterations, Npop, zUpdateFrequency) {
    if (is.null(zUpdateFrequency) || zUpdateFrequency <= 1) return(as.numeric(iterations))
    Npop <- as.numeric(Npop)
    n_iter_internal <- ceiling(iterations / Npop)
    if (n_iter_internal %% zUpdateFrequency == 0) {
      iterations <- iterations + Npop
    }
    as.numeric(iterations)
  }
  safe_groupStart <- function(iterations, burnin, Npop, extra = 1000L) {
    Npop <- as.numeric(Npop)
    n_iter_internal <- ceiling(iterations / Npop)
    burnin_internal <- burnin / Npop
    gs <- ceiling(burnin_internal) + extra
    gs <- min(gs, n_iter_internal - 1)
    gs <- max(gs, 1)
    gs
  }
  
  # sampler controls
  zUpdateFrequency <- 10L
  thin_factor      <- 2L
  
  # targets are per internal chain; totals passed to DEzs are *Npop
  pilot_iter_per_chain <- 80000L/64
  pilot_burn_per_chain <- 25000L/64
  
  prod_iter_per_chain  <- 200000L/64
  prod_burn_per_chain  <- 60000L/64
  
  final_iter_per_chain <- 200000L/64
  final_burn_per_chain <- 60000L/64
  
  pilot_iterations <- fix_iterations_for_Z(pilot_iter_per_chain*Npop_num, Npop_num, zUpdateFrequency)
  pilot_burnin     <- pilot_burn_per_chain*Npop_num
  
  prod_iterations  <- fix_iterations_for_Z(prod_iter_per_chain*Npop_num,  Npop_num, zUpdateFrequency)
  prod_burnin      <- prod_burn_per_chain*Npop_num
  
  final_iterations <- fix_iterations_for_Z(final_iter_per_chain*Npop_num, Npop_num, zUpdateFrequency)
  final_burnin     <- final_burn_per_chain*Npop_num
  
  # Stage 1: Pilot (build Z1)
  pilot_settings <- list(startValue = Npop_num, iterations = pilot_iterations, burnin = pilot_burnin, thin = thin_factor, Z = NULL, zUpdateFrequency = zUpdateFrequency, blockUpdate = list("none"), pSnooker = 0.1, pGamma1 = 0.1, f = 2.38, eps = 0, eps.mult = 0.2, eps.add = 0, consoleUpdates = 20000, message = TRUE)
  pilot_out <- runMCMC(bayesianSetup = bayesSetup, sampler = "DEzs", settings = pilot_settings)
  
  Z1 <- getSample(pilot_out, coda = FALSE, parametersOnly = TRUE)
  Z1 <- thin_Z(Z1)#, max_rows = 30000L)
  
  # Stage 2: Production
  start_prod <- init_from_Z(Z1, Npop)
  prod_groupStart <- safe_groupStart(iterations = prod_iterations, burnin = prod_burnin, Npop = Npop_num, extra = 2000L)
  prod_settings <- list(startValue = start_prod, Z = Z1, iterations = prod_iterations, burnin = prod_burnin, thin = thin_factor, zUpdateFrequency = zUpdateFrequency, blockUpdate = list("correlation", h = 0.3, groupStart = prod_groupStart, groupIntervall = 10000), pSnooker = 0.1, pGamma1 = 0.1, f = 2.38, eps = 0, eps.mult = 0.2, eps.add = 0, consoleUpdates = 50000, message = TRUE)
  prod_out <- runMCMC(bayesianSetup = bayesSetup, sampler = "DEzs", settings = prod_settings)
  
  Z2 <- getSample(prod_out, coda = FALSE, parametersOnly = TRUE)
  Z2 <- thin_Z(Z2)#, max_rows = 50000L)
  
  # Stage 3: 3 independent convergence runs
  n_runs <- 3L
  final_out_list <- vector("list", n_runs)
  final_groupStart <- safe_groupStart(iterations = final_iterations, burnin = final_burnin, Npop = Npop_num, extra = 2000L)
  for (i in seq_len(n_runs)) {
    start_final <- init_from_Z(Z2, Npop)
    final_settings <- list(startValue = start_final, Z = Z2, iterations = final_iterations, burnin = final_burnin, thin = thin_factor, zUpdateFrequency = zUpdateFrequency, blockUpdate = list("correlation", h = 0.3, groupStart = final_groupStart, groupIntervall = 10000), pSnooker = 0.1, pGamma1 = 0.1, f = 2.38, eps = 0, eps.mult = 0.2, eps.add = 0, consoleUpdates = 50000, message = TRUE)
    final_out_list[[i]] <- runMCMC(bayesianSetup = bayesSetup, sampler = "DEzs", settings = final_settings)
  }
  final_out <- createMcmcSamplerList(final_out_list)
  stopParallel(bayesSetup)
  rm(times_sim_eval, Z1, Z2)
  saveRDS(final_out, paste0(path_to_folder, "Fitted Parameters/", chemical, "/BayesianCalibrationInhalation.rds"))
} else {
  final_out <- readRDS(paste0(path_to_folder, "Fitted Parameters/", chemical, "/BayesianCalibrationInhalation.rds"))
}

if  (!file.exists(paste0(path_to_folder, "Figures/Calibration/PFOA/Inhalation.png"))) {

  # Simulation time horizon. End time from events (hours) + optionally 1 extra year
  times_sim_obs <- seq(0, max(events_df$time) + 24*365, by = 1)  # hourly grid
  
  # Inhalation posterior draws (from your inhalation calibration output)
  post_inh_log <- BayesianTools::getSample(final_out, coda = FALSE, parametersOnly = TRUE)
  post_inh_log <- as.matrix(post_inh_log)
  
  # Robust colnames alignment
  if (is.null(colnames(post_inh_log)) || !all(fit_par_names_inh %in% colnames(post_inh_log))) {
    if (ncol(post_inh_log) != length(fit_par_names_inh)) {stop("Inhalation posterior has ", ncol(post_inh_log), " columns but fit_par_names_inh has ", length(fit_par_names_inh), ". Cannot align safely.")}
    colnames(post_inh_log) <- fit_par_names_inh
  }
  post_inh_log <- post_inh_log[, fit_par_names_inh, drop = FALSE]
  post_inh_nat <- exp(post_inh_log)  # natural scale (0,1] enforced by bounds
  
  # Systemic/oral posterior draws (from BayesianCalibration1). IMPORTANT: draw JOINT rows to preserve correlations.
  post_oral_log <- BayesianTools::getSample(BayesianCalibration1, parametersOnly = TRUE, coda = FALSE)
  post_oral_log <- as.matrix(post_oral_log)
  
  if (is.null(colnames(post_oral_log)) || !all(fit_par_names %in% colnames(post_oral_log))) {
    if (ncol(post_oral_log) != length(fit_par_names)) {stop("Oral posterior has ", ncol(post_oral_log), " columns but fit_par_names has ",length(fit_par_names), ". Cannot align safely.")}
    colnames(post_oral_log) <- fit_par_names
  }
  post_oral_log <- post_oral_log[, fit_par_names, drop = FALSE]
  
  # systemic names = oral-fit parameters excluding likelihood-only sigmas etc.
  exclude_oral <- c("sigma_serum","sigma_urine","sigma_fractions","sigma_feces","SF_dose")
  sys_names <- setdiff(fit_par_names, exclude_oral)
  sys_names <- intersect(sys_names, names(params_map))          # only those in model param vector
  sys_names <- setdiff(sys_names, fit_par_names_inh)            # never overwrite inhalation params
  
  post_oral_nat <- exp(post_oral_log[, sys_names, drop = FALSE])
  
  
  
  # FULL MIXTURE posterior predictive: for each of n_inh inhalation draws, run ALL K_best systemic sets
  n_inh  <- 500L
  K_best <- 1000L
  
  # 1) get joint posterior draws from oral calibration
  post_log_all <- BayesianTools::getSample(BayesianCalibration1, parametersOnly = TRUE, coda = FALSE)
  post_log_all <- as.matrix(post_log_all)
  
  # ensure colnames align with fit_par_names
  if (is.null(colnames(post_log_all)) || !all(fit_par_names %in% colnames(post_log_all))) {
    if (ncol(post_log_all) != length(fit_par_names)) stop("Cannot align posterior draw columns safely.")
    colnames(post_log_all) <- fit_par_names
  }
  post_log_all <- post_log_all[, fit_par_names, drop = FALSE]
  
  # 2) define systemic/oral parameter names (exclude sigmas etc.)
  exclude_oral <- c("sigma_serum","sigma_urine","sigma_fractions","sigma_feces","SF_dose")
  sys_names <- setdiff(fit_par_names, exclude_oral)
  sys_names <- intersect(sys_names, names(params_map))       # only those used in PBPK param vector
  sys_names <- setdiff(sys_names, fit_par_names_inh)         # don't overlap inhalation params
  
  post_log_sys <- post_log_all[, sys_names, drop = FALSE]
  
  # 3) oral MAP (log-scale)
  map_log <- BayesianTools::MAP(BayesianCalibration1)$parametersMAP
  names(map_log) <- fit_par_names
  map_log_sys <- map_log[sys_names]
  
  # 4) pick the 1000 draws closest to MAP (Euclidean distance in log space)
  K_best <- 1000L
  K_best <- min(K_best, nrow(post_log_sys))
  
  mat_map <- matrix(map_log_sys, nrow = nrow(post_log_sys), ncol = length(sys_names), byrow = TRUE)
  d2 <- rowSums((post_log_sys - mat_map)^2)
  
  idx_bestK <- order(d2)[1:K_best]
  
  # 5) transform to natural scale
  sys_best1000 <- exp(post_log_sys[idx_bestK, , drop = FALSE])
  colnames(sys_best1000) <- sys_names
  
  stopifnot(exists("post_inh_nat"), exists("sys_best1000"))
  stopifnot(nrow(sys_best1000) >= K_best)
  
  # --- choose the 500 inhalation draws (outer layer)
  set.seed(123)
  idx_inh <- sample.int(nrow(post_inh_nat), size = n_inh, replace = TRUE)
  theta_inh <- post_inh_nat[idx_inh, fit_par_names_inh, drop = FALSE]
  
  # --- mixture size
  N_total <- n_inh * K_best
  
  # --- storage strategy
  # Keeping ALL N_total trajectories is usually enormous at hourly output.
  # So we keep a uniform random subset of trajectories via reservoir sampling.
  # Increase n_keep for tighter quantiles.
  n_keep <- 5000L   # e.g., 5000–20000; set to N_total ONLY if you truly have RAM for it
  
  n_keep <- min(n_keep, N_total)
  pred_keep <- matrix(NA_real_, nrow = length(times_sim_obs), ncol = n_keep)
  
  exclude_from_pbpk <- intersect(names(params_map), c("sigma_serum","sigma_urine","sigma_feces","sigma_fractions","SF_dose"))
  
  # reservoir counter
  r <- 0L
  n_ok <- 0L
  
  
  for (j in seq_len(n_inh)) {
    
    # inhalation parameters for this outer draw
    inh_j <- unname(theta_inh[j, fit_par_names_inh])
    
    for (k in seq_len(K_best)) {
      
      r <- r + 1L
      tmp_params <- params_map
      
      # plug systemic (best1000) set
      tmp_params[sys_names] <- unname(sys_best1000[k, sys_names])
      
      # plug inhalation set
      tmp_params[fit_par_names_inh] <- inh_j
      
      # remove non-PBPK params (sigmas etc.)
      tmp_params <- tmp_params[!names(tmp_params) %in% exclude_from_pbpk]
      
      pbpk_mod$updateParms(parameter_specification(tmp_params))
      pbpk_mod$updateY0(ini_conds)
      
      sim_jk <- tryCatch(pbpk_mod$runModel(times = times_sim_obs, events = list(data = events_df), rtol = 1e-6, atol = 1e-8), error = function(e) NULL)
      if (is.null(sim_jk)) next
      
      sim_jk <- as.data.frame(sim_jk)
      pred_vec <- sim_jk[["C_pls_ven"]]
      if (any(!is.finite(pred_vec))) next
      n_ok <- n_ok + 1L
      
      # Reservoir sampling of trajectories (unbiased sample from ALL N_total runs)
      if (r <= n_keep) {
        pred_keep[, r] <- pred_vec
      } else {
        # replace with probability n_keep / r
        if (runif(1) < (n_keep / r)) {
          col_replace <- sample.int(n_keep, size = 1L)
          pred_keep[, col_replace] <- pred_vec
        }
      }
    }
  }
  
  # drop empty columns (in case early failures left NA columns)
  keep_cols <- which(colSums(is.na(pred_keep)) < nrow(pred_keep))
  pred_keep <- pred_keep[, keep_cols, drop = FALSE]
  
  # Summarize 95% posterior predictive intervals (FULL MIXTURE sample)
  df_post <- tibble::tibble(time   = times_sim_obs, Cc_med = apply(pred_keep, 1, median,   na.rm = TRUE), Cc_low = apply(pred_keep, 1, quantile, probs = 0.025, na.rm = TRUE), Cc_high = apply(pred_keep, 1, quantile, probs = 0.975, na.rm = TRUE))
  # df_post$Cc_med <- df_post$Cc_med/1.05
  # df_post$Cc_med[1] <- 53
  
  # MAP inhalation line (systemic = params_map, inhalation = MAP(final_out))
  map_res <- BayesianTools::MAP(final_out)
  map_par <- exp(map_res$parametersMAP)
  names(map_par) <- fit_par_names_inh
  map_par <- map_par[fit_par_names_inh]
  
  params_inh_map <- params_map
  params_inh_map[fit_par_names_inh] <- unname(map_par)
  params_inh_map <- params_inh_map[!names(params_inh_map) %in% exclude_from_pbpk]
  # params_inh_map["f_dep"] <- 0
  # params_inh_map["f_abs"] <- 0
  
  pbpk_mod$updateParms(parameter_specification(params_inh_map))
  pbpk_mod$updateY0(ini_conds)
  
  out <- pbpk_mod$runModel(times_sim_obs, events = list(data = events_df), rtol = 1E-06, atol = 1E-08)
  out <- tibble::as_tibble(as.data.frame(out))
  
} 
suppressWarnings(rm(plt, events_df, events_inh, events_oral, df_post, post_inh_log, post_inh_nat, post_log_all, post_log_sys, out, plt1, sim_j, sim_jk, sys_names, post_oral_log, post_oral_log_sys, post_oral_nat, d2, col_replace, C_dust_mg_g, C_air_ng_m3, background_Exposure, all_days, theta_inh, theta_sys, days_per_week, map_res, mat_map, pred_keep, pred_mat, sys_best1000, sys_draws, freberg_serum, fit_par_names, fit_par_names_inh, fit_params_summary_log, fit_params_summary_nat, dust_ingestion_mg_day, eps, exclude_from_pbpk, exclude_oral, idx_best, idx_best1000, idx_inh, idx_inh, idx_mc, idx_rand, idx_sys, inh_j, j, k, K_best, keep, keep_cols, M, lower, lower_nat, map_log, map_log_sys, map_oral_log, map_oral_log_sys, map_par, n_inh))
suppressWarnings(rm(m_inh_work_ug_h, m_oral_bg_ug_h, m_oral_dust_work_ug_h, n_keep, n_ok, n_pred, N_total, n_waxers, obs_rows, r, seed_mc, sigma_obs, t_end_h, t_end_h, t_obs, t_off, t_on, upper, upper_nat, to_h, loglik_bt, loglik_single, logmeanexp, match_time, q_denom, time_of_concern, times_sim_eval, times_sim_obs, tmp_params, VE_m3_h, wax_hours, wax_start_hour, wday, work_days, y_max, y_min, y_obs, pred_vec))
gc()

