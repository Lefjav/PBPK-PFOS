#------------------------------------------------------------------------------#
# estimate permeability coefficients for multiple organs
permeability_estimator <- function(MW) {
  
  # Hydraulic conductivity, (ml/min/N)
  Lp <- c(GIT = mean(c(Large_intestine = 6.73E-03, Small_intestine = 5.54E-03, Stomach = 1.43E-03)), PV = 1.40E-03, Liv = 1.40E-03, Pan = 1.16E-03, Spl = 1.40E-03, Kid = 4.5E-03, Thr = 3.24E-04, Adi = 3.24E-04, Bon = 3.24E-04, Brn = 1.80E-06, Gon = 3.24E-04, Hrt = 5.16E-04, Mus = 3.24E-04, Skn = 7.01E-04, Thy = 3.24E-04, Bre = 3.24E-04, Lng = 2.04E-04, ArBl = 3.24E-04, Vbl = 3.24E-04)
  
  # Fraction of flow via large pores
  aL <- c(GIT = mean(c(Large_intestine = 0.05, Small_intestine = 0.05, Stomach = 0.05)), PV = 0.05, Liv = 0.80, Pan = 0.05, Spl = 0.80, Kid = 0.05, Thr = 0.05, Adi = 0.05, Bon = 0.05, Brn = 0.05, Gon = 0.05, Hrt = 0.05, Mus = 0.05, Skn = 0.05, Thy = 0.05, Bre = 0.05, Lng = 0.05, ArBl = 0.05, Vbl = 0.05)
  
  # Radius of small pores (nm)
  rS <- c(GIT = mean(c(Large_intestine = 4.5, Small_intestine = 4.5, Stomach = 4.5)), PV = 9, Liv = 9, Pan = 4.5, Spl = 9, Kid = 4.5, Thr = 4.5, Adi = 4.5, Bon = 4.5, Brn = 4.5, Gon = 4.5, Hrt = 4.5, Mus = 4.5, Skn = 4.5, Thy = 4.5, Bre = 4.5, Lng = 4.5, ArBl = 4.5, Vbl = 4.5)
  
  # Radius of large pores (nm)
  rL <- c(GIT = mean(c(Large_intestine = 25, Small_intestine = 25, Stomach = 25)), PV = 33, Liv = 33, Pan = 25, Spl = 33, Kid = 25, Thr = 25, Adi = 25, Bon = 25, Brn = 25, Gon = 25, Hrt = 25, Mus = 25, Skn = 25, Thy = 25, Bre = 25, Lng = 25, ArBl = 25, Vbl = 25)
  
  # define water viscosity
  h <- 1.17E-09 # N*min/cm2
  
  # define the gas constant body temperature
  RT <- 2.58E+05 # N*cm/mol
  
  # define the Avogadro number
  Na <- 6.022E+23 #mol^-1
  
  # solute radius definition
  ae <- 0.0333*MW**0.4226 # nm
  
  # introduce diffusion coefficient
  D <- RT/(6*pi*Na*ae*h) # cm3/(nm*min)
  
  # define the ratio of small pores
  gamma_S <- ae/rS
  
  # define the ration large pores
  gamma_L <- ae/rL
  
  # introduce dimensionless parameter xi for small pores
  xi_S <- ((1-gamma_S)^(9/2))/(1 - 0.3956*gamma_S + 1.0616*gamma_S**2)
  
  # introduce dimensionless parameter xi for large pores
  xi_L <- ((1-gamma_L)^(9/2))/(1 - 0.3956*gamma_L + 1.0616*gamma_L**2)
  
  # define the ratio for the small pores
  ratio_s <- (1 - aL)*(8*h*Lp)/rS**2 # ml/cm4
  
  # define the ration for the large pores
  ratio_L <- aL*(8*h*Lp)/rL**2
  
  # introduce the permeability for the small pores
  PS <- xi_S*D*ratio_s 
  
  # introduce the permeability for the large pores
  PL <- xi_L*D*ratio_L
  
  # estimate total permeability
  P <- PS + PL
  P <- P*6*10**19 # L/(cm2*h)
  return(P)
}