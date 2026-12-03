#------------------------------------------------------------------------------#
# Core Rodgers & Rowland estimator
estimate_Kp_RodgersRowland <- function(compound, path_to_INTEGRA) {
  
  # fraction_ionized: calculates fraction ionized/un-ionized for monoprotic and multiprotic species
  fraction_ionized_general <- function(pKa, pKa_type, pH) {
    # pKa, pKa_type can be vectors; returns list with fraction_neutral and fraction_ionized
    if (length(pKa) == 1) {
      if (pKa_type == "base") {
        f_ion <- 1 / (1 + 10^(pH - pKa))   # fraction protonated (cation)
        f_neutral <- 1 - f_ion
      } else if (pKa_type == "acid") {
        f_ion <- 1 / (1 + 10^(pKa - pH))   # fraction deprotonated (anion)
        f_neutral <- 1 - f_ion
      } else {
        f_ion <- 0
        f_neutral <- 1
      }
      return(list(f_neutral = f_neutral, f_ion = f_ion))
    } else {
      # Simplified multiprotic handling (approximate): treat groups sequentially and compute fraction of fully neutral species vs any ionized state. This is an approximation — for full multiprotic speciation use speciation solvers.
      stop("Multiprotic speciation not implemented in this simplified helper. Provide single pKa or request extension.")
    }
  }
  
  # Adjustable empirical parameters. Rodgers & Rowland papers fit certain empirical factors. We provide sensible named parameters that you may override. If you want exact fitted values from the papers, ask me and I will fetch them.
  rr_params <- list(pH_plasma = 7.4,
                    pH_intracellular = 7.0,   # typical intracellular pH; only used if inc_intracellular_pH = TRUE
                    alpha_np = 1.0,           # alpha_np: relative affinity of neutral phospholipids for the neutral form (multiplier on P)
                    alpha_nl = 1.0,           # alpha_nl: relative affinity multiplier for neutral lipids (usually ~1 because lipids ~octanol)
                    gamma_ap = 0.5,           # gamma_ap: affinity multiplier for acidic phospholipids for ionized bases (cationic binding)
                    gamma_np_ion = 0.5,       # gamma_np_ion: affinity multiplier for neutral phospholipids for ionized acids (anionic binding)
                    alpha_pr = 0.2)           # protein partition coefficient multiplier (empirical); often treated separately via binding constants
  
  # import tissue composition data
  tissue_comp <- readxl::read_xlsx(paste0(path_to_INTEGRA, "Data/TissueCompositions.xlsx"))
  tissue_comp <- tissue_comp[, 1:(ncol(tissue_comp)-2)]
  
  # Convert logP to P
  P <- 10^(compound$logP)
  
  # Plasma/intracellular pH
  pH_p <- rr_params$pH_plasma
  pH_i <- ifelse(compound$inc_intracellular_pH, rr_params$pH_intracellular, pH_p)
  
  # Ionization in plasma
  ion_p <- fraction_ionized_general(compound$pKa, compound$pKa_type, pH_p)
  # Ionization intracellular (if different pH)
  ion_i <- if (pH_i != pH_p) fraction_ionized_general(compound$pKa, compound$pKa_type, pH_i) else ion_p
  
  # For the Rodgers & Rowland approach we calculate partitioning contributions from:
  # - Neutral lipids (NL) ~ octanol-like: contribution proportional to P
  # - Neutral phospholipids (NP): often correlated with P but with different scaling
  # - Acidic phospholipids (AP): important for cationic (basic) drugs
  # - Proteins (PR): weakly correlated with logP and compound charge
  # - Water (W): baseline
  
  tissues <- tissue_comp$tissue
  Kp <- numeric(length(tissues))
  
  for (i in seq_along(tissues)) {
    fw <- tissue_comp$f_water[i]
    fnl <- tissue_comp$f_neutral_lipid[i]
    fnp <- tissue_comp$f_neutral_phospho[i]
    fap <- tissue_comp$f_acidic_phospho[i]
    fp  <- tissue_comp$f_protein[i]
    
    # Contribution from neutral species partitioning into neutral lipids and neutral phospholipids
    neutral_conc_factor <- ion_p$f_neutral  # fraction neutral in plasma
    
    # neutral partitioning into neutral lipid: assumed proportional to P * alpha_nl
    part_nl <- neutral_conc_factor * (P * rr_params$alpha_nl) * fnl
    
    # neutral partitioning into neutral phospholipid: assumed proportional to P * alpha_np
    part_np_neutral <- neutral_conc_factor * (P * rr_params$alpha_np) * fnp
    
    # Ionized-species specific contributions (species and tissue dependent):
    # - For basic drugs (cationic when ionized): they bind to acidic phospholipids (AP)
    # - For acidic drugs (anionic when ionized): they can interact with neutral phospholipids (NP)
    ion_part <- 0
    if (compound$charge == "base") {
      # fraction ionized in plasma (cation)
      fion_p <- ion_p$f_ion
      # cations have affinity for acidic phospholipids (gamma_ap)
      ion_part <- fion_p * rr_params$gamma_ap * fap
      # optionally include a small contribution to protein binding from ionized form
      ion_part <- ion_part + fion_p * rr_params$alpha_pr * fp * 0.1
      
    } else if (compound$charge == "acid") {
      # fraction ionized in plasma (anion)
      fion_p <- ion_p$f_ion
      # anions may partition into neutral phospholipids to some degree
      ion_part <- fion_p * rr_params$gamma_np_ion * fnp
      ion_part <- ion_part + fion_p * rr_params$alpha_pr * fp * 0.1
      
    } else if (compound$charge == "zwitterion") {
      # split ionized fractions between acid- and base-like interactions (approximate)
      fion_p <- ion_p$f_ion
      ion_part <- fion_p * (rr_params$gamma_ap * fap * 0.5 + rr_params$gamma_np_ion * fnp * 0.5)
    }
    
    # Protein-associated contribution (neutral and ionized can bind to proteins)
    prot_part <- (neutral_conc_factor * rr_params$alpha_pr * fp) + (ion_part * 0) # ion_part accounted above
    
    # Water contribution: assume unbound fraction partitions into water volume
    water_part <- fw
    
    # Sum all partitioning contributions (numerator of Kp)
    Kp_num <- part_nl + part_np_neutral + ion_part + prot_part + water_part
    
    # Convert to tissue:plasma by dividing by (fup * BP) per by Rodgers & Rowland normalization
    Kp[i] <- Kp_num / (compound$fup * compound$BP)
  }
  
  return(data.frame(tissue = tissues, Kp = Kp, stringsAsFactors = FALSE))
}


#------------------------------------------------------------------------------#
# Generate micro-environment schedule for PBPK modeling
generate_microenvironment_schedule <- function(n_days = 7,                      # Number of days to simulate (default = 7)
                                               person_type = "worker",          # Type of person: "worker", "remote_worker", "retired", "student"
                                               variability_level = "medium",    # Level of randomness: "none", "low", "medium", "high"
                                               return_type = "schedule",        # Output format: "schedule", "summary", "both"
                                               seed = 123) {                    # Random seed for reproducibility
  
  # Set seed for reproducibility
  set.seed(seed)
  
  # Define base schedules for different person types
  base_schedules <- list(
    worker = list(
      weekday = c(rep("home", 7),   # 12AM-7AM: Sleep
                  "home",           # 7-8AM: Morning prep
                  "commute",        # 8-9AM: Commute
                  rep("work", 8),   # 9AM-5PM: Work
                  "commute",        # 5-6PM: Commute home
                  rep("home", 6)),  # 6PM-12AM: Evening
      weekend = c(rep("home", 9),   # 12AM-9AM: Sleep
                  rep("other", 4),  # 9AM-1PM: Activities
                  rep("home", 2),   # 1-3PM: Home
                  rep("other", 3),  # 3-6PM: Activities
                  rep("home", 6))   # 6PM-12AM: Evening
    ),
    
    remote_worker = list(
      weekday = c(rep("home", 24)), # All day at home
      weekend = c(rep("home", 10),  # 12AM-10AM: Sleep
                  rep("other", 4),  # 10AM-2PM: Activities
                  rep("home", 10))  # 2PM-12AM: Home
    ),
    
    retired = list(
      weekday = c(rep("home", 9),   # 12AM-9AM: Sleep
                  rep("other", 4),  # 9AM-1PM: Activities
                  rep("home", 8),   # 1-9PM: Home
                  rep("other", 2),  # 9-11PM: Evening walk
                  "home"),          # 11PM-12AM: Home
      weekend = c(rep("home", 10),  # 12AM-10AM: Sleep
                  rep("other", 6),  # 10AM-4PM: Family/activities
                  rep("home", 8))   # 4PM-12AM: Home
    ),
    
    student = list(
      weekday = c(rep("home", 7),   # 12AM-7AM: Sleep
                  "home",           # 7-8AM: Prep
                  "commute",        # 8-9AM: Commute
                  rep("school", 6), # 9AM-3PM: School
                  "commute",        # 3-4PM: Commute
                  rep("home", 3),   # 4-7PM: Home
                  rep("other", 2),  # 7-9PM: Activities
                  rep("home", 3)),  # 9PM-12AM: Home
      weekend = c(rep("home", 10),  # 12AM-10AM: Sleep
                  rep("other", 8),  # 10AM-6PM: Activities
                  rep("home", 6))   # 6PM-12AM: Home
    )
  )
  
  # Apply variability based on level
  apply_variability <- function(schedule, level) {
    if (level == "none") return(schedule)
    
    varied_schedule <- schedule
    n <- length(schedule)
    
    for (i in 1:n) {
      if (level == "low" && runif(1) < 0.05) {
        # 5% chance of change
        varied_schedule[i] <- sample(c("home", "other"), 1)
      } else if (level == "medium" && runif(1) < 0.1) {
        # 10% chance of change  
        varied_schedule[i] <- sample(c("home", "work", "other", "commute"), 1, 
                                     prob = c(0.6, 0.2, 0.15, 0.05))
      } else if (level == "high" && runif(1) < 0.15) {
        # 15% chance of change
        varied_schedule[i] <- sample(c("home", "work", "other", "commute"), 1)
      }
    }
    return(varied_schedule)
  }
  
  # Generate full schedule
  full_schedule <- character(0)
  day_types <- ifelse(1:n_days %in% c(6, 7), "weekend", "weekday") # Sat/Sun are weekends
  
  for (day in 1:n_days) {
    day_type <- day_types[day]
    base_day <- base_schedules[[person_type]][[day_type]]
    
    # Apply variability
    varied_day <- apply_variability(base_day, variability_level)
    full_schedule <- c(full_schedule, varied_day)
  }
  
  # Create schedule dataframe
  hours <- 1:length(full_schedule)
  days <- rep(1:n_days, each = 24)
  day_names <- rep(rep(c("Weekday", "Weekend"), c(5, 2)), length.out = n_days)[days]
  schedule_df <- data.frame(hour = hours, day = days, day_type = day_names, location = full_schedule, stringsAsFactors = FALSE)
  
  # Calculate summary statistics
  summary_stats <- list(total_hours = length(full_schedule), home_hours = sum(full_schedule == "home"), work_hours = sum(full_schedule == "work"), commute_hours = sum(full_schedule == "commute"), other_hours = sum(full_schedule == "other"), school_hours = sum(full_schedule == "school"), home_fraction = sum(full_schedule == "home") / length(full_schedule), daily_home_hours = tapply(full_schedule == "home", days, sum), hourly_pattern = table(full_schedule) / length(full_schedule))
  
  # Return based on requested type
  if (return_type == "schedule") {
    return(schedule_df)
  } else if (return_type == "summary") {
    return(summary_stats)
  } else {
    return(list(schedule = schedule_df, summary = summary_stats))
  }
}


#------------------------------------------------------------------------------#
# Generate chemical intake time-series based on meal patterns
generate_intake_time_series <- function(daily_intake = 10,                                          # (ug/day). Total daily chemical intake (mg)
                                        meal_times = list(breakfast = 8, lunch = 13, dinner = 19),  # List of meal times in hours (0-23)
                                        meal_weights = c(0.3, 0.4, 0.3),                            # Relative weights for meal distribution (sums to 1)
                                        days = 1,                                                   # Number of days to simulate
                                        bioavailability = 1.0) {                                    # Bioavailability fraction (0-1)
  # define start date
  start_date = as.Date("2024-01-01")
  
  # Validate inputs
  if (abs(sum(meal_weights) - 1) > 0.001) {
    stop("Meal weights must sum to 1")
  }
  
  if (length(meal_times) != length(meal_weights)) {
    stop("Number of meal times must match number of meal weights")
  }
  
  # Calculate intake per meal
  meal_intakes <- daily_intake * meal_weights
  
  # Generate time sequence
  start_datetime <- as.POSIXct(paste(start_date, "00:00:00"))
  end_datetime <- start_datetime + days * 24 * 3600 - 3600  # Subtract 1 hour to end at 23:00
  time_seq <- seq(from = start_datetime, to = end_datetime, by = "hour")
  
  # Initialize intake vector
  intake <- numeric(length(time_seq))
  
  # Assign intake to meal times for each day
  for (day in 0:(days-1)) {
    day_start <- day * 24
    meal_hours <- unlist(meal_times) + day_start
    
    # Ensure meal hours are within bounds
    meal_hours <- meal_hours[meal_hours < length(time_seq)]
    
    if (length(meal_hours) > 0) {
      intake[meal_hours + 1] <- meal_intakes[1:length(meal_hours)] * bioavailability
    }
  }
  
  # Create result data frame
  result <- data.frame(datetime = time_seq, hour = as.numeric(format(time_seq, "%H")), day = as.numeric(format(time_seq, "%d")), intake_mg = intake, cumulative_intake_mg = cumsum(intake))
  return(result)
}


compute_body <- function(Body, path_to_folder, bw = NULL) {
  # define equations from Beaudouin et al.
  Eq1 <- function(H1, H0, S0, S1, theta, Age) {H1 - (H1-H0)/(exp(S0*(Age-theta)) + exp(S1*(Age-theta)))}
  Eq2 <- function(yinf, y0, lamda, Age) {(yinf + (y0 - yinf)*exp(lamda*Age))}
  PM2 <- function(a, b, c, Age) {a*Age**2 + b*Age + c}
  
  # function to estimate the volume of Thymus from ICRP 2002
  V_thymus <- function(Gender, Body) {
    
    # ICRP
    
    #-------------- 2a. male-specific physiological equations for models --------#
    
    if (Gender == 1) {
      
      data <- tibble::tibble(Age = c(0, 1, 5, 10, 15, 18), Volume = c(0.012682927, 0.029268293, 0.029268293, 0.03902439, 0.034146341, 0.024390244))
      
      # model for 0-5
      model_0_5 <- data[1:3, ]
      model_0_5 <- lm(Volume ~ Age, data = model_0_5)
      model_0_5 <- predict(model_0_5, data.frame(Age = Body$Male$age_y))
      model_0_5 <- model_0_5[Body$Male$age_y <= 1.85]
      
      # model 5-10
      model_5_10 <- data[3:4, ]
      model_5_10 <- lm(Volume ~ Age, data = model_5_10)
      model_5_10 <- predict(model_5_10, data.frame(Age = Body$Male$age_y))
      model_5_10 <- model_5_10[intersect(which(Body$Male$age_y > 1.85), which(Body$Male$age_y <= 10))]
      
      # model 10-15
      model_10_15 <- data[4:5, ]
      model_10_15 <- lm(Volume ~ Age, data = model_10_15)
      model_10_15 <- predict(model_10_15, data.frame(Age = Body$Male$age_y))
      model_10_15 <- model_10_15[intersect(which(Body$Male$age_y > 10), which(Body$Male$age_y <= 15))]
      
      # model 15-18
      model_15_18 <- data[5:6, ]
      model_15_18 <- lm(Volume ~ Age, data = model_15_18)
      model_15_18 <- predict(model_15_18, data.frame(Age = Body$Male$age_y))
      model_15_18 <- model_15_18[intersect(which(Body$Male$age_y > 15), which(Body$Male$age_y <= 18))]
      
      # model 18+ 
      model_18_plus <- 0.000007*Body$Male$age_y**4 - 0.0003*Body$Male$age_y**3 + 0.0031*Body$Male$age_y**2 - 0.0116*Body$Male$age_y + 0.038
      model_18_plus[Body$Male$age_y > 18] <- 0.024390244 
      model_18_plus <- model_18_plus[Body$Male$age_y > 18]
      
      # finalize the thymus timeseries development
      Model_1 <- c(model_0_5, model_5_10, model_10_15, model_15_18, model_18_plus)
      
    } else {
      
      #-------------- 2b. female-specific physiological equations for models ------#
      
      data <- tibble::tibble(Age = c(0, 1, 5, 10, 15, 18), Volume = c(0.012682927, 0.029268293, 0.029268293, 0.034146341, 0.029268293, 0.019512195))
      
      # model for 0-5
      model_0_5 <- data[1:3, ]
      model_0_5 <- lm(Volume ~ Age, data = model_0_5)
      model_0_5 <- predict(model_0_5, data.frame(Age = Body$Female$age_y))
      model_0_5 <- model_0_5[Body$Female$age_y <= 4]
      
      # model 5-10
      model_5_10 <- data[3:4, ]
      model_5_10 <- lm(Volume ~ Age, data = model_5_10)
      model_5_10 <- predict(model_5_10, data.frame(Age = Body$Female$age_y))
      model_5_10 <- model_5_10[intersect(which(Body$Female$age_y > 4), which(Body$Female$age_y <= 10))]
      
      # model 10-15
      model_10_15 <- data[4:5, ]
      model_10_15 <- lm(Volume ~ Age, data = model_10_15)
      model_10_15 <- predict(model_10_15, data.frame(Age = Body$Female$age_y))
      model_10_15 <- model_10_15[intersect(which(Body$Female$age_y > 10), which(Body$Female$age_y <= 15))]
      
      # model 15-18
      model_15_18 <- data[5:6, ]
      model_15_18 <- lm(Volume ~ Age, data = model_15_18)
      model_15_18 <- predict(model_15_18, data.frame(Age = Body$Female$age_y))
      model_15_18 <- model_15_18[intersect(which(Body$Female$age_y > 15), which(Body$Female$age_y <= 16.5))]
      
      # model 18+ 
      model_18_plus <- 0.000007*Body$Female$age_y**4 - 0.0003*Body$Female$age_y**3 + 0.0031*Body$Female$age_y**2 - 0.0116*Body$Female$age_y + 0.038
      model_18_plus[Body$Female$age_y > 16.5] <- 0.024390244 
      model_18_plus <- model_18_plus[Body$Female$age_y > 16.5]
      
      # finalize the thymus timeseries development
      Model_1 <- c(model_0_5, model_5_10, model_10_15, model_15_18, model_18_plus)
    }
    return(unname(Model_1))
  }

  # introduce Bodyweight
  Body$Male$BW <- Eq1(H1 = 74.1624, H0 = 57.1996, S0 = 0.6347, S1 = 0.0546, theta = 13.3102, Age = Body$Male$age_y)
  Body$Male$BW[Body$Male$age_y > 19] <- PM2(a = -0.0113, b = 1.1182, c = 56.744, Age = Body$Male$age_y[Body$Male$age_y > 19])
  
  Body$Female$BW <- Eq1(H1 = 62.9549, H0 = 49.3657, S0 = 0.8404, S1 = 0.0671, theta = 11.5669, Age = Body$Female$age_y)
  Body$Female$BW[Body$Female$age_y > 17.94] <- PM2(a = -0.0126, b = 1.2503, c = 44.4459, Age = Body$Female$age_y[Body$Female$age_y > 17.94])

  if (!is.null(bw)) {
    Body$Male$BW   <- bw
    Body$Female$BW <- bw
  }

  # introduce height
  
  # introduce BMI
  
  # introduce Hematocrit: Fraction [0-1]: https://doi.org/10.1016/j.envres.2020.109307
  Body$Male$HCT <- -0.1*Body$Male$age_y**0.00000000000966 - 0.1*(Body$Male$age_y**0.00000155) + 0.00000055*Body$Male$age_y + 0.58
  Body$Male$HCT[Body$Male$age_y > 18] <- 0.4667221
  
  Body$Female$HCT <- Body$Male$HCT*(1-0.1375) # we assumed a percentage of 13.75% between males and females
  
  # total skin surface of the individual ICRP 89: page 64
  # Body[["M"]]$S_skin <- Surface_Area_Estimator(Height = Body[["M"]]$HT, Bodyweight = Body[["M"]]$BW) # cm2
  
  # urine Void
  Body$Male$kvoid <- 0.0000001*Body$Male$age_y**5 - 0.000008*Body$Male$age_y**4 + 0.0002*Body$Male$age_y**3 - 0.0014*Body$Male$age_y**2 + 0.0054*Body$Male$age_y + 0.0125
  Body$Female$kvoid <- -0.00000003*Body$Female$age_y**5 - 0.000003*Body$Female$age_y**4 + 0.0001*Body$Female$age_y**3 - 0.0013*Body$Female$age_y**2 + 0.0053*Body$Female$age_y + 0.0125
  
  # introduce total cardiac output: https://doi.org/10.1080/15287390600631789
  Body$Male$Q_TOT <- 60*0.2519*Body$Male$BW**0.7609
  Body$Female$Q_TOT <- 60*0.2508*Body$Female$BW**0.7815
  
  Body$Male$Q_TOT <- Body$Male$Q_TOT - 2.5*0.01*Body$Male$Q_TOT - 0.3*0.01*Body$Male$Q_TOT - 0.06*0.01*Body$Male$Q_TOT - 1.389*0.01*Body$Male$Q_TOT # we remove Bronchial tissue flow and adrenal flow, and rest of the body flow
  Body$Female$Q_TOT <- Body$Female$Q_TOT - 2.5*0.01*Body$Female$Q_TOT - 0.3*0.01*Body$Female$Q_TOT - 0.06*0.01*Body$Female$Q_TOT - 1.52*0.01*Body$Female$Q_TOT 
  
  
  #-------------------------- volumetric Flows (L/h) --------------------------#
  
  # import cardiac output fractions
  CardiacOutputFractions <- readxl::read_xlsx(file.path(path_to_folder, "PHYSIOLOGICAL.xlsx"), sheet = "% cardiac output")
  
  # (l/h) Stomach and oesophagus
  Body$Male$Q_sto <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Stomach and oesophagus"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_sto <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Stomach and oesophagus"), "Females"]))*0.01*Body$Female$Q_TOT
  
  Body$Male$Q_TOT <- Body$Male$Q_TOT - Body$Male$Q_sto
  Body$Female$Q_TOT <- Body$Female$Q_TOT - Body$Female$Q_sto
  
  # (l/h) Small intestine
  Body$Male$Q_sin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Small intestine"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_sin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Small intestine"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h) Large intestine
  Body$Male$Q_lin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Large intestine"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_lin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Large intestine"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  GI Tract
  Body$Male$Q_GI <- Body$Male$Q_sin + Body$Male$Q_lin# Body$Male$Q_sto
  Body$Female$Q_GI <- Body$Female$Q_sin + Body$Female$Q_lin# Body$Female$Q_sto
  
  # (l/h)  Portal Vein
  Body$Male$Q_pv <- Body$Male$Q_GI
  Body$Female$Q_pv <- Body$Female$Q_GI
  
  # (l/h)  Pancreas
  Body$Male$Q_pan <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Pancreas"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_pan <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Pancreas"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Spleen
  Body$Male$Q_spl <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Spleen"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_spl <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Spleen"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Liver
  Body$Male$Q_liv <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Liver"), "Males"]))*0.01*Body$Male$Q_TOT
  Body$Female$Q_liv <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Liver"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Thyroid
  Body$Male$Q_thr <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Thyroid"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_thr <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Thyroid"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Kidney
  Body$Male$Q_kid <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Kidneys"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_kid <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Kidneys"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Adipose
  Body$Male$Q_adi <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Adipose"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_adi <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Adipose"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Bones: Red Marrow
  Body$Male$Q_brm <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Red Marrow"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_brm <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Red Marrow"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Bones: Trabecular bone
  Body$Male$Q_btb <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Trabecular bone"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_btb <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Trabecular bone"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Bones: Cortical bone
  Body$Male$Q_bcb <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Cortical bone"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_bcb <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Cortical bone"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Bones: Other skeleton
  Body$Male$Q_bos <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Other skeleton"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_bos <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Bones: Other skeleton"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Bones
  Body$Male$Q_bone <- Body$Male$Q_brm + Body$Male$Q_btb + Body$Male$Q_bcb + Body$Male$Q_bos
  Body$Female$Q_bone <- Body$Female$Q_brm + Body$Female$Q_btb + Body$Female$Q_bcb + Body$Female$Q_bos
  
  # (l/h)  Brain
  Body$Male$Q_brn <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Brain"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_brn <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Brain"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Gonads
  Body$Male$Q_gon <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Gonads"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_gon <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Gonads"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Heart
  Body$Male$Q_hrt <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Coronary tissue"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_hrt <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Coronary tissue"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Muscles
  Body$Male$Q_mus <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skeletal muscle"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_mus <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skeletal muscle"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Skin
  Body$Male$Q_skin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skin"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_skin <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Skin"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Thymus
  Body$Male$Q_thy <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Lymph nodes"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_thy <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Lymph nodes"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Breast
  Body$Male$Q_bre <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Breast"), "Males"]))*0.01*Body$Male$Q_TOT 
  Body$Female$Q_bre <- unname(unlist(CardiacOutputFractions[which(CardiacOutputFractions$Tissue == "Breast"), "Females"]))*0.01*Body$Female$Q_TOT
  
  # (l/h)  Lungs
  Body$Male$Q_lung <- Body$Male$Q_TOT
  Body$Female$Q_lung <- Body$Female$Q_TOT
  
  suppressWarnings(remove(CardiacOutputFractions))
  
  
  #-------------------------- Organ fractions Fraction [0-1] ------------------#
  
  # import the organs compostion
  OrganFractions <- readxl::read_xlsx(file.path(path_to_folder, "PHYSIOLOGICAL.xlsx"), sheet = "OrganFractions")
  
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
  
  # introduce body fractions into the Body
  Body$Male$f_vas_GI <- f_vas_GI
  Body$Female$f_vas_GI <- f_vas_GI
  
  Body$Male$f_int_GI <- f_int_GI
  Body$Female$f_int_GI <- f_int_GI
  
  Body$Male$f_cell_GI <- f_cell_GI
  Body$Female$f_cell_GI <- f_cell_GI
  
  Body$Male$f_vas_liv <- f_vas_liv
  Body$Female$f_vas_liv <- f_vas_liv
  
  Body$Male$f_int_liv <- f_int_liv
  Body$Female$f_int_liv <- f_int_liv
  
  Body$Male$f_cell_liv <- f_cell_liv
  Body$Female$f_cell_liv <- f_cell_liv
  
  Body$Male$f_vas_pan <- f_vas_pan
  Body$Female$f_vas_pan <- f_vas_pan
  
  Body$Male$f_int_pan <- f_int_pan
  Body$Female$f_int_pan <- f_int_pan
  
  Body$Male$f_cell_pan <- f_cell_pan
  Body$Female$f_cell_pan <- f_cell_pan
  
  Body$Male$f_vas_spl <- f_vas_spl
  Body$Female$f_vas_spl <- f_vas_spl
  
  Body$Male$f_int_spl <- f_int_spl
  Body$Female$f_int_spl <- f_int_spl
  
  Body$Male$f_cell_spl <- f_cell_spl
  Body$Female$f_cell_spl <- f_cell_spl
  
  Body$Male$f_vas_thr <- f_vas_thr
  Body$Female$f_vas_thr <- f_vas_thr
  
  Body$Male$f_int_thr <- f_int_thr
  Body$Female$f_int_thr <- f_int_thr
  
  Body$Male$f_cell_thr <- f_cell_thr
  Body$Female$f_cell_thr <- f_cell_thr
  
  Body$Male$f_vas_kid <- f_vas_kid
  Body$Female$f_vas_kid <- f_vas_kid
  
  Body$Male$f_int_kid <- f_int_kid
  Body$Female$f_int_kid <- f_int_kid
  
  Body$Male$f_cell_kid <- f_cell_kid
  Body$Female$f_cell_kid <- f_cell_kid
  
  Body$Male$f_vas_adi <- f_vas_adi
  Body$Female$f_vas_adi <- f_vas_adi
  
  Body$Male$f_int_adi <- f_int_adi
  Body$Female$f_int_adi <- f_int_adi
  
  Body$Male$f_cell_adi <- f_cell_adi
  Body$Female$f_cell_adi <- f_cell_adi
  
  Body$Male$f_vas_bone <- f_vas_bone
  Body$Female$f_vas_bone <- f_vas_bone
  
  Body$Male$f_int_bone <- f_int_bone
  Body$Female$f_int_bone <- f_int_bone
  
  Body$Male$f_cell_bone <- f_cell_bone
  Body$Female$f_cell_bone <- f_cell_bone
  
  Body$Male$f_vas_brn <- f_vas_brn
  Body$Female$f_vas_brn <- f_vas_brn
  
  Body$Male$f_int_brn <- f_int_brn
  Body$Female$f_int_brn <- f_int_brn
  
  Body$Male$f_cell_brn <- f_cell_brn
  Body$Female$f_cell_brn <- f_cell_brn
  
  Body$Male$f_vas_gon <- f_vas_gon
  Body$Female$f_vas_gon <- f_vas_gon
  
  Body$Male$f_int_gon <- f_int_gon
  Body$Female$f_int_gon <- f_int_gon
  
  Body$Male$f_cell_gon <- f_cell_gon
  Body$Female$f_cell_gon <- f_cell_gon
  
  Body$Male$f_vas_hrt <- f_vas_hrt
  Body$Female$f_vas_hrt <- f_vas_hrt
  
  Body$Male$f_int_hrt <- f_int_hrt
  Body$Female$f_int_hrt <- f_int_hrt
  
  Body$Male$f_cell_hrt <- f_cell_hrt
  Body$Female$f_cell_hrt <- f_cell_hrt
  
  Body$Male$f_vas_mus <- f_vas_mus
  Body$Female$f_vas_mus <- f_vas_mus
  
  Body$Male$f_int_mus <- f_int_mus
  Body$Female$f_int_mus <- f_int_mus
  
  Body$Male$f_cell_mus <- f_cell_mus
  Body$Female$f_cell_mus <- f_cell_mus
  
  Body$Male$f_vas_skin <- f_vas_skin
  Body$Female$f_vas_skin <- f_vas_skin
  
  Body$Male$f_int_skin <- f_int_skin
  Body$Female$f_int_skin <- f_int_skin
  
  Body$Male$f_cell_skin <- f_cell_skin
  Body$Female$f_cell_skin <- f_cell_skin
  
  Body$Male$f_vas_thy <- f_vas_thy
  Body$Female$f_vas_thy <- f_vas_thy
  
  Body$Male$f_int_thy <- f_int_thy
  Body$Female$f_int_thy <- f_int_thy
  
  Body$Male$f_cell_thy <- f_cell_thy
  Body$Female$f_cell_thy <- f_cell_thy
  
  Body$Male$f_vas_bre <- f_vas_bre
  Body$Female$f_vas_bre <- f_vas_bre
  
  Body$Male$f_int_bre <- f_int_bre
  Body$Female$f_int_bre <- f_int_bre
  
  Body$Male$f_cell_bre <- f_cell_bre
  Body$Female$f_cell_bre <- f_cell_bre
  
  Body$Male$f_vas_lung <- f_vas_lung
  Body$Female$f_vas_lung <- f_vas_lung
  
  Body$Male$f_int_lung <- f_int_lung
  Body$Female$f_int_lung <- f_int_lung
  
  Body$Male$f_cell_lung <- f_cell_lung
  Body$Female$f_cell_lung <- f_cell_lung
  
  #------------------------------ Volumes (L) ---------------------------------#
  
  # Arterial Blood
  Body$Male$V_art <- 0.691*(Body$Male$BW/70)
  Body$Female$V_art <- 0.691*(Body$Female$BW/70)
  
  # Venous Blood
  Body$Male$V_ven <- 0.691*(Body$Male$BW/70)
  Body$Female$V_ven <- 0.691*(Body$Female$BW/70)
  
  # GI Tract
  Body$Male$V_GI <- 1.737*(Body$Male$BW/70)
  Body$Female$V_GI <- 1.737*(Body$Female$BW/70)
  
  # Portal Vein
  Body$Male$V_pv <- 1.037*(Body$Male$BW/70)
  Body$Female$V_pv <- 1.037*(Body$Female$BW/70)
  
  # Liver
  Body$Male$V_liv <- 2.357*(Body$Male$BW/70)
  Body$Female$V_liv <- 2.357*(Body$Female$BW/70)
  
  # Pancreas: https://doi.org/10.1016/j.yrtph.2013.10.005
  Body$Male$V_pan <- 0.00148*Body$Male$BW
  Body$Female$V_pan <- 0.00148*Body$Female$BW
  
  # Spleen: https://doi.org/10.1016/j.yrtph.2010.01.005
  Body$Male$V_spl <- 0.0021*Body$Male$BW
  Body$Female$V_spl <- 0.0022*Body$Female$BW
  
  # Thyroid: https://doi.org/10.1016/j.yrtph.2010.01.005
  Body$Male$V_thr <- 0.000274*Body$Male$BW
  Body$Female$V_thr <- 0.0002833*Body$Female$BW
  
  # Kidneys
  Body$Male$V_kid <- 0.438*(Body$Male$BW/70)
  Body$Female$V_kid <- 0.438*(Body$Female$BW/70)
  
  # Adipose
  Body$Male$V_adi <- 14.360*(Body$Male$BW/70)
  Body$Female$V_adi <- 14.868*(Body$Female$BW/70)
  
  # Bones
  Body$Male$V_bone <- 11.818*(Body$Male$BW/70)
  Body$Female$V_bone <- 11.818*(Body$Female$BW/70)
  
  # Brain
  Body$Male$V_brn <- 1.508*(Body$Male$BW/70)
  Body$Female$V_brn <- 1.508*(Body$Female$BW/70)
  
  # Gonads
  Body$Male$V_gon <- 0.040*(Body$Male$BW/70)
  Body$Female$V_gon <- 0.040*(Body$Female$BW/70)
  
  # Heart
  Body$Male$V_hrt <- 0.417*(Body$Male$BW/70)
  Body$Female$V_hrt <- 0.417*(Body$Female$BW/70)
  
  # Muscle
  Body$Male$V_mus <- 32.338*(Body$Male$BW/70)
  Body$Female$V_mus <- 32.338*(Body$Female$BW/70)
  
  # Skin
  Body$Male$V_skin <- 0.600*(Body$Male$BW/70)
  Body$Female$V_skin <- 0.600*(Body$Female$BW/70)
  
  # Thymus
  Body$Male$V_thy <- V_thymus(Gender = 1, Body = Body)
  Body$Female$V_thy <- V_thymus(Gender = 0, Body = Body)
  
  # Breast
  Body$Male$V_bre <- Body$Male$BW*0.000342/(1 + exp(-1.42*Body$Male$age_y + 20.1))
  Body$Female$V_bre <- Body$Female$BW*0.008330/(1 + exp(-1.92*Body$Female$age_y + 28.6))
  
  # Lungs
  Body$Male$V_lung <- 1.294*(Body$Male$BW/70)
  Body$Female$V_lung <- 1.294*(Body$Female$BW/70)
  
  # filtrate volume (GFR): http://dx.doi.org/10.1016/j.taap.2017.07.001
  Body$Male$V_GFR <- 0.0004*Body$Male$BW
  Body$Female$V_GFR <- 0.0004*Body$Female$BW
  
  
  #------------------------ Partial Volume fractions (L) ----------------------#
  
  # Arterial Blood
  Body$Male$V_rbc_art <- Body$Male$V_art*Body$Male$HCT
  Body$Male$V_pls_art <- Body$Male$V_art*(1-Body$Male$HCT)
  
  Body$Female$V_rbc_art <- Body$Female$V_art*Body$Female$HCT
  Body$Female$V_pls_art <- Body$Female$V_art*(1-Body$Female$HCT)
  
  # GI Tract
  Body$Male$V_rbc_GI <- f_vas_GI*Body$Male$V_GI*Body$Male$HCT
  Body$Male$V_int_GI <- Body$Male$V_GI*(f_int_GI + f_vas_GI*(1-Body$Male$HCT))
  Body$Male$V_cell_GI <- f_cell_GI*Body$Male$V_GI
  
  Body$Female$V_rbc_GI <- f_vas_GI*Body$Female$V_GI*Body$Female$HCT
  Body$Female$V_int_GI <- Body$Female$V_GI*(f_int_GI + f_vas_GI*(1-Body$Female$HCT))
  Body$Female$V_cell_GI <- f_cell_GI*Body$Female$V_GI
  
  # Portal Vein
  Body$Male$V_rbc_pv <- Body$Male$V_pv*Body$Male$HCT
  Body$Male$V_pls_pv <- Body$Male$V_pv*(1-Body$Male$HCT) 
  
  Body$Female$V_rbc_pv <- Body$Female$V_pv*Body$Female$HCT
  Body$Female$V_pls_pv <- Body$Female$V_pv*(1-Body$Female$HCT) 
  
  # Liver
  Body$Male$V_rbc_liv <- f_vas_liv*Body$Male$V_liv*Body$Male$HCT
  Body$Male$V_int_liv <- Body$Male$V_liv*(f_int_liv + f_vas_liv*(1-Body$Male$HCT))  
  Body$Male$V_cell_liv <- f_cell_liv*Body$Male$V_liv 
  
  Body$Female$V_rbc_liv <- f_vas_liv*Body$Female$V_liv*Body$Female$HCT
  Body$Female$V_int_liv <- Body$Female$V_liv*(f_int_liv + f_vas_liv*(1-Body$Female$HCT))  
  Body$Female$V_cell_liv <- f_cell_liv*Body$Female$V_liv 
  
  # Pancreas
  Body$Male$V_rbc_pan <- f_vas_pan*Body$Male$V_pan*Body$Male$HCT
  Body$Male$V_int_pan <- Body$Male$V_pan*(f_int_pan + f_vas_pan*(1-Body$Male$HCT))
  Body$Male$V_cell_pan <- f_cell_pan*Body$Male$V_pan 
  
  Body$Female$V_rbc_pan <- f_vas_pan*Body$Female$V_pan*Body$Female$HCT
  Body$Female$V_int_pan <- Body$Female$V_pan*(f_int_pan + f_vas_pan*(1-Body$Female$HCT))
  Body$Female$V_cell_pan <- f_cell_pan*Body$Female$V_pan 
  
  # Spleen
  Body$Male$V_rbc_spl <- f_vas_spl*Body$Male$V_spl*Body$Male$HCT
  Body$Male$V_int_spl <- Body$Male$V_spl*(f_int_spl + f_vas_spl*(1-Body$Male$HCT))  
  Body$Male$V_cell_spl <- f_cell_spl*Body$Male$V_spl 
  
  Body$Female$V_rbc_spl <- f_vas_spl*Body$Female$V_spl*Body$Female$HCT
  Body$Female$V_int_spl <- Body$Female$V_spl*(f_int_spl + f_vas_spl*(1-Body$Female$HCT))  
  Body$Female$V_cell_spl <- f_cell_spl*Body$Female$V_spl 
  
  # Thyroid
  Body$Male$V_rbc_thr <- f_vas_thr*Body$Male$V_thr*Body$Male$HCT
  Body$Male$V_int_thr <- Body$Male$V_thr*(f_int_thr + f_vas_thr*(1-Body$Male$HCT))  
  Body$Male$V_cell_thr <- f_cell_thr*Body$Male$V_thr
  
  Body$Female$V_rbc_thr <- f_vas_thr*Body$Female$V_thr*Body$Female$HCT
  Body$Female$V_int_thr <- Body$Female$V_thr*(f_int_thr + f_vas_thr*(1-Body$Female$HCT))  
  Body$Female$V_cell_thr <- f_cell_thr*Body$Female$V_thr 
  
  # Kidneys
  Body$Male$V_rbc_kid <- f_vas_kid*Body$Male$V_kid*Body$Male$HCT
  Body$Male$V_int_kid <- Body$Male$V_kid*(f_int_kid + f_vas_kid*(1-Body$Male$HCT))
  Body$Male$V_cell_kid <- f_cell_kid*Body$Male$V_kid 
  
  Body$Female$V_rbc_kid <- f_vas_kid*Body$Female$V_kid*Body$Female$HCT
  Body$Female$V_int_kid <- Body$Female$V_kid*(f_int_kid + f_vas_kid*(1-Body$Female$HCT))
  Body$Female$V_cell_kid <- f_cell_kid*Body$Female$V_kid 
  
  # Adipose tissue
  Body$Male$V_rbc_adi <- f_vas_adi*Body$Male$V_adi*Body$Male$HCT
  Body$Male$V_int_adi <- Body$Male$V_adi*(f_int_adi + f_vas_adi*(1-Body$Male$HCT))
  Body$Male$V_cell_adi <- f_cell_adi*Body$Male$V_adi 
  
  Body$Female$V_rbc_adi <- f_vas_adi*Body$Female$V_adi*Body$Female$HCT
  Body$Female$V_int_adi <- Body$Female$V_adi*(f_int_adi + f_vas_adi*(1-Body$Female$HCT))
  Body$Female$V_cell_adi <- f_cell_adi*Body$Female$V_adi 
  
  # Bones 
  Body$Male$V_rbc_bone <- f_vas_bone*Body$Male$V_bone*Body$Male$HCT 
  Body$Male$V_int_bone <- Body$Male$V_bone*(f_int_bone + f_vas_bone*(1-Body$Male$HCT))  
  Body$Male$V_cell_bone <- f_cell_bone*Body$Male$V_bone 
  
  Body$Female$V_rbc_bone <- f_vas_bone*Body$Female$V_bone*Body$Female$HCT 
  Body$Female$V_int_bone <- Body$Female$V_bone*(f_int_bone + f_vas_bone*(1-Body$Female$HCT))  
  Body$Female$V_cell_bone <- f_cell_bone*Body$Female$V_bone 
  
  # Brain
  Body$Male$V_rbc_brn <- f_vas_brn*Body$Male$V_brn*Body$Male$HCT
  Body$Male$V_int_brn <- Body$Male$V_brn*(f_int_brn + f_vas_brn*(1-Body$Male$HCT))
  Body$Male$V_cell_brn <- f_cell_brn*Body$Male$V_brn 
  
  Body$Female$V_rbc_brn <- f_vas_brn*Body$Female$V_brn*Body$Female$HCT
  Body$Female$V_int_brn <- Body$Female$V_brn*(f_int_brn + f_vas_brn*(1-Body$Female$HCT))
  Body$Female$V_cell_brn <- f_cell_brn*Body$Female$V_brn 
  
  # Gonads
  Body$Male$V_rbc_gon <- f_vas_gon*Body$Male$V_gon*Body$Male$HCT
  Body$Male$V_int_gon <- Body$Male$V_gon*(f_int_gon + f_vas_gon*(1-Body$Male$HCT))
  Body$Male$V_cell_gon <- f_cell_gon*Body$Male$V_gon 
  
  Body$Female$V_rbc_gon <- f_vas_gon*Body$Female$V_gon*Body$Female$HCT
  Body$Female$V_int_gon <- Body$Female$V_gon*(f_int_gon + f_vas_gon*(1-Body$Female$HCT))
  Body$Female$V_cell_gon <- f_cell_gon*Body$Female$V_gon 
  
  # Heart
  Body$Male$V_rbc_hrt <- f_vas_hrt*Body$Male$V_hrt*Body$Male$HCT
  Body$Male$V_int_hrt <- Body$Male$V_hrt*(f_int_hrt + f_vas_hrt*(1-Body$Male$HCT))  
  Body$Male$V_cell_hrt <- f_cell_hrt*Body$Male$V_hrt
  
  Body$Female$V_rbc_hrt <- f_vas_hrt*Body$Female$V_hrt*Body$Female$HCT
  Body$Female$V_int_hrt <- Body$Female$V_hrt*(f_int_hrt + f_vas_hrt*(1-Body$Female$HCT))  
  Body$Female$V_cell_hrt <- f_cell_hrt*Body$Female$V_hrt
  
  # Muscles
  Body$Male$V_rbc_mus <- f_vas_mus*Body$Male$V_mus*Body$Male$HCT
  Body$Male$V_int_mus <- Body$Male$V_mus*(f_int_mus + f_vas_mus*(1-Body$Male$HCT))  
  Body$Male$V_cell_mus <- f_cell_mus*Body$Male$V_mus 
  
  Body$Female$V_rbc_mus <- f_vas_mus*Body$Female$V_mus*Body$Female$HCT
  Body$Female$V_int_mus <- Body$Female$V_mus*(f_int_mus + f_vas_mus*(1-Body$Female$HCT))  
  Body$Female$V_cell_mus <- f_cell_mus*Body$Female$V_mus 
  
  # Skin
  Body$Male$V_rbc_skin <- f_vas_skin*Body$Male$V_skin*Body$Male$HCT
  Body$Male$V_int_skin <- Body$Male$V_skin*(f_int_skin + f_vas_skin*(1-Body$Male$HCT))  
  Body$Male$V_cell_skin <- f_cell_skin*Body$Male$V_skin
  
  Body$Female$V_rbc_skin <- f_vas_skin*Body$Female$V_skin*Body$Female$HCT
  Body$Female$V_int_skin <- Body$Female$V_skin*(f_int_skin + f_vas_skin*(1-Body$Female$HCT))  
  Body$Female$V_cell_skin <- f_cell_skin*Body$Female$V_skin  
  
  # Thymus
  Body$Male$V_rbc_thy <- f_vas_thy*Body$Male$V_thy*Body$Male$HCT
  Body$Male$V_int_thy <- Body$Male$V_thy*(f_int_thy + f_vas_thy*(1-Body$Male$HCT))  
  Body$Male$V_cell_thy <- f_cell_thy*Body$Male$V_thy
  
  Body$Female$V_rbc_thy <- f_vas_thy*Body$Female$V_thy*Body$Female$HCT
  Body$Female$V_int_thy <- Body$Female$V_thy*(f_int_thy + f_vas_thy*(1-Body$Female$HCT))  
  Body$Female$V_cell_thy <- f_cell_thy*Body$Female$V_thy
  
  # Breast
  Body$Male$V_rbc_bre <- f_vas_bre*Body$Male$V_bre*Body$Male$HCT
  Body$Male$V_int_bre <- Body$Male$V_bre*(f_int_bre + f_vas_bre*(1-Body$Male$HCT))  
  Body$Male$V_cell_bre <- f_cell_bre*Body$Male$V_bre
  
  Body$Female$V_rbc_bre <- f_vas_bre*Body$Female$V_bre*Body$Female$HCT
  Body$Female$V_int_bre <- Body$Female$V_bre*(f_int_bre + f_vas_bre*(1-Body$Female$HCT))  
  Body$Female$V_cell_bre <- f_cell_bre*Body$Female$V_bre
  
  # Lungs
  Body$Male$V_rbc_lung <- f_vas_lung*Body$Male$V_lung*Body$Male$HCT
  Body$Male$V_int_lung <- Body$Male$V_lung*(f_int_lung + f_vas_lung*(1-Body$Male$HCT))
  Body$Male$V_cell_lung <- f_cell_lung*Body$Male$V_lung
  
  Body$Female$V_rbc_lung <- f_vas_lung*Body$Female$V_lung*Body$Female$HCT
  Body$Female$V_int_lung <- Body$Female$V_lung*(f_int_lung + f_vas_lung*(1-Body$Female$HCT))
  Body$Female$V_cell_lung <- f_cell_lung*Body$Female$V_lung
  
  # Venous blood
  Body$Male$V_rbc_ven <- Body$Male$V_ven*Body$Male$HCT
  Body$Male$V_pls_ven <- Body$Male$V_ven*(1-Body$Male$HCT)
  
  Body$Female$V_rbc_ven <- Body$Female$V_ven*Body$Female$HCT
  Body$Female$V_pls_ven <- Body$Female$V_ven*(1-Body$Female$HCT)
  
  suppressWarnings(remove(OrganFractions, f_vas_GI, f_int_GI, f_cell_GI, f_vas_liv, f_int_liv, f_cell_liv, f_vas_pan, f_int_pan, f_cell_pan, f_vas_spl, f_int_spl, f_cell_spl, f_vas_thr, f_int_thr, f_cell_thr, f_vas_kid, f_int_kid, f_cell_kid, f_vas_adi, f_int_adi, f_cell_adi, f_vas_bone, f_int_bone, f_cell_bone, f_vas_brn, f_int_brn, f_cell_brn, f_vas_gon, f_int_gon, f_cell_gon, f_vas_hrt, f_int_hrt, f_cell_hrt, f_vas_mus, f_int_mus, f_cell_mus, f_vas_skin, f_int_skin, f_cell_skin, f_vas_thy, f_int_thy, f_cell_thy, f_vas_bre, f_int_bre, f_cell_bre, f_vas_lung, f_int_lung, f_cell_lung))
  return(Body)
}


#------------------------------------------------------------------------------#
# Function το Generate physiological data, body weight and height based on French population
generate_body_data <- function(Gender, path_to_folder = path_to_folder) {
  
  if (file.exists(file.path(path_to_folder, paste0("Body_", Gender, ".rds")))) {
    Body <- readRDS(file.path(path_to_folder, paste0("Body_", Gender, ".rds")))
    return(Body)
  }
  
  # introduce empty list to store results
  Body <- list(Male = tibble::tibble(age_y = c(1:700800)/365/24, age_m = c(1:700800)/24/(29200/960), age_d = c(1:700800)/24, age_h = c(1:700800)),
               Female = tibble::tibble(age_y = c(1:700800)/365/24, age_m = c(1:700800)/24/(29200/960), age_d = c(1:700800)/24, age_h = c(1:700800)))
  Body <- compute_body(Body, path_to_folder)
  
  #------------------------- Export -------------------------------------------#
  
  # keep only the round values of the Age
  Body$Male <- Body$Male[which(Body$Male$age_y %in% seq(0, 100, 1)), ]
  Body$Female <- Body$Female[which(Body$Female$age_y %in% seq(0, 100, 1)), ]
  
  saveRDS(Body$Male, file.path(path_to_folder, "Body_1.rds"))
  saveRDS(Body$Female, file.path(path_to_folder, "Body_2.rds"))
  
  if (Gender == 1) {
    Body <- Body$Male
  } else {
    Body <- Body$Female
  }
  return(Body)
}


#------------------------------------------------------------------------------#
# single-row physiology lookup on top of compute_body()
compute_physiology_row <- function(age, gender, path_to_folder, bw = NULL) {
  h <- as.integer(age * 8760)

  Body <- list(Male = tibble::tibble(age_y = h/365/24, age_m = h/24/(29200/960), age_d = h/24, age_h = h),
               Female = tibble::tibble(age_y = h/365/24, age_m = h/24/(29200/960), age_d = h/24, age_h = h))
  Body <- compute_body(Body, path_to_folder, bw = bw)

  if (gender == 1) {
    Body <- Body$Male
  } else {
    Body <- Body$Female
  }
  return(Body)
}


#------------------------------------------------------------------------------#
# append S_rbc_*/S_cell_* = k_SA * V_rbc_*/V_cell_*; k_SA literal per pfoa/calibration/assemble_base_params_pfoa.R:152
add_surface_areas <- function(row, k_SA = 950000) {
  row$S_rbc_GI    <- k_SA * row$V_rbc_GI
  row$S_rbc_pv    <- k_SA * row$V_rbc_pv
  row$S_rbc_liv   <- k_SA * row$V_rbc_liv
  row$S_rbc_pan   <- k_SA * row$V_rbc_pan
  row$S_rbc_spl   <- k_SA * row$V_rbc_spl
  row$S_rbc_thr   <- k_SA * row$V_rbc_thr
  row$S_rbc_kid   <- k_SA * row$V_rbc_kid
  row$S_rbc_adi   <- k_SA * row$V_rbc_adi
  row$S_rbc_bone  <- k_SA * row$V_rbc_bone
  row$S_rbc_brn   <- k_SA * row$V_rbc_brn
  row$S_rbc_gon   <- k_SA * row$V_rbc_gon
  row$S_rbc_hrt   <- k_SA * row$V_rbc_hrt
  row$S_rbc_mus   <- k_SA * row$V_rbc_mus
  row$S_rbc_skin  <- k_SA * row$V_rbc_skin
  row$S_rbc_thy   <- k_SA * row$V_rbc_thy
  row$S_rbc_bre   <- k_SA * row$V_rbc_bre
  row$S_rbc_lung  <- k_SA * row$V_rbc_lung
  row$S_rbc_art   <- k_SA * row$V_rbc_art
  row$S_rbc_ven   <- k_SA * row$V_rbc_ven
  row$S_cell_GI   <- k_SA * row$V_cell_GI
  row$S_cell_liv  <- k_SA * row$V_cell_liv
  row$S_cell_pan  <- k_SA * row$V_cell_pan
  row$S_cell_spl  <- k_SA * row$V_cell_spl
  row$S_cell_thr  <- k_SA * row$V_cell_thr
  row$S_cell_kid  <- k_SA * row$V_cell_kid
  row$S_cell_adi  <- k_SA * row$V_cell_adi
  row$S_cell_bone <- k_SA * row$V_cell_bone
  row$S_cell_brn  <- k_SA * row$V_cell_brn
  row$S_cell_gon  <- k_SA * row$V_cell_gon
  row$S_cell_hrt  <- k_SA * row$V_cell_hrt
  row$S_cell_mus  <- k_SA * row$V_cell_mus
  row$S_cell_skin <- k_SA * row$V_cell_skin
  row$S_cell_thy  <- k_SA * row$V_cell_thy
  row$S_cell_bre  <- k_SA * row$V_cell_bre
  row$S_cell_lung <- k_SA * row$V_cell_lung
  return(row)
}


#------------------------------------------------------------------------------#
# function to perform mass balance check of the PBPK model
mass_balance_residual <- function(PBPK_equations, ini_conds, parameter_specification, params, initial_total = 1) {
  
  # Bolus dose into stomach at t = 0
  events <- data.frame(var = "m_stomach", time = 0, value = initial_total, method = "add")
  
  # Simulation time grid
  simulation_time <- seq(0, 24, by = 1)
  
  # Run the model
  out <- ode(y = ini_conds, times = simulation_time, func = PBPK_equations, parms = parameter_specification(params = params), method = "lsoda", events = list(data = events))
  out <- tibble::as_tibble(out)
  
  # Total mass in ALL compartments
  total_mass <- rowSums(out[, grep("^m_", colnames(out), value = TRUE)])
  
  # Mass-balance residual = total_mass - initial_total
  residual <- total_mass - initial_total
  
  # return the mass-balance check
  return(tibble::tibble(time = out$time, total_mass = total_mass, residual = residual))
}


#------------------------------------------------------------------------------#
# function to convert to MCSim model
deSolve2MCSim <- function(path_to_model, ini_conds) {
  
  # path_to_model <- paste0(path_to_INTEGRA, "R_Scripts/PBPK/Models/", model, ".R")
  
  # define path to export
  path_to_export <- stringr::str_replace_all(stringr::fixed(path_to_model), stringr::fixed(".R"), stringr::fixed(".model"))
  path_to_export <- stringr::str_replace_all(stringr::fixed(path_to_export), stringr::fixed("/Models/"), stringr::fixed("/MCSim/"))
  
  # import the model as text
  txt <- readr::read_file(path_to_model)
  
  # define the stages
  states <- paste0(names(ini_conds), collapse = ", ")
  states <- paste0("States = {", states, "};\n\n")
  
  # define outputs
  outputs <- txt
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed("\n"))
  outputs <- unlist(outputs)
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed("\r"))
  outputs <- unlist(outputs)
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed(" "))
  outputs <- unlist(outputs)
  outputs <- outputs[outputs != ""]
  outputs <- outputs[!grepl("\\\"", outputs, fixed = TRUE)]
  outputs <- outputs[!grepl('"', outputs, fixed = TRUE)]
  outputs <- outputs[nchar(outputs) > 2]
  outputs <- stringr::str_remove_all(outputs, ",")
  outputs <- stringr::str_remove_all(outputs, stringr::fixed(")"))
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed("/"))
  outputs <- unlist(outputs)
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed("*"))
  outputs <- unlist(outputs)
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed("+"))
  outputs <- unlist(outputs)
  outputs <- stringr::str_split(stringr::fixed(outputs), stringr::fixed("-"))
  outputs <- unlist(outputs)
  outputs <- outputs[startsWith(outputs, "C_")]
  outputs <- unique(outputs)
  outputs <- paste0(outputs, collapse = ", ")
  # outputs <- paste0(paste0(names(ini_conds), collapse = ", "), ", ", outputs)
  outputs <- paste0("Outputs = {", outputs, "};\n\n")
  
  # define inputs
  inputs <- "Inputs = {};\n\n"
  
  # initialization of the model
  initialize <- ini_conds
  initialize <- names(initialize)
  initialize <- paste0(initialize, " = 0.0;\n")
  initialize <- paste0(initialize, collapse = "")
  initialize <- paste0("Initialize {", initialize, "}\n\n\n")
  
  #-------------------------- Dynamics ----------------------------------------#
  
  # define concentrations
  concentrations <- txt
  concentrations <- stringr::str_split(stringr::fixed(concentrations), stringr::fixed("\n"))
  concentrations <- unlist(concentrations)
  concentrations <- stringr::str_split(stringr::fixed(concentrations), stringr::fixed("\r"))
  concentrations <- unlist(concentrations)
  concentrations <- concentrations[which(stringr::str_detect(stringr::fixed(concentrations), "Define Concentrations")):which(stringr::str_detect(stringr::fixed(concentrations), "# end of concentrations definition"))]
  concentrations <- concentrations[concentrations != ""]
  concentrations <- stringr::str_trim(concentrations)
  concentrations <- concentrations[!startsWith(concentrations, "#")]
  concentrations <- concentrations[concentrations != ""]
  concentrations <- stringr::str_replace_all(stringr::fixed(concentrations), stringr::fixed("<-"), stringr::fixed("="))
  concentrations <- paste0(concentrations, ";\n")
  concentrations <- paste0(concentrations, collapse = "")
  concentrations <- paste0(concentrations, "\n")
  
  # get all the extra equations that are not differential equations or concentrations
  extraEq <- txt
  extraEq <- stringr::str_split(stringr::fixed(extraEq), stringr::fixed("\n"))
  extraEq <- unlist(extraEq)
  extraEq <- stringr::str_split(stringr::fixed(extraEq), stringr::fixed("\r"))
  extraEq <- unlist(extraEq)
  extraEq <- stringr::str_trim(extraEq)
  extraEq <- extraEq[1:which(stringr::str_detect(stringr::fixed(extraEq), "list of elements to be returned"))]
  extraEq <- extraEq[extraEq != ""]
  extraEq <- extraEq[!startsWith(extraEq, "#")]
  extraEq <- extraEq[!startsWith(extraEq, "C_")]
  extraEq <- extraEq[!startsWith(extraEq, "dxdt_")]
  extraEq <- extraEq[extraEq != "PBPK_equations <- function(time, y, parms) {"]
  extraEq <- extraEq[extraEq != "with(as.list(c(parms, y)), {"]
  extraEq <- stringr::str_replace_all(stringr::fixed(extraEq), stringr::fixed("<-"), stringr::fixed("="))
  extraEq <- paste0(extraEq, ";\n")
  extraEq <- paste0(extraEq, collapse = "")
  extraEq <- paste0(extraEq, "\n")
  
  # define differential equations
  equations <- txt
  equations <- stringr::str_split(stringr::fixed(equations), stringr::fixed("\n"))
  equations <- unlist(equations)
  equations <- stringr::str_split(stringr::fixed(equations), stringr::fixed("\r"))
  equations <- unlist(equations)
  equations <- equations[which(stringr::str_detect(stringr::fixed(equations), "PBPK Mass Balance Equations")):which(stringr::str_detect(stringr::fixed(equations), "# end of PBPK equations"))]
  equations <- equations[equations != ""]
  equations <- stringr::str_trim(equations)
  equations <- equations[!startsWith(equations, "#")]
  equations <- equations[equations != ""]
  equations <- equations[startsWith(equations, "dxdt_")]
  equations <- stringr::str_replace_all(stringr::fixed(equations), stringr::fixed("dxdt"), stringr::fixed("dt(m"))
  equations <- stringr::str_replace_all(stringr::fixed(equations), stringr::fixed(" <-"), stringr::fixed(") ="))
  equations <- paste0(equations, ";\n")
  equations <- paste0(equations, collapse = "")
  
  # define dynamics
  dynamics <- paste0("Dynamics {\n", concentrations, extraEq, equations, "}\n\nEnd.")
  
  # integrate within the .model file  
  mcsim_text <- paste0(states, outputs, inputs, initialize, dynamics)
  
  # export the .model file for MCSim
  writeLines(mcsim_text, path_to_export)
  return(path_to_export)
}


#------------------------------------------------------------------------------#
# function to add to MCSim model parameters
add_parameters2MCSim <- function(mod_name, parameter_specification, params) {
  
  # import the model as text
  txt <- readr::read_file(mod_name)
  
  # define parameters needed for the simulation
  parameters <- parameter_specification(params)
  # parameters <- parameters[!duplicated(parameters)]
  parameters <- paste0(names(parameters), " = ", unname(parameters), ";\n")
  parameters <- paste0(parameters, collapse = "")
  parameters <- paste0("# Parameters \n", parameters, "\n\n")
  
  # integrate parameters within the model
  txt <- paste0(parameters, txt)

  # # define the path to export
  # path_to_export <- mod_name
  # path_to_export <- stringr::str_split(stringr::fixed(path_to_export), stringr::fixed("/"))
  # path_to_export <- unlist(path_to_export)
  # path_to_export <- path_to_export[length(path_to_export)]
  # path_to_export <- stringr::str_replace_all(stringr::fixed(path_to_export), ".model", paste0(Sys.time(), ".model"))
  # path_to_export <- stringr::str_replace_all(stringr::fixed(path_to_export), stringr::fixed(":"), ",")
  # 
  # export the .model file for MCSim
  # writeLines(txt, path_to_export)
  # return(path_to_export)
  return(txt)
}