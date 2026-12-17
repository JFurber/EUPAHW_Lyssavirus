# Install deSolve if you haven't already: install.packages("deSolve")
library(deSolve)
library(ggplot2)

# Simulation output is 1 per day for 50 years

# 1. Define the ODE system
bat_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    N <- (M_S + M_E + M_I + M_R)
    
    day_of_year <- (t %% 1) * 365
    # --- Rate Calculations (Converting probabilities to continuous rates) ---
    # Mortality rates: mu = -ln(survival_probability)
    m_P  <- -log(0.94)  # Pup mortality
    m_J  <- -log(0.53)  # Juvenile mortality (survivorship between independence and end of first hibernation (approx 200 days)) - 0.53  = prob(alive AND present AND detected at t = 1 )
    m_I  <- -log(0.91)  # Immature mortality
    m_M <- -log(0.83)  # Mature Adult mortality
    m_hat <- 0.15 # disease death rate
    
    # Birth rate: Fecundity * (1 + Twinning). Births occur in June
    K <- 100 # 41.2 # mean carrying capacity of adult females in roost
    L_June <- 30/365 # days in June
    birth_flag <- ifelse(day_of_year >= 152 & day_of_year <= 181, 1, 0)
    F_0 <- 0.93*(1+0.02)  # baseline annual fecundity per adult female
    
    # xi_0 <- F_0 * 1 /L_June
    
    dens_factor <- pmax(0, 1- N/K)
    
    # xi<- xi_0 * dens_factor
    
    # if (day_of_year >= 152 && day_of_year < 181) {
    #   births <- F_0 * dens_factor * (M_S + M_E) * (1 / L_June)
    # } else {
    #   births <- 0
    # }
    
    births <- F_0 * dens_factor * (M_S + M_E +M_I + M_R) # ifelse(day_of_year >= 152 & day_of_year < 181,
                    # F_0 * dens_factor * (M_S + M_E +M_I + M_R) / L_June,
                     #0)

    # Maturation/Transition rates
    # Stage durations (correct)
    theta_P <- 1 / (30/365) # 365/30 #12      # pup -> juvenile (1 month)
    theta_J <- 1       # juvenile stage duration = 1 year
    theta_I <- 1       # non-breeder duration = 1 year
    
    # Split proportions based on Table 1
    # theta_J_M <- 0.12 * theta_J   # 12% become breeders
    # theta_J_I <- 0.88 * theta_J   # 88% become nonbreeders
    # theta_I_M <- 0.24 * theta_I   # 24% become breeders
    # theta_I_S <- 0.76 * theta_I   # stay nonbreeders (doesn't create new compartment)
    
    # Contact Rates
    season_flag <- ifelse(day_of_year >= 91 & day_of_year <= 273, 1, 0)
    
    
    c_m <- 2.5 * 12 * season_flag # maternity (m) roost - 2.5 per month
    c_s <- 0.25 * 12 * season_flag # satellite (s) roost - 0.25 per month
    c_n <- 0.05 * 12 * season_flag # neighbouring (n) roost - 0.05 per month
    
    # Disease statistics
    lambda <-0 # 0.75 # transmission probability
    beta_M <- lambda * c_m
    beta_I <- lambda * (0.68 * c_m + 0.32 * c_s) # 68% non breeders stay in maternity roost
    beta_J <- lambda * (c_m + c_s + c_n)
    # 
    # beta_M <- 0
    # beta_I <- 0
    # beta_J <- 0
    
    sigma     <- 1/ (30/365)   # Latency = 1 month
    sigma_hat  <- 1/ (30/365)  # infectious = 1 month
    sigma_tilde   <- 1/ (180/365)  # immunity = 6 months
    
    # Emigration of juveniles and immature adults
    # 50% of juveniles leave before hibernation (representing the male population)
    # Immature adults have a 0.02 probability per year of leaving the community 
    L_September <- 31/365
    September_flag <- ifelse(day_of_year >= 244 & day_of_year <= 274, 1, 0) #approx 1-30 Sept
    E_J <- -log(0.5)/L_September
    emig_J_day <- 0 #E_J * September_flag
    
    prob_imm <- -log(1-0.02)
    
    imm <- prob_imm * September_flag

    # --- The Differential Equations ---
    
    # Pup population: 
    # dP: Births from M minus maturation and death
    # dP <- (birth_flag * xi * (M_S + M_E)) - (theta_P + m_P) * P
    dP <- births - (theta_P + m_P) * P
    
    # Juvenile population:
    # dJ: Inflow from Pups minus maturation/branching and death
    # Note: Juveniles either go to M or I
    dJ_S <- (theta_P * P) - (theta_J + m_J) * J_S - beta_J * (J_I + I_I + M_I) * J_S + sigma_tilde * J_R - emig_J_day * J_S
    dJ_E <- beta_J * (J_I + I_I + M_I) * J_S - (theta_J + m_J + sigma) * J_E - emig_J_day * J_E
    dJ_I <- sigma * J_E - (theta_J + m_J + m_hat + sigma_hat) * J_I - emig_J_day * J_I
    dJ_R <- sigma_hat * J_I - (theta_J + m_J + sigma_tilde) * J_R  - emig_J_day * J_R
    
    # Immature Adult
    # dI: Inflow from Juveniles (slow track) minus maturation and death
    dI_S <- (0.88 * theta_J * J_S) - (theta_I + m_I) * I_S - beta_I * (J_I + I_I + M_I) * I_S + sigma_tilde * I_R #- imm * I_S
    dI_E <- beta_I * (J_I + I_I + M_I) * I_S + 0.88 * theta_J * J_E - (theta_I + m_I + sigma) * I_E #- imm * I_E
    dI_I <- sigma * I_E + 0.88 * theta_J * J_I - (theta_I + m_I + m_hat + sigma_hat) * I_I #- imm * I_I
    dI_R <- sigma_hat * I_I + 0.88 * theta_J * J_R - (theta_I + m_I + sigma_tilde) * I_R #- imm * I_R
    
    # Mature Adult population
    # dM: Inflow from J (fast) and I (delayed) minus death
    dM_S <- (0.12 * theta_J * J_S) + (0.24 * theta_I * I_S) - (m_M * M_S) - beta_M * (J_I + I_I + M_I) * M_S + sigma_tilde * M_R
    dM_E <- beta_M * (J_I + I_I + M_I) * M_S + 0.12 * theta_J * J_E + 0.24 * theta_I * I_E - (m_M + sigma) * M_E
    dM_I <- 0.12 * theta_J * J_I + 0.24 * theta_I * I_I + sigma * M_E - (m_M + m_hat + sigma_hat) * M_I
    dM_R <- 0.12 * theta_J * J_R + 0.24 * theta_I * I_R + sigma_hat * M_I - (m_M + sigma_tilde) * M_R
    
    
    return(list(c(dP, dJ_S, dJ_E, dJ_I, dJ_R, dI_S, dI_E, dI_I, dI_R, dM_S, dM_E, dM_I, dM_R)))
  })
}

# 2. Initial conditions (Starting with 100 mature adults)
# initial_state <- c(P = 0, J_S = 0, J_E = 0, J_I = 0, J_R = 0, I_S = 0, I_E = 0, I_I = 0, I_R = 0, M_S = 90, M_E = 10, M_I = 0, M_R = 0)
initial_state <- c(P = 0, 
                   J_S = 0, J_E = 0, J_I = 0, J_R = 0, 
                   I_S = 10, I_E = 0, I_I = 0, I_R = 0, 
                   M_S = 10, M_E = 1, M_I = 0, M_R = 0)

# 3. Time sequence (Simulate for 20 years)
times <- seq(0, 50, by = 1/365)

# 4. Run the solver
out <- as.data.frame(ode(y = initial_state, times = times, func = bat_model, parms = NULL))

# 5. Visualize the results
ggplot(out, aes(x = time)) +
  geom_line(aes(y = P, color = "Pups"), size = 1) +
  geom_line(aes(y = J_S, color = "Juveniles"), size = 1) +
  geom_line(aes(y = I_S, color = "Immatures"), size = 1) +
  geom_line(aes(y = M_S, color = "Mature Adults"), size = 1) +
  labs(title = "Serotine Bat Population Dynamics (Susecptible Only)",
       x = "Years", y = "Population Size", color = "Life Stage") +
  theme_minimal()


ggplot(out, aes(x = time)) +
  geom_line(aes(y = P, color = "Pups"), size = 1) +
  labs(title = "Serotine Bat Population Dynamics (Pups only Only)",
       x = "Years", y = "Population Size", color = "Life Stage") +
  theme_minimal()

ggplot(out, aes(x = time)) +
  geom_line(aes(y = J_S, color = "Susceptible"), size = 1) +
  geom_line(aes(y = J_E, color = "Exposed"), size = 1) +
  geom_line(aes(y = J_I, color = "Infectious"), size = 1) +
  geom_line(aes(y = J_R, color = "Immune"), size = 1) +
  labs(title = "Serotine Bat Population Dynamics (Juveniles Only)",
       x = "Years", y = "Population Size", color = "Life Stage") +
  theme_minimal()

ggplot(out, aes(x = time)) +
  geom_line(aes(y = I_S, color = "Susceptible"), size = 1) +
  geom_line(aes(y = I_E, color = "Exposed"), size = 1) +
  geom_line(aes(y = I_I, color = "Infectious"), size = 1) +
  geom_line(aes(y = I_R, color = "Immune"), size = 1) +
  labs(title = "Serotine Bat Population Dynamics (Immature Only)",
       x = "Years", y = "Population Size", color = "Life Stage") +
  theme_minimal()

ggplot(out, aes(x = time)) +
  geom_line(aes(y = M_S, color = "Susceptible"), size = 1) +
  geom_line(aes(y = M_E, color = "Exposed"), size = 1) +
  geom_line(aes(y = M_I, color = "Infectious"), size = 1) +
  geom_line(aes(y = M_R, color = "Immune"), size = 1) +
  labs(title = "Serotine Bat Population Dynamics (Mature Only)",
       x = "Years", y = "Population Size", color = "Life Stage") +
  theme_minimal()

