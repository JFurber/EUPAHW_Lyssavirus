## =====================================================================
##  Strain-structured SEIR model: closed moment system (EXPLICIT VERSION)
##  Every one of the 10 equations is written out in full.
##  No helper functions: each line maps onto one line of the LaTeX.
## =====================================================================

library(deSolve)
library(ggplot2)

## ---------------------------------------------------------------------
## 1. Rate functions and their derivatives (written out by hand)
##    Replace these with your own beta, tau, gamma, mu_d.
## ---------------------------------------------------------------------

# ## beta(nu) = 0.4 * (1 + 0.5 * nu / (1 + nu))
# beta    <- function(nu) 0.4 * (1 + 0.5 * nu / (1 + nu))
# dbeta   <- function(nu) 0.2 / (1 + nu)^2                 # beta'
# d2beta  <- function(nu) -0.4 / (1 + nu)^3                # beta''
# 
# ## tau(nu) = 1/5  (constant)
# tau     <- function(nu) 1 / 5
# dtau    <- function(nu) 0                                # tau'
# d2tau   <- function(nu) 0                                # tau''
# 
# ## gamma(nu) = 0.14 * (1 + 0.05 * nu)
# gam     <- function(nu) 0.14 * (1 + 0.05 * nu)
# dgam    <- function(nu) 0.14 * 0.05                      # gamma'
# d2gam   <- function(nu) 0                                # gamma''
# 
# ## mu_d(nu) = 0.01 * exp(-0.3 * nu)
# mud     <- function(nu) 0.01 * exp(-0.3 * nu)
# dmud    <- function(nu) -0.003 * exp(-0.3 * nu)          # mu_d'
# d2mud   <- function(nu) 0.0009 * exp(-0.3 * nu)          # mu_d''

## beta(nu) = 0.4 * (1 + 0.5 * nu / (1 + nu))
beta    <- function(nu) 0.0625  # (2.5 contacts/30 days) x 0.75
dbeta   <- function(nu) 0
d2beta  <- function(nu) 0

## tau(nu) = 1/5  (constant)
tau     <- function(nu) 1 / 30 # latent period ~1 month
dtau    <- function(nu) 0                                # tau'
d2tau   <- function(nu) 0                                # tau''

## gamma(nu) = 0.14 * (1 + 0.05 * nu)
gam     <- function(nu) 0.85 /30 # recovery
dgam    <- function(nu) 0
d2gam   <- function(nu) 0                                

## mu_d(nu) = 0.01 * exp(-0.3 * nu)
mud     <- function(nu) 0.15 /30 # disease death -> 15% of infections are fatal
dmud    <- function(nu) 0
d2mud   <- function(nu) 0

## ---------------------------------------------------------------------
## 2. The right-hand side: d/dt of the 10 state variables
## ---------------------------------------------------------------------

seir_rhs <- function(t, y, parms) {
  
  ## --- unpack the state ------------------------------------------------
  S      <- y[1]     # S(t)
  E_T    <- y[2]     # E_T(t)
  I_T    <- y[3]     # I_T(t)
  R_T    <- y[4]     # R_T(t)
  nuE    <- y[5]     # \overline{\nu}^E
  nuI    <- y[6]     # \overline{\nu}^I
  nuR    <- y[7]     # \overline{\nu}^R
  sigE2  <- y[8]     # \sigma_E^2
  sigI2  <- y[9]     # \sigma_I^2
  sigR2  <- y[10]    # \sigma_R^2
  
  ## --- unpack the parameters ---------------------------------------------
  alpha  <- parms$alpha   # birth rate alpha
  K      <- parms$K       # carrying capacity
  mu     <- parms$mu      # background mortality
  m      <- parms$m       # first moment of P   (this interval)
  v      <- parms$v       # second moment of P  (this interval, raw)
  
  ## --- total population ---------------------------------------------------
  N <- S + E_T + I_T + R_T
  
  ## --- differences between compartment means -----------------------------
  Delta_IE <- nuI - nuE   # \overline{\nu}^I - \overline{\nu}^E
  Delta_EI <- nuE - nuI   # \overline{\nu}^E - \overline{\nu}^I
  Delta_IR <- nuI - nuR   # \overline{\nu}^I - \overline{\nu}^R
  
  ## --- averaged rates (2nd-order Taylor about the mean) -------------------
  ## \overline{\tau}^E   = tau(nuE)  + (1/2) sigma_E^2 tau''(nuE)
  ## \overline{\gamma}^I = gamma(nuI) + (1/2) sigma_I^2 gamma''(nuI)
  ## \overline{\mu_d}^I  = mu_d(nuI)  + (1/2) sigma_I^2 mu_d''(nuI)
  tau_bar <- tau(nuE) + 0.5 * sigE2 * d2tau(nuE)
  gam_bar <- gam(nuI) + 0.5 * sigI2 * d2gam(nuI)
  mud_bar <- mud(nuI) + 0.5 * sigI2 * d2mud(nuI)
  
  ## --- effective transmission rate (eq:Lambda_closed) ---------------------
  ## Lambda_beta = beta + m beta' + (1/2)(sigma_I^2 + v) beta''   at nuI
  Lambda <- beta(nuI) +
    m * dbeta(nuI) +
    0.5 * (sigI2 + v) * d2beta(nuI)
  
  ## --- moments of newly infected strains, measured about nuI -------------
  ## M1 = m beta + (sigma_I^2 + v) beta' + (3/2) sigma_I^2 m beta''
  ## M2 = (sigma_I^2 + v) beta + 3 sigma_I^2 m beta'
  ##      + (1/2)(3 sigma_I^4 + 6 sigma_I^2 v) beta''
  M1 <- m * beta(nuI) +
    (sigI2 + v) * dbeta(nuI) +
    1.5 * sigI2 * m * d2beta(nuI)
  
  M2 <- (sigI2 + v) * beta(nuI) +
    3 * sigI2 * m * dbeta(nuI) +
    0.5 * (3 * sigI2^2 + 6 * sigI2 * v) * d2beta(nuI)
  
  ## =======================================================================
  ##  TOTALS  (eq:totals)
  ## =======================================================================
  
  ## dS/dt = alpha (1 - N/K) N - mu S - S I_T Lambda
  dS <- alpha * (1 - N / K) * N - mu * S - S * I_T * Lambda
  
  ## dE_T/dt = S I_T Lambda - (mu + \overline{\tau}^E) E_T
  dE_T <- S * I_T * Lambda - (mu + tau_bar) * E_T
  
  ## dI_T/dt = \overline{\tau}^E E_T - (\overline{\gamma}^I + \overline{\mu_d}^I + mu) I_T
  dI_T <- tau_bar * E_T - (gam_bar + mud_bar + mu) * I_T
  
  ## dR_T/dt = \overline{\gamma}^I I_T - mu R_T
  dR_T <- gam_bar * I_T - mu * R_T
  
  ## =======================================================================
  ##  MEANS
  ## =======================================================================
  
  ## d nuE/dt = (S I_T / E_T) [ M1 + Delta_IE Lambda ] - sigma_E^2 tau'(nuE)
  dnuE <- (S * I_T / E_T) * (M1 + Delta_IE * Lambda) -
    sigE2 * dtau(nuE)
  
  ## d nuI/dt = (E_T / I_T) [ sigma_E^2 tau'(nuE) + Delta_EI \overline{\tau}^E ]
  ##            - sigma_I^2 [ gamma'(nuI) + mu_d'(nuI) ]
  dnuI <- (E_T / I_T) * (sigE2 * dtau(nuE) + Delta_EI * tau_bar) -
    sigI2 * (dgam(nuI) + dmud(nuI))
  
  ## d nuR/dt = (I_T / R_T) [ sigma_I^2 gamma'(nuI) + Delta_IR \overline{\gamma}^I ]
  dnuR <- (I_T / R_T) * (sigI2 * dgam(nuI) + Delta_IR * gam_bar)
  
  ## =======================================================================
  ##  VARIANCES
  ## =======================================================================
  
  ## d sigma_E^2/dt = (S I_T / E_T) [ M2 + 2 Delta_IE M1 + Delta_IE^2 Lambda
  ##                                  - sigma_E^2 Lambda ]
  ##                  - sigma_E^4 tau''(nuE)
  dsigE2 <- (S * I_T / E_T) * (M2 +
                                 2 * Delta_IE * M1 +
                                 Delta_IE^2 * Lambda -
                                 sigE2 * Lambda) -
    sigE2^2 * d2tau(nuE)
  
  ## d sigma_I^2/dt = (E_T / I_T) [ sigma_E^2 tau(nuE) + (3/2) sigma_E^4 tau''(nuE)
  ##                                + 2 Delta_EI sigma_E^2 tau'(nuE)
  ##                                + Delta_EI^2 \overline{\tau}^E
  ##                                - sigma_I^2 \overline{\tau}^E ]
  ##                  - sigma_I^4 [ gamma''(nuI) + mu_d''(nuI) ]
  dsigI2 <- (E_T / I_T) * (sigE2 * tau(nuE) +
                             1.5 * sigE2^2 * d2tau(nuE) +
                             2 * Delta_EI * sigE2 * dtau(nuE) +
                             Delta_EI^2 * tau_bar -
                             sigI2 * tau_bar) -
    sigI2^2 * (d2gam(nuI) + d2mud(nuI))
  
  ## d sigma_R^2/dt = (I_T / R_T) [ sigma_I^2 gamma(nuI) + (3/2) sigma_I^4 gamma''(nuI)
  ##                                + 2 Delta_IR sigma_I^2 gamma'(nuI)
  ##                                + Delta_IR^2 \overline{\gamma}^I
  ##                                - sigma_R^2 \overline{\gamma}^I ]
  dsigR2 <- (I_T / R_T) * (sigI2 * gam(nuI) +
                             1.5 * sigI2^2 * d2gam(nuI) +
                             2 * Delta_IR * sigI2 * dgam(nuI) +
                             Delta_IR^2 * gam_bar -
                             sigR2 * gam_bar)
  
  ## --- return the 10 derivatives (same order as the state) ---------------
  list(c(dS, dE_T, dI_T, dR_T,
         dnuE, dnuI, dnuR,
         dsigE2, dsigI2, dsigR2),
       Lambda = as.numeric(Lambda))   # extra output column, for plotting
}

## ---------------------------------------------------------------------
## 3. Parameters
## ---------------------------------------------------------------------

## From Golding et al. (2024) doi:10.1093/ve/veae060

## Evolutionary rate: 4.17e-5 subs/site/year (95% HPD: 3.47e-5 – 4.99e-5)
## TMRCA of whole dataset: 1427 (95% HPD: 1297–1544)
## Tips sampled up to: 2023
## => root-to-tip genetic distance = r * (2023 - 1427) years

r_mean <- 4.17e-5          # subs/site/year
r_lo   <- 3.47e-5          # 95% HPD lower
r_hi   <- 4.99e-5          # 95% HPD upper

delta_t_years <- 2023 - 1427          # 596 years, root to tips

## Mean nu at tips (subs/site) — this is the ancestor coordinate
nu_tip_mean <- r_mean * delta_t_years  # = 0.02485 subs/site

## Variance of nu from uncertainty in the rate (95% HPD -> sigma)
sigma_r   <- (r_hi - r_lo) / (2 * 1.96)
nu_tip_var <- (sigma_r * delta_t_years)^2  # = var of r * delta_t

## Per-transmission jump: divide by expected number of transmissions
## along a root-to-tip lineage
## beta_per_day = 0.0625, so beta_per_year = 0.0625 * 365
beta_per_day  <- 0.0625
n_trans_total <- beta_per_day * delta_t_years * 365   # ~1364 transmissions

m_data <- nu_tip_mean / n_trans_total        # mean jump per transmission
v_data <- m_data^2 + (nu_tip_var / n_trans_total)  # raw second moment

cat(sprintf("nu_tip_mean  = %.6f subs/site\n", nu_tip_mean))
cat(sprintf("nu_tip_var   = %.3e\n",            nu_tip_var))
cat(sprintf("n_trans      = %.1f\n",             n_trans_total))
cat(sprintf("m            = %.3e\n",             m_data))
cat(sprintf("v - m^2      = %.3e\n",             v_data - m_data^2))

parms <- list(
  alpha = 0.125 / 365,
  K     = 200,
  mu    = -log(0.83) / 365,
  m     = NA,   # filled in per interval below
  v     = NA
)

## All intervals use the same data-derived m and v
## (replace with interval-specific values later if the phylogeny
##  gives you time-varying estimates)
t_nodes <- seq(0, 360 * 1, by = 30)
m_vals  <- rep(m_data, length(t_nodes) - 1)
v_vals  <- rep(v_data, length(t_nodes) - 1)

# parms <- list(alpha = 0.125/365, # 0.0026, #1 / (70 * 365), # Assumming uniform births throughout year (0.93 * (1+0.02))
#               K     = 200, # Average amount of Serotines seen in a community
#               mu    = -log(0.83)/365, # Mortality of mature adults
#               m     = NA,      # filled in per interval below
#               v     = NA)
# 
# ## m and v from the phylogeny: one value per interval [t_{k-1}, t_k]
# t_nodes <- seq(0, 360*2, by = 30) # "by = " controls when results are reported. If set =1 it makes each phylogeny interval one dat, so m and v are allowed to change every day. 
# m_vals  <- rep(0.01, length(t_nodes) - 1)
# v_vals  <- m_vals^2 + 0.002          # raw second moment, must be >= m^2

## ---------------------------------------------------------------------
## 4. Initial conditions (E_T, I_T, R_T must be > 0)
## ---------------------------------------------------------------------

y0 <- c(S = 149, E_T = 1e-6 , I_T = 1, R_T = 1e-6, # starting quantities in compartments - can't be zero
        nuE = nu_tip_mean, nuI = nu_tip_mean, nuR = nu_tip_mean, # the average distance from the ancestor among strains currently in infectious bats
        # sigE2 = nu_tip_var, sigI2 = nu_tip_var, sigR2 = nu_tip_var) # how spread out those distances are (the variance)
      sigE2 = 0, sigI2 = 0, sigR2 = 0) # how spread out those distances are (the variance) - assume no pre-existing strain diversity

## E and R compartments. Their starting values hardly matter. 
## You start E_T and R_T at about 10⁻⁶, so these compartments are essentially empty. 
## As soon as bats enter them, their means and variances are taken over by the strains of the arriving bats. 
## You can see this as the quick jump at the very start of your “Means” and “Variances” plots.

# With constant rates, the starting values of means and variances don’t affect the epidemic. 
# Right now β, τ, γ and μ_d don’t depend on ν, so nuI0 and sigI20 have no effect on S, E, I or R. 
# They only set the starting point from which the strain means and variances drift under mutation. 
# They begin to matter once you make a rate depend on strain, such as virulence varying with ν. 
# Then the starting position on that curve determines the initial transmission or death rates.

## ---------------------------------------------------------------------
## 5. Solve, one phylogeny interval at a time
##    (m and v are constant inside each interval)
## ---------------------------------------------------------------------

out <- NULL
y_start <- y0

for (k in 1:(length(t_nodes) - 1)) {
  
  parms$m <- m_vals[k]
  parms$v <- v_vals[k]
  
  times_k <- seq(t_nodes[k], t_nodes[k + 1], by = 1)
  
  sol_k <- ode(y = y_start, times = times_k, func = seir_rhs,
               parms = parms, method = "lsoda",
               rtol = 1e-8, atol = 1e-12)
  
  ## end of this interval = start of the next
  y_start <- sol_k[nrow(sol_k), names(y0)]
  
  ## stack results (drop the first row after interval 1 to avoid duplicates)
  if (k == 1) out <- sol_k else out <- rbind(out, sol_k[-1, ])
}


## ---------------------------------------------------------------------
## 6. Plots (ggplot2)
## ---------------------------------------------------------------------

df <- as.data.frame(out)

## Reshape one panel's columns into long format:
## one row per (time, compartment), with a column saying which panel it is
to_long <- function(cols, compartments, panel) {
  data.frame(time        = rep(df$time, length(cols)),
             value       = unlist(df[cols], use.names = FALSE),
             compartment = rep(compartments, each = nrow(df)),
             panel       = panel)
}

# panel_names <- c("Totals (density)", "Mean strain",
#                  "Strain variance",  "Effective transmission")
panel_names <- c("Totals~(Density)",
                 "Mean~strain~(bar(nu))",
                 "Strain~variance~(sigma^2)",
                 "Lambda[beta]")

long <- rbind(
  to_long(c("S", "E_T", "I_T", "R_T"), c("S", "E", "I", "R"), panel_names[1]),
  to_long(c("nuE", "nuI", "nuR"),       c("E", "I", "R"),      panel_names[2]),
  to_long(c("sigE2", "sigI2", "sigR2"), c("E", "I", "R"),      panel_names[3])
)
long$compartment <- factor(long$compartment, levels = c("S", "E", "I", "R"))
long$panel       <- factor(long$panel, levels = panel_names)

## Lambda_beta has no compartment, so it is drawn separately in grey
lambda_df <- data.frame(time  = df$time,
                        value = df$Lambda,
                        panel = factor(panel_names[4], levels = panel_names))

## One colour per compartment, the same in every panel
comp_cols <- c(S = "black", E = "red", I = "darkgreen", R = "blue")

p <- ggplot(long, aes(x = time, y = value, colour = compartment)) +
  geom_line(linewidth = 0.9) +
  geom_line(data = lambda_df, aes(x = time, y = value),
            colour = "grey30", linewidth = 0.9, inherit.aes = FALSE) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y",
             strip.position = "left", labeller = label_parsed) +
  # facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = comp_cols, name = NULL) +
  labs(x = "t (days)", y = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position  = "top",
        strip.background = element_blank(),
        strip.placement = "outside",
        strip.text       = element_text(face = "bold", size = 12),
        panel.grid.minor = element_blank())

print(p)

## To save for a report:
# ggsave("R_seir_moments.png", p, width = 16, height = 12,units = "cm", dpi = 600)
