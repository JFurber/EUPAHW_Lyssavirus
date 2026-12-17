## =====================================================================
##  Strain-structured SEIR model: closed moment (second-order) system
##  State: S, E_T, I_T, R_T, nubar^E, nubar^I, nubar^R, sigma^2_E, I, R
##
##  Closure used everywhere (one consistent rule):
##   * each rate function beta, tau, gamma, mu_d is replaced by its
##     quadratic Taylor polynomial about the mean of the distribution
##     it is averaged over;
##   * q_E, q_I, q_R are treated as Gaussian (3rd central moment 0,
##     4th = 3 sigma^4);
##   * moments of the displacement kernel P beyond the 2nd are dropped;
##     m(t) and v(t) (raw 1st and 2nd moments of P) depend on t only,
##     piecewise constant over the phylogeny intervals [t_{k-1}, t_k].
## =====================================================================

library(deSolve)

## ---- rate-function helper ----------------------------------------------
## Returns list(f, d1, d2). Can supply analytic derivatives if you have them;
## otherwise central differences are used.
make_rate <- function(f, d1 = NULL, d2 = NULL, h = 1e-4) {
  if (is.null(d1)) d1 <- function(nu) (f(nu + h) - f(nu - h)) / (2 * h)
  if (is.null(d2)) d2 <- function(nu) (f(nu + h) - 2 * f(nu) + f(nu - h)) / h^2
  list(f = f, d1 = d1, d2 = d2)
}
taylor3 <- function(r, x) c(r$f(x), r$d1(x), r$d2(x))   # shorthand to return all three evalulated at one point: f, f', f''

## ---- generic moment update for one compartment -----------------------------
## Q0, Q1, Q2: total inflow and its 1st/2nd raw moments about the point `ref`.
## Returns the inflow contribution to d(mean)/dt and d(var)/dt.

# Think of the E compartment as a bucket of people, each labelled with a strain $\nu$. It has a mean strain and a spread (variance). 
# New people pour in through infection. How do the mean and variance of the bucket change?
# The mean gets pulled towards the mean of whoever is arriving. If the arrivals have a higher average $\nu$ than the bucket, the bucket’s mean goes up. The more arrivals relative to the bucket size, the stronger the pull.
# The variance goes up if the arrivals are spread out, or if they sit far from the current mean. It goes down if they are tightly bunched near the mean.

# That is all moment_flux computes. It takes:
# Q0: how many are arriving (total inflow)
# Q1, Q2: the first and second moments of the arrivals, measured from some reference point ref
# X, xbar, s2: the bucket’s current size, mean and variance

moment_flux <- function(Q0, Q1, Q2, ref, X, xbar, s2) {
  if (X <= 1e-300) return(c(0, 0))
  d <- ref - xbar
  c((Q1 + d * Q0) / X, # change in mean
    (Q2 + 2 * d * Q1 + d^2 * Q0 - s2 * Q0) / X) # change in variance
}

## ---- right-hand side ---------------------------------------------------------
## This is the function that the solver calls repeatedly
seir_moments <- function(t, y, p) {
  # unpack the variables
  with(as.list(y), {
    sE <- max(sE2, 0); sI <- max(sI2, 0); sR <- max(sR2, 0) # The max(sE2, 0) lines stop a slightly negative variance (from numerical error) from causing nonsense.
    N  <- S + ET + IT + RT
    m  <- p$m(t); v <- p$v(t)
    
    # evaluate the rates at the means.
    b  <- taylor3(p$beta,  nuI)   # beta, beta', beta''   at nubar^I
    ta <- taylor3(p$tau,   nuE)   # tau  ...              at nubar^E
    g  <- taylor3(p$gamma, nuI)
    md <- taylor3(p$mud,   nuI)
    
    ## compute the infection quantities. offspring-strain raw moments about nubar^I  (nu = xi + x)
    c1 <- m
    c2 <- sI + v
    c3 <- 3 * sI * m
    c4 <- 3 * sI^2 + 6 * sI * v
    
    Lambda <- b[1] + c1 * b[2] + 0.5 * c2 * b[3]          # = Lambda_beta
    # M1 and M2 are the matching moments of the arrivals needed by moment_flux:
    M1     <- c1 * b[1] + c2 * b[2] + 0.5 * c3 * b[3]
    M2     <- c2 * b[1] + c3 * b[2] + 0.5 * c4 * b[3]
    
    tau_bar <- ta[1] + 0.5 * sE * ta[3]                   # overline tau^E
    gam_bar <- g[1]  + 0.5 * sI * g[3]                    # overline gamma^I
    mud_bar <- md[1] + 0.5 * sI * md[3]                   # overline mu_d^I
    
    ## ---- totals -----------------------------------------------------------
    # Equation 60:
    inc <- S * IT * Lambda # incidence
    dS  <- p$alpha(t) * (1 - N / p$K) * N - p$mu * S - inc
    dET <- inc - (p$mu + tau_bar) * ET
    dIT <- tau_bar * ET - (gam_bar + mud_bar + p$mu) * IT
    dRT <- gam_bar * IT - p$mu * RT
    
    ## ---- E: inflow = incidence (moments about nubar^I), loss mu + tau(nu)
    fE   <- moment_flux(inc, S * IT * M1, S * IT * M2, nuI, ET, nuE, sE)
    dnuE <- fE[1] - sE * ta[2]                  # - Cov_E(nu, tau)
    dsE2 <- fE[2] - sE^2 * ta[3]                # - Cov_E(D^2, tau)
    
    ## ---- I: inflow = tau(nu) E(nu) (moments about nubar^E), loss gamma+mu_d+mu
    fI   <- moment_flux(tau_bar * ET,
                        ET * sE * ta[2],
                        ET * (sE * ta[1] + 1.5 * sE^2 * ta[3]),
                        nuE, IT, nuI, sI)
    dnuI <- fI[1] - sI   * (g[2] + md[2])
    dsI2 <- fI[2] - sI^2 * (g[3] + md[3])
    
    ## ---- R: inflow = gamma(nu) I(nu) (moments about nubar^I), loss mu only
    fR   <- moment_flux(gam_bar * IT,
                        IT * sI * g[2],
                        IT * (sI * g[1] + 1.5 * sI^2 * g[3]),
                        nuI, RT, nuR, sR)
    
    list(c(dS, dET, dIT, dRT, dnuE, dnuI, fR[1], dsE2, dsI2, fR[2]),
         N = N, Lambda = Lambda)
  })
}

## ---- driver: integrates interval by interval so piecewise-constant -----------
## m(t), v(t) never straddle a jump inside a single lsoda call.
## If $m$ and $v$ were constant, you could replace the whole function with a single ode(y0, times, seir_moments, pars) call.
solve_seir <- function(y0, times, p, breaks = NULL, ...) {
  inner  <- breaks[breaks > min(times) & breaks < max(times)]
  bk     <- sort(unique(c(range(times), inner)))
  out <- NULL; y <- y0
  for (k in seq_len(length(bk) - 1)) {
    a <- bk[k]; z <- bk[k + 1]
    pk <- p
    mk <- p$m((a + z) / 2); vk <- p$v((a + z) / 2)
    pk$m <- function(t) mk; pk$v <- function(t) vk
    tk  <- c(a, times[times > a & times < z], z)
    seg <- ode(y, tk, seir_moments, pk, method = "lsoda", ...)
    y   <- seg[nrow(seg), names(y0)]
    out <- if (is.null(out)) seg else rbind(out, seg[-1, , drop = FALSE])
  }
  out[out[, "time"] %in% times, , drop = FALSE]
}

## =====================================================================
##  Example (illustrative parameters -- replace with your own)
## =====================================================================

## m(t), v(t) from the phylogeny: one value per interval [t_{k-1}, t_k]
t_nodes <- seq(0, 360, by = 30)                     # constant step
m_vals  <- rep(0.01, length(t_nodes) - 1)           # mean displacement
v_vals  <- m_vals^2 + 0.002                         # RAW 2nd moment (>= m^2)
step_fun <- function(x, y) approxfun(x, c(y, tail(y, 1)),
                                     method = "constant", rule = 2, f = 0)

## rate functions and constants:
pars <- list(
  alpha = function(t) 1 / (70 * 365),               # per-capita birth rate
  K     = 1,
  mu    = 1 / (70 * 365),
  beta  = make_rate(function(nu) 0.4 * (1 + 0.5 * nu / (1 + nu))),
  tau   = make_rate(function(nu) rep(1 / 5, length(nu)),
                    d1 = function(nu) 0, d2 = function(nu) 0),
  gamma = make_rate(function(nu) 0.14 * (1 + 0.05 * nu)),
  mud   = make_rate(function(nu) 0.01 * exp(-0.3 * nu)),
  m     = step_fun(t_nodes, m_vals),
  v     = step_fun(t_nodes, v_vals)
)

## initial totals must be > 0 for every compartment whose mean/variance
## you track (they divide by E_T, I_T, R_T)
y0 <- c(S = 0.99, ET = 0.005, IT = 0.005, RT = 1e-6,
        nuE = 1, nuI = 1, nuR = 1,
        sE2 = 0.05, sI2 = 0.05, sR2 = 0.05)

times <- seq(0, 360, by = 1)
out   <- solve_seir(y0, times, pars, breaks = t_nodes, rtol = 1e-8, atol = 1e-12)

## sanity checks
if (any(out[, c("sE2", "sI2", "sR2")] < 0))
  warning("A variance went negative: closure is breaking down.")
if (any(out[, "Lambda"] < 0))
  warning("Lambda_beta < 0: beta'' too large for a 2nd-order closure.")

## ---- plots ------------------------------------------------------------------
op <- par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
matplot(out[, "time"], out[, c("S", "ET", "IT", "RT")], type = "l", lty = 1,
        xlab = "t", ylab = "density", main = "Totals")
legend("right", c("S", "E", "I", "R"), col = 1:4, lty = 1, bty = "n")
matplot(out[, "time"], out[, c("nuE", "nuI", "nuR")], type = "l", lty = 1,
        xlab = "t", ylab = expression(bar(nu)), main = "Mean strain")
legend("topleft", c("E", "I", "R"), col = 1:3, lty = 1, bty = "n")
matplot(out[, "time"], out[, c("sE2", "sI2", "sR2")], type = "l", lty = 1,
        xlab = "t", ylab = expression(sigma^2), main = "Strain variance")
legend("topleft", c("E", "I", "R"), col = 1:3, lty = 1, bty = "n")
plot(out[, "time"], out[, "Lambda"], type = "l",
     xlab = "t", ylab = expression(Lambda[beta]), main = "Effective transmission")
par(op)
