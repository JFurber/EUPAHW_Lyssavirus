#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Oct 20 10:10:49 2026

Attempt to reproduce mean strain and variance plots from the ODE R code with the ABM

@author: jf0060
"""

"""Non-spatial bat SEIR agent-based model.

This script implements a simple agent-based SEIR model that mirrors the
integro–differential equations of the form of Equation 1,
without any spatial movement or host age structure.

Key features
------------
- Each bat is an agent in one of four states: S, E, I, R
- Infection age and strain age (nu) tracked per infected bat
- Logistic, seasonal births via alpha(t)
- Natural death with rate mu
- Progression E->I via tau(nu), I->R via gamma(nu)
- Transmission rate beta(nu) and a phylogenetic kernel P(xi - nu, t)

You can plug in your own alpha, beta, tau, gamma, mu and P functions
estimated from data; the defaults are simple toy choices.
"""

import math
import random
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional

from pathlib import Path
import os

# Set working directory to the folder containing this Python file
script_dir = Path(__file__).resolve().parent
os.chdir(script_dir)

print(f"Working directory: {Path.cwd()}")

# ---------------------------------------------------------------------------
# Helper type aliases for parameter functions
# ---------------------------------------------------------------------------

AlphaFunc = Callable[[float], float]  # alpha(t)
BetaFunc = Callable[[float], float]   # beta(nu)
TauFunc = Callable[[float], float]    # tau(nu)
GammaFunc = Callable[[float], float]  # gamma(nu)
MuFunc = Callable[[float], float]     # mu
MudFunc = Callable[[float], float]     # mu_d(nu)
PKernelFunc = Callable[[float, float], float]  # P(xi_minus_nu, t)


# ---------------------------------------------------------------------------
# Bat agent
# ---------------------------------------------------------------------------

@dataclass
class Bat:
    """Single bat (host) agent.

    Attributes
    ----------
    bat_id : int
        Permanent bat identifier
    state : str
        One of "S", "E", "I", "R".
    infection_age : float
        Time since this bat became infected (0 for susceptible).
    strain_age : float
        Age of the viral strain (nu) carried by this bat.
    strain_id : Optional[int]
        Identifier for the viral lineage.
    alive : bool
        Indicator whether the bat is still in the population.
    """
    bat_id: int
    state: str = "S"
    infection_age: float = 0.0
    strain_age: float = 0.0
    strain_id: Optional[int] = None
    alive: bool = True


# ---------------------------------------------------------------------------
# SEIR simulation container
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Parameters derived from Golding et al. (2024) doi:10.1093/ve/veae060
# Evolutionary rate: 4.17e-5 subs/site/year (95% HPD: 3.47e-5 – 4.99e-5)
# TMRCA: 1427 (95% HPD: 1297-1544), tips sampled to 2023
# ---------------------------------------------------------------------------
_r_mean      = 4.17e-5
_r_lo        = 3.47e-5
_r_hi        = 4.99e-5
_delta_t     = 2023 - 1427          # 596 years, root to tips
_beta_per_day = 0.0625
_n_trans     = _beta_per_day * _delta_t * 365   # ~1364 transmissions

_nu_tip_mean = _r_mean * _delta_t                        # 0.02485 subs/site
_sigma_r     = (_r_hi - _r_lo) / (2 * 1.96)
_nu_tip_var  = (_sigma_r * _delta_t) ** 2               # ~2.19e-8

_M           = _nu_tip_mean / _n_trans                  # mean jump
_V           = _M**2 + (_nu_tip_var / _n_trans)         # raw second moment


@dataclass
class SEIRSimulation:
    """Non-spatial SEIR agent-based simulation with strain-age.

    Parameters
    ----------
    dt : float
        Time step. - measured here in days
    K : int
        Carrying capacity of the bat population. This will represent a community of bats.
    alpha : AlphaFunc
        Seasonal birth function alpha(t). For the moment treated as uniform across the year
    beta : BetaFunc
        Transmission rate beta(nu) as function of strain age.
    tau : TauFunc
        Rate of progression E -> I: tau(nu).
    gamma : GammaFunc
        Rate of progression I -> R: gamma(nu).
    mu : MuFunc
        Natural mortality mu.
    mu_d : MudFunc
        Disease mortality mu_d(nu)
    P_kernel : PKernelFunc
        Phylogenetic kernel P(xi_minus_nu, t).
    contact_rate : float
        Mean contacts per infectious bat per unit time.
    initial_population : int
        Initial number of bats (all susceptible by default).
    """

    dt: float = 1
    K: int = 200
    alpha: AlphaFunc = lambda t: 0.125/365
    # beta: BetaFunc = lambda nu: 0.75 # defined below as probability of transmission
    p_trans: float = 0.75
    tau: TauFunc = lambda nu: 1/30
    gamma: GammaFunc = lambda nu: 0.85/30
    mu: MuFunc = lambda nu: -math.log(0.83)/365
    mu_d: MudFunc = lambda nu: 0.15/30
    P_kernel: PKernelFunc = lambda xi_minus_nu, t: 1.0
    contact_rate: float = 0.0625 / 0.75 #2.5/30 # contacts per bat per day
    initial_population: int = 150

    bats: List[Bat] = field(default_factory=list)
    t: float = 0.0
    next_bad_id: int = 0
    next_strain_id: int = 0
    mutation_rate: float = 0.01 # current 1% chance per transmission of mutating

    # m: float = 0.01                     # NEW: mean jump in nu per transmission (as in R)
    # v: float = 0.01**2 + 0.002          # NEW: raw second moment of the jump (as in R)    

    m: float = field(default_factory=lambda: _M)
    v: float = field(default_factory=lambda: _V)

    # Optional record of who infected whom
    strain_tree: List[Dict[str, float]] = field(default_factory=list)
    transmission_tree: List[Dict[str, float]] = field(default_factory=list)
    

    def __post_init__(self) -> None:
        if not self.bats:
            # self.bats = [Bat(state="S") for _ in range(self.initial_population)]
            self.bats = [
            Bat(bat_id=i, state="S")
            for i in range(self.initial_population)
            ]
            
            self.next_bat_id = self.initial_population

    # -------------------------
    # Helper methods
    # -------------------------

    def alive_bats(self) -> List[Bat]:
        return [b for b in self.bats if b.alive]

    def population_size(self) -> int:
        return len(self.alive_bats())

    # -------------------------
    # Demography: births & deaths
    # -------------------------

    def step_births(self) -> None:
        """Add newborn susceptible bats via logistic seasonal births.

        B(t) = alpha(t) * (1 - N(t)/K) * N(t) * dt
        """

        N = self.population_size()
        if N <= 0:
            return

        alpha_t = self.alpha(self.t)
        birth_mean = alpha_t * (1.0 - N / self.K) * N * self.dt
        birth_mean = max(birth_mean, 0.0)

        births = self._poisson_sample(birth_mean)
        for _ in range(births):
            # self.bats.append(Bat(state="S"))
            self.bats.append(
                Bat(
                    bat_id=self.next_bat_id,
                    state="S"
                )
            )
        
            self.next_bat_id += 1

    def step_deaths(self) -> None:
        """Apply natural mortality to all bats.
        """

        for bat in self.alive_bats():
            nu = 0.0 if bat.state == "S" else bat.strain_age
            mu_nu = self.mu(nu)
            p_death = 1.0 - math.exp(-mu_nu * self.dt)
            if random.random() < p_death:
                bat.alive = False

    # -------------------------
    # Infection progression
    # -------------------------

    def step_progression(self) -> None:
        """Update infection age and transitions E->I and I->R."""

        for bat in self.alive_bats():
            if bat.state in {"E", "I"}:
                bat.infection_age += self.dt
                # bat.strain_age += self.dt
            
            nu = bat.strain_age

            if bat.state == "E":
                tau_nu = self.tau(nu)
                p_E_to_I = 1.0 - math.exp(-tau_nu * self.dt) # converts the rate into a probability for one time step
                if random.random() < p_E_to_I:
                    bat.state = "I"

            elif bat.state == "I":
                exit_rate = self.gamma(nu) + self.mu_d(nu)          # total rate of leaving I
                if random.random() < 1.0 - math.exp(-exit_rate * self.dt):
                    if random.random() < self.mu_d(nu) / exit_rate: # 15% of exits are deaths
                        bat.alive = False
                    else:
                        bat.state = "R"

            # elif bat.state == "I":
            #     nu = bat.strain_age
            #     gamma_nu = self.gamma(nu)
            #     p_I_to_R = 1.0 - math.exp(-gamma_nu * self.dt)
            #     if random.random() < p_I_to_R:
            #         bat.state = "R"

    # -------------------------
    # Transmission: S -> E
    # -------------------------

    def step_transmission(self) -> None:
        """Infect susceptibles via contact with infectious bats.

        Each infectious bat makes Poisson(contact_rate * dt) contacts with
        random members of the whole population. A contact with a susceptible
        transmits with probability p_trans; contacts with E, I or R bats
        are wasted. This gives frequency-dependent transmission with
        beta = contact_rate * p_trans.
        """

        alive = self.alive_bats()
        infectious = [b for b in alive if b.state == "I"]
        susceptibles = [b for b in alive if b.state == "S"]

        if not infectious or not susceptibles:
            return

        for inf_bat in infectious:
            mean_contacts = self.contact_rate * len(alive) * self.dt
            num_contacts = self._poisson_sample(mean_contacts)

            for _ in range(num_contacts):
                partner = random.choice(alive) #can be in contact with all bats, not just susceptibles # CHANGED (was random.choice(susceptibles))

                if partner is inf_bat or partner.state != "S":      # (contacts with E, I, R are wasted)
                    continue

                if random.random() < self.p_trans:                  # (was p_infect from beta/N)
                    partner.state = "E"
                    partner.infection_age = 0.0
                    parent_strain = inf_bat.strain_id

                    # every transmission moves nu forward, as in the R model
                    partner.strain_age = inf_bat.strain_age + self.draw_displacement()
                    
                    # 1% of transmissions start a new labelled lineage (for the trees only;
                    # this no longer resets nu)
                    if random.random() < self.mutation_rate:
                        self.next_strain_id += 1
                        partner.strain_id = self.next_strain_id
                        self.strain_tree.append(
                            {
                                "parent_strain": parent_strain,
                                "child_strain": partner.strain_id,
                                "time": self.t,
                            }
                        )
                    else:
                        partner.strain_id = parent_strain

                    self.transmission_tree.append(
                        {
                            "time":      self.t,
                            "from_id":   inf_bat.bat_id,
                            "to_id":     partner.bat_id,
                            "strain_id": partner.strain_id,
                            "parent_nu": inf_bat.strain_age,   # NEW: for verification
                            "child_nu":  partner.strain_age,   # NEW: for verification
                        }
                    )

                    # self.transmission_tree.append(
                    #     {
                    #         "time": self.t,
                    #         "from_id": inf_bat.bat_id,
                    #         "to_id": partner.bat_id,
                    #         "strain_id": partner.strain_id,
                    #     }
                    # )

    # -------------------------
    # Main time step
    # -------------------------

    def step(self) -> None:
        """Advance the simulation by one time step."""

        self.step_births()
        self.step_deaths()
        self.step_progression()
        self.step_transmission()
        self.t += self.dt

    def run(self, t_max: float) -> List[Dict[str, float]]:
        """Run the simulation up to time t_max.

        Returns
        -------
        List of summary dicts at each time step.
        """

        summaries: List[Dict[str, float]] = []
        while self.t < t_max:
            self.step()
            summaries.append(self.summary())
        return summaries
    
    def summary(self) -> Dict[str, float]:
        alive = self.alive_bats()
        out = {"t": self.t, "N": float(len(alive))}
    
        for X in ["S", "E", "I", "R"]:
            bats_X = [b for b in alive if b.state == X]
            out[X] = float(len(bats_X))
            if X != "S":                                   # S bats carry no strain
                out[f"sum_nu_{X}"]  = sum(b.strain_age for b in bats_X)
                out[f"sum_nu2_{X}"] = sum(b.strain_age**2 for b in bats_X)
        return out

    # def summary(self) -> Dict[str, float]:
    #     """Return counts of S, E, I, R and total N at current time."""

    #     S = sum(1 for b in self.alive_bats() if b.state == "S")
    #     E = sum(1 for b in self.alive_bats() if b.state == "E")
    #     I = sum(1 for b in self.alive_bats() if b.state == "I")
    #     R = sum(1 for b in self.alive_bats() if b.state == "R")

    #     return {
    #         "t": self.t,
    #         "S": float(S),
    #         "E": float(E),
    #         "I": float(I),
    #         "R": float(R),
    #         "N": float(self.population_size()),
    #     }

    # ------------------------------------------------------------------
    # Utility: Poisson sampler
    # ------------------------------------------------------------------

    def draw_displacement(self) -> float:
        """Random jump in nu at a transmission: mean m, variance v - m^2, always >= 0."""
        var = self.v - self.m**2                       # variance of the jump (0.002)
        return random.gammavariate(self.m**2 / var,    # shape
                                   var / self.m)       # scale

    @staticmethod
    def _poisson_sample(lam: float) -> int:
        """Sample from a Poisson(lam) distribution.

        For small lam, use Knuth's algorithm; for large lam, approximate
        with a normal distribution.
        """

        if lam <= 0.0:
            return 0
        if lam < 30.0:
            L = math.exp(-lam)
            k = 0
            p = 1.0
            while p > L:
                k += 1
                p *= random.random()
            return k - 1
        else:
            mean = lam
            std = math.sqrt(lam)
            val = random.gauss(mean, std)
            return max(0, int(round(val)))

#%% 1 run

# ---------------------------------------------------------------------------
# Usage for 1 run
# ---------------------------------------------------------------------------

if __name__ == "__main__":

    # Initialise simulation
    sim = SEIRSimulation(initial_population=150)
    random.seed(0)                  # same results every time you run the script

    # Seed a few initial infections
    for i in range(1):
        sim.bats[i].state = "I"
        sim.bats[i].infection_age = 0.0
        sim.bats[i].strain_age = _nu_tip_mean
        # sim.bats[i].strain_age = random.gauss(1.0, math.sqrt(0.05))   # mean 1, variance 0.05, as in R #1.0
        sim.bats[i].strain_id = 0
        sim.next_strain_id = 0

    # Run simulation for one year (365 time units)
    summaries = sim.run(t_max=2*365.0)

    # Print every 30th time step
    for s in summaries[::30]:
        print(
            f"t={s['t']:.1f}, S={s['S']}, E={s['E']}, I={s['I']}, R={s['R']}, N={s['N']}"
        )

#%% Format for saving figures

from pathlib import Path
from datetime import datetime

# Create "figures" in the current working directory if it does not exist
figures_dir = Path.cwd() / "figures"
figures_dir.mkdir(exist_ok=True)


#%% 100 runs with mean and variance plots

# ---------------------------------------------------------------------------
# Usage for 100 runs - with mean and variance plots
# ---------------------------------------------------------------------------



if __name__ == "__main__":

    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt

    n_runs = 10000
    t_max = 360.0
    n_seed = 1                      # initial infectious bats
    random.seed(1)                  # same results every time you run the script

    all_runs = []

    for run_id in range(n_runs):

        # fresh population for every run (51 bats, matching R: S = 45, I = 6)
        sim = SEIRSimulation(initial_population=150)

        # seed the infectious bats
        for i in range(n_seed):
            sim.bats[i].state = "I"
            sim.bats[i].infection_age = 0.0
            sim.bats[i].strain_age = _nu_tip_mean    # exact, not random
            # sim.bats[i].strain_age = random.gauss(1.0, math.sqrt(0.05))   # mean 1, variance 0.05, as in R #1.0     # matches nuI = 1 in R
            sim.bats[i].strain_id = 0

        summaries = sim.run(t_max=t_max)     # list of dicts: t, S, E, I, R, N

        df = pd.DataFrame(summaries)
        df["run"] = run_id
        all_runs.append(df)
        
    # one long table: every time step of every run
    runs = pd.concat(all_runs, ignore_index=True)
    runs["t"] = runs["t"].round(6)           # avoid tiny floating-point differences in t

    # a run "took off" if more than 15 bats were ever recovered
    max_R = runs.groupby("run")["R"].max()
    took_off = max_R[max_R > 15].index
    print(f"{n_runs - len(took_off)} of {n_runs} runs had no outbreak")
    
    # average (and 95% range) across runs at each time point
    cols = ["S", "E", "I", "R", "N"]
    
    runs_to = runs[runs["run"].isin(took_off)]
    abm_mean_to = runs_to.groupby("t")[cols].mean().reset_index()
    abm_lo_to   = runs_to.groupby("t")[cols].quantile(0.025).reset_index()
    abm_hi_to   = runs_to.groupby("t")[cols].quantile(0.975).reset_index()
    
    

    # -----------------------------------------------------------------
    # Strain mean and variance, pooled across runs that took off
    # -----------------------------------------------------------------
    g = runs_to.groupby("t")
            
    # Replace the strain calculation block with this:
    strain = pd.DataFrame({"t": g.size().index})
    for X in ["E", "I", "R"]:
        n  = g[X].sum().values
        s1 = g[f"sum_nu_{X}"].sum().values
        s2 = g[f"sum_nu2_{X}"].sum().values
        with np.errstate(divide="ignore", invalid="ignore"):
            mean = s1 / n
            # within-run variance: E[nu^2] - E[nu]^2 pooled correctly
            # weight by number of bats, not number of runs
            var = s2 / n - mean**2
        too_few = n < len(took_off)
        mean[too_few] = np.nan
        var[too_few]  = np.nan
        strain[f"nu_{X}"]   = mean
        strain[f"sig2_{X}"] = var
    
    strain.to_csv("abm_strain.csv", index=False)
    abm_mean_to.to_csv("abm_mean.csv", index=False)     # totals, for the R overlay
    
    # Export 95% CIs for totals and strain moments
    abm_lo_to.to_csv("abm_lo.csv", index=False)
    abm_hi_to.to_csv("abm_hi.csv", index=False)
    
    # quick check plot of the strain moments
    strain_cols = {"E": "red", "I": "darkgreen", "R": "blue"}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
    for X, col in strain_cols.items():
        ax1.plot(strain["t"], strain[f"nu_{X}"],   color=col, lw=2, label=X)
        ax2.plot(strain["t"], strain[f"sig2_{X}"], color=col, lw=2, label=X)
    ax1.set_xlabel("t (days)"); ax1.set_ylabel(r"mean strain $\bar{\nu}$")
    ax2.set_xlabel("t (days)"); ax2.set_ylabel(r"strain variance $\sigma^2$")
    ax1.legend(frameon=False)
    plt.tight_layout()
    # Add the current date and time to the filename
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    filename = figures_dir / f"python_plot_{n_runs}runs_{timestamp}.png"

    plt.savefig(filename, dpi=300, bbox_inches="tight")
    # plt.savefig("abm_strain_moments_1000runs.png", dpi=300, bbox_inches="tight")
    plt.show()
     

    # quick plot: mean line with shaded 95% range
    colours = {"S": "black", "E": "red", "I": "darkgreen", "R": "blue"}
    fig, ax = plt.subplots(figsize=(8, 5))
    for c, col in colours.items():
        ax.fill_between(abm_mean_to["t"], abm_lo_to[c], abm_hi_to[c], color=col, alpha=0.15)
        ax.plot(abm_mean_to["t"], abm_mean_to[c], color=col, lw=2, label=c)
    ax.set_xlabel("t (days)")
    ax.set_ylabel("number of bats")
    ax.set_title(f"ABM: mean of {n_runs} runs (shaded: 95% range)")
    ax.legend(frameon=False, ncol=4, loc="upper center")
    plt.tight_layout()
    plt.show()
    
    
    # Add the current date and time to the filename
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    filename = figures_dir / f"sseir_plot_{n_runs}runs_dt1_{timestamp}.png"

    plt.savefig(filename, dpi=300, bbox_inches="tight")
    
    # plt.savefig("seir_plot_100runs_dt1.png", dpi=300, bbox_inches="tight")

    # print(abm_mean.iloc[[4, 9, 29, 99, -1]].round(1))   # days 5, 10, 30, 100, 360

#%% Create 2x2 grid like in R  OLD- though importing into R. 


import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
# import matplotlib.gridspec as gridspec

# --- Load or use your existing dataframes ---
# abm_mean_to : columns t, S, E, I, R, N
# strain      : columns t, nu_E, nu_I, nu_R, sig2_E, sig2_I, sig2_R
# abm_lo_to, abm_hi_to : same columns as abm_mean_to

# If you have a lambda_b value (looks ~0.06 from the R plot), set it here:
lambda_b = 0.0625   # adjust to match your model parameter

colours = {"S": "black", "E": "red", "I": "darkgreen", "R": "blue"}

fig, axes = plt.subplots(2, 2, figsize=(10, 7))
fig.subplots_adjust(hspace=0.35, wspace=0.35)

t_seir   = abm_mean_to["t"]
t_strain = strain["t"]

# ── Top-left: SEIR totals ──────────────────────────────────────────────────
ax = axes[0, 0]
for comp, col in colours.items():
    ax.fill_between(t_seir,
                    abm_lo_to[comp], abm_hi_to[comp],
                    color=col, alpha=0.15)
    ax.plot(t_seir, abm_mean_to[comp], color=col, lw=1.8, label=comp)
ax.set_ylabel("Totals (Density)", fontsize=11)
ax.set_xlabel("t (days)", fontsize=10)
# ax.legend(frameon=False, ncol=4, loc="upper right", fontsize=9)
ax.yaxis.set_label_position("left")

# ── Top-right: Mean strain ν̄ ──────────────────────────────────────────────
ax = axes[0, 1]
for comp, col in [("E", "red"), ("I", "darkgreen"), ("R", "blue")]:
    ax.plot(t_strain, strain[f"nu_{comp}"], color=col, lw=1.8, label=comp)
ax.set_ylabel(r"Mean strain ($\bar{\nu}$)", fontsize=11)
ax.set_xlabel("t (days)", fontsize=10)
# ax.legend(frameon=False, fontsize=9)   # omit if legend is shared with top-left

# ── Bottom-left: Strain variance σ² ───────────────────────────────────────
ax = axes[1, 0]
for comp, col in [("E", "red"), ("I", "darkgreen"), ("R", "blue")]:
    ax.plot(t_strain, strain[f"sig2_{comp}"], color=col, lw=1.8, label=comp)
ax.set_ylabel(r"Strain variance ($\sigma^2$)", fontsize=11)
ax.set_xlabel("t (days)", fontsize=10)

# ── Bottom-right: Λ_b (constant or time-varying birth/force of infection) ─
ax = axes[1, 1]
ax.plot(t_seir, np.full(len(t_seir), lambda_b),
        color="grey", lw=1.8)
ax.set_ylabel(r"$\Lambda_b$", fontsize=11)
ax.set_xlabel("t (days)", fontsize=10)
# ax.set_ylim(0, ax.get_ylim()[1] * 1.2)   # give a little headroom

# ── Shared legend at the top (mimicking R's legend.position = "top") ──────
handles = [plt.Line2D([0], [0], color=col, lw=2, label=lbl)
           for lbl, col in colours.items()]
fig.legend(handles=handles, ncol=4, loc="upper center",
           bbox_to_anchor=(0.5, 1.01), frameon=False, fontsize=10)

# plt.savefig("python_seir_2x2.png", dpi=600, bbox_inches="tight")
plt.show()
        
#%% 100 runs - old

# ---------------------------------------------------------------------------
# Usage for 100 runs
# ---------------------------------------------------------------------------


if __name__ == "__main__":

    import pandas as pd
    import matplotlib.pyplot as plt

    n_runs = 100
    t_max = 360.0 * 2
    n_seed = 1                      # initial infectious bats
    random.seed(1)                  # same results every time you run the script

    all_runs = []

    for run_id in range(n_runs):

        # fresh population for every run (51 bats, matching R: S = 45, I = 6)
        sim = SEIRSimulation(initial_population=150)

        # seed the infectious bats
        for i in range(n_seed):
            sim.bats[i].state = "I"
            sim.bats[i].infection_age = 0.0
            sim.bats[i].strain_age = random.gauss(_nu_tip_mean, math.sqrt(_nu_tip_var))
            # sim.bats[i].strain_age = random.gauss(1.0, math.sqrt(0.05))   # mean 1, variance 0.05, as in R #1.0     # matches nuI = 1 in R
            sim.bats[i].strain_id = 0

        summaries = sim.run(t_max=t_max)     # list of dicts: t, S, E, I, R, N

        df = pd.DataFrame(summaries)
        df["run"] = run_id
        all_runs.append(df)

    # one long table: every time step of every run
    runs = pd.concat(all_runs, ignore_index=True)
    runs["t"] = runs["t"].round(6)           # avoid tiny floating-point differences in t

    # a run "took off" if more than 5 bats were ever recovered
    max_R = runs.groupby("run")["R"].max()
    took_off = max_R[max_R > 5].index
    print(f"{n_runs - len(took_off)} of {n_runs} runs had no outbreak")
    
    # average (and 95% range) across runs at each time point
    cols = ["S", "E", "I", "R", "N"]
    
    runs_to = runs[runs["run"].isin(took_off)]
    abm_mean_to = runs_to.groupby("t")[cols].mean().reset_index()
    abm_lo_to   = runs_to.groupby("t")[cols].quantile(0.025).reset_index()
    abm_hi_to   = runs_to.groupby("t")[cols].quantile(0.975).reset_index()


    # abm_mean = runs.groupby("t")[cols].mean().reset_index()
    # abm_lo   = runs.groupby("t")[cols].quantile(0.025).reset_index()
    # abm_hi   = runs.groupby("t")[cols].quantile(0.975).reset_index()

    # save, so you can plot alongside the R model
    # runs.to_csv("abm_all_runs.csv", index=False)
    # abm_mean.to_csv("abm_mean.csv", index=False)

    # quick plot: mean line with shaded 95% range
    # colours = {"S": "black", "E": "red", "I": "darkgreen", "R": "blue"}
    # fig, ax = plt.subplots(figsize=(8, 5))
    # for c, col in colours.items():
    #     ax.fill_between(abm_mean["t"], abm_lo[c], abm_hi[c], color=col, alpha=0.15)
    #     ax.plot(abm_mean["t"], abm_mean[c], color=col, lw=2, label=c)
    # ax.set_xlabel("t (days)")
    # ax.set_ylabel("number of bats")
    # ax.set_title(f"ABM: mean of {n_runs} runs (shaded: 95% range)")
    # ax.legend(frameon=False, ncol=4, loc="upper center")
    # plt.tight_layout()
    # plt.show()
    # plt.savefig("seir_plot_100runs.png", dpi=300, bbox_inches="tight")

    # quick plot: mean line with shaded 95% range
    colours = {"S": "black", "E": "red", "I": "darkgreen", "R": "blue"}
    fig, ax = plt.subplots(figsize=(8, 5))
    for c, col in colours.items():
        ax.fill_between(abm_mean_to["t"], abm_lo_to[c], abm_hi_to[c], color=col, alpha=0.15)
        ax.plot(abm_mean_to["t"], abm_mean_to[c], color=col, lw=2, label=c)
    ax.set_xlabel("t (days)")
    ax.set_ylabel("number of bats")
    ax.set_title(f"ABM: mean of {n_runs} runs (shaded: 95% range)")
    ax.legend(frameon=False, ncol=4, loc="upper center")
    plt.tight_layout()
    plt.show()
    plt.savefig("seir_plot_100runs_dt1.png", dpi=300, bbox_inches="tight")

    # print(abm_mean.iloc[[4, 9, 29, 99, -1]].round(1))   # days 5, 10, 30, 100, 360






#%%

print("Transmission events:", len(sim.transmission_tree))


unique_strains = {
    bat.strain_id
    for bat in sim.bats
    if bat.strain_id is not None
}

print("Number of strains:", len(unique_strains))
print("Strains:", sorted(unique_strains))
        
        
#%%
"""
This plot produces an SEIR plot with counts of how many bats are in each compartment
"""


import matplotlib.pyplot as plt

# Extract results
times = [s["t"] for s in summaries]
S = [s["S"] for s in summaries]
E = [s["E"] for s in summaries]
I = [s["I"] for s in summaries]
R = [s["R"] for s in summaries]

# Create plot
plt.figure(figsize=(10, 6))

plt.plot(times, S, label="Susceptible (S)", linewidth=2, color = "black")
plt.plot(times, E, label="Exposed (E)", linewidth=2, color = "red")
plt.plot(times, I, label="Infectious (I)", linewidth=2, color = "darkgreen")
plt.plot(times, R, label="Recovered (R)", linewidth=2, color = "blue")

plt.xlabel("Time")
plt.ylabel("Number of bats")
plt.title("SEIR Dynamics in Bat Population")
plt.legend()
plt.grid(True)

plt.tight_layout()
plt.show()

# Add the current date and time to the filename
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
filename = figures_dir / f"python_single_seir_plot_{timestamp}.png"

plt.savefig(filename, dpi=300, bbox_inches="tight")

# plt.savefig("python_single_seir_plot.png", dpi=300, bbox_inches="tight")


#%%
"""
This plot produces a transmission tree. I.e. it shows who infected who.
"""

from io import StringIO

from Bio import Phylo

# Build parent-child dictionary
children = {}

for event in sim.transmission_tree:
    parent = str(event["from_id"])
    child = str(event["to_id"])

    children.setdefault(parent, []).append(child)

# Recursive Newick builder
def build_newick(node):
    if node not in children:
        return node
    descendants = ",".join(build_newick(c) for c in children[node])
    return f"({descendants}){node}"

# Root = initial infected bat
# root = str(id(sim.bats[0]))

# newick = build_newick(root) + ";"

parents = set(str(e["from_id"]) for e in sim.transmission_tree)
offspring = set(str(e["to_id"]) for e in sim.transmission_tree)

roots = parents - offspring

forest = ",".join(
    build_newick(root)
    for root in roots
)

newick = f"({forest})ABM_root;"

# print("Number of roots:", len(roots))
# print("Roots:", roots)

tree = Phylo.read(StringIO(newick), "newick")

n_tips = tree.count_terminals()

fig = plt.figure(figsize=(12, max(8, n_tips * 0.25)))
ax = fig.add_subplot(111)
Phylo.draw(tree, axes=ax, do_show=False)
# Phylo.draw(tree)

# Add the current date and time to the filename
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
filename = figures_dir / f"python_single_transmission_tree_{timestamp}.png"

plt.savefig(filename, dpi=300, bbox_inches="tight")
# plt.savefig("transmission_tree.png", dpi=300, bbox_inches="tight")


#%%
"""
This plot is a cladogram-like representation of strains present, not a time scaled phylogeny.
"""


from io import StringIO

from Bio import Phylo

children = {}
mutation_time = {"0": 0.0}

for event in sim.strain_tree:
    parent = str(event["parent_strain"])
    child = str(event["child_strain"])
    mutation_time[str(event["child_strain"])] = event["time"]

    children.setdefault(parent, []).append(child)

# Recursive Newick builder
# def build_newick(node):
#     if node not in children:
#         return node
#     descendants = ",".join(build_newick(c) for c in children[node])
#     return f"({descendants}){node}"
   
def build_newick(node):

    if node not in children:
        return node

    descendants = []

    parent_time = mutation_time.get(node, 0.0)

    for child in children[node]:
        child_time = mutation_time.get(child, parent_time)

        branch_length = child_time - parent_time

        descendants.append(
            f"{build_newick(child)}:{branch_length:.1f}"
        )

    return f"({','.join(descendants)}){node}"
# Root = initial infected bat
# root = str(id(sim.bats[0]))

# newick = build_newick(root) + ";"

# parents = set(str(e["from_id"]) for e in sim.transmission_tree)
# offspring = set(str(e["to_id"]) for e in sim.transmission_tree)

parents = set(
    str(e["parent_strain"])
    for e in sim.strain_tree
)

offspring = set(
    str(e["child_strain"])
    for e in sim.strain_tree
)

roots = parents - offspring

forest = ",".join(
    build_newick(root)
    for root in roots
)

newick = f"({forest})ABM_root;"

print("Number of roots:", len(roots))
print("Roots:", roots)

tree = Phylo.read(StringIO(newick), "newick")

Phylo.draw(tree)

# Add the current date and time to the filename
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
filename = figures_dir / f"python_single_strain_tree_{timestamp}.png"

plt.savefig(filename, dpi=300, bbox_inches="tight")
    
# plt.savefig("strain_tree.png", dpi=300, bbox_inches="tight")


#%%
"""
This plot produces a lineage-through-time diagram. So strain emergence is shown on the x-axis at the correct time.

The:
    
    x-axis = simulation time
    vertical lines = mutation events
    horiztonal lines = lineage persistance
    

with lineages being shown to emerge at the correct day.

To improve this figure for phylogenomic realism, would be to track when strains go exinct. Then lineages would stop when the last infected bat carrying the strain dissapears, rather than extending to the end of the simulation.
"""

import matplotlib.pyplot as plt

# Founder strain
strain_birth = {0: 0.0}

# Get birth times of all strains
for event in sim.strain_tree:
    strain_birth[event["child_strain"]] = event["time"]

# Sort strains by emergence time
strains = sorted(
    strain_birth.keys(),
    key=lambda s: strain_birth[s]
)

# Assign each strain a y-coordinate
y_pos = {
    strain: i
    for i, strain in enumerate(strains)
}

plt.figure(figsize=(12,8))

# Draw parent-child links
for event in sim.strain_tree:

    parent = event["parent_strain"]
    child = event["child_strain"]

    parent_time = strain_birth[parent]
    child_time = strain_birth[child]

    parent_y = y_pos[parent]
    child_y = y_pos[child]

    # horizontal branch
    plt.plot(
        [parent_time, child_time],
        [parent_y, parent_y],
        "k-"
    )

    # vertical split
    plt.plot(
        [child_time, child_time],
        [parent_y, child_y],
        "k-"
    )

# extend lineages to end of simulation
end_time = sim.t

for strain in strains:

    plt.plot(
        [strain_birth[strain], end_time],
        [y_pos[strain], y_pos[strain]],
        color="steelblue",
        alpha=0.6
    )

    plt.text(
        end_time + 5,
        y_pos[strain],
        str(strain),
        va="center",
        fontsize=8
    )

plt.xlabel("Time (days)")
plt.ylabel("Strain lineage")
plt.title("Time-scaled viral lineage diagram")
plt.tight_layout()
plt.show()

# Add the current date and time to the filename
timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
filename = figures_dir / f"python_single_strain_lineage_time_{timestamp}.png"

plt.savefig(filename, dpi=300, bbox_inches="tight")

# plt.savefig("strain_lineage_time.png", dpi=300, bbox_inches="tight")
