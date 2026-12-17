#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Oct 20 10:10:49 2026

Updated based on R:
    updated parameters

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
                bat.strain_age += self.dt
            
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

                    if random.random() < self.mutation_rate:

                        self.next_strain_id += 1
                        child_strain = self.next_strain_id

                        partner.strain_id = child_strain

                        # Reset lineage age
                        partner.strain_age = 0.0

                        self.strain_tree.append(
                            {
                                "parent_strain": parent_strain,
                                "child_strain": child_strain,
                                "time": self.t,
                            }
                        )

                    else:

                        partner.strain_id = parent_strain
                        partner.strain_age = inf_bat.strain_age

                    self.transmission_tree.append(
                        {
                            "time": self.t,
                            "from_id": inf_bat.bat_id,
                            "to_id": partner.bat_id,
                            "strain_id": partner.strain_id,
                        }
                    )

    # def step_transmission(self) -> None:
    #     """Infect susceptibles via contact with infectious bats.

    #     For each infectious bat, draw a number of contacts from
    #     Poisson(contact_rate * dt), then choose random susceptible
    #     partners and attempt infection with probability based on
    #     beta(nu) and P_kernel.
    #     """
    #     infectious = [b for b in self.alive_bats() if b.state == "I"]
    #     susceptibles = [b for b in self.alive_bats() if b.state == "S"]

    #     if not infectious or not susceptibles:
    #         return

    #     for inf_bat in infectious:
    #         mean_contacts = self.contact_rate * self.dt
    #         num_contacts = self._poisson_sample(mean_contacts)

    #         for _ in range(num_contacts):
    #             sus_bat = random.choice(susceptibles)

    #             nu_inf = inf_bat.strain_age
    #             # In this simple implementation, susceptibles have strain_age = 0
    #             xi_minus_nu = nu_inf - sus_bat.strain_age
    #             P_val = self.P_kernel(xi_minus_nu, self.t)
    #             beta_nu = self.beta(nu_inf)

    #             lam = beta_nu * P_val / max(1, self.population_size())
    #             p_infect = 1.0 - math.exp(-lam * self.dt)
                
    #             #Add a check before infecting.
    #             if sus_bat.state != "S":
    #                 continue

    #             if random.random() < p_infect:
    #                 sus_bat.state = "E"
    #                 sus_bat.infection_age = 0.0
    #                 sus_bat.strain_age = nu_inf  # inherit strain age from infector
    #                 # sus_bat.strain_id = inf_bat.strain_id
    #                 parent_strain = inf_bat.strain_id

    #                 if random.random() < self.mutation_rate:
                    
    #                     self.next_strain_id += 1
    #                     child_strain = self.next_strain_id
                    
    #                     sus_bat.strain_id = child_strain
                        
    #                     # Reset lineage age17        
    #                     sus_bat.strain_age = 0.0
                    
    #                     self.strain_tree.append(
    #                         {
    #                             "parent_strain": parent_strain,
    #                             "child_strain": child_strain,
    #                             "time": self.t,
    #                         }
    #                     )
                    
    #                 else:
                    
    #                     sus_bat.strain_id = parent_strain
    #                     sus_bat.strain_age = inf_bat.strain_age

    #                 self.transmission_tree.append(
    #                     {
    #                         "time": self.t,
    #                         "from_id": inf_bat.bat_id,
    #                         "to_id": sus_bat.bat_id,
    #                         "strain_id": sus_bat.strain_id,
    #                     }
    #                 )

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
        """Return counts of S, E, I, R and total N at current time."""

        S = sum(1 for b in self.alive_bats() if b.state == "S")
        E = sum(1 for b in self.alive_bats() if b.state == "E")
        I = sum(1 for b in self.alive_bats() if b.state == "I")
        R = sum(1 for b in self.alive_bats() if b.state == "R")

        return {
            "t": self.t,
            "S": float(S),
            "E": float(E),
            "I": float(I),
            "R": float(R),
            "N": float(self.population_size()),
        }

    # ------------------------------------------------------------------
    # Utility: Poisson sampler
    # ------------------------------------------------------------------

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

#%%

# ---------------------------------------------------------------------------
# Usage for 1 run
# ---------------------------------------------------------------------------

if __name__ == "__main__":

    # Initialise simulation
    sim = SEIRSimulation()

    # Seed a few initial infections
    for i in range(1):
        sim.bats[i].state = "I"
        sim.bats[i].infection_age = 0.0
        sim.bats[i].strain_age = 0.0
        sim.bats[i].strain_id = 0
        sim.next_strain_id = 0

    # Run simulation for one year (365 time units)
    summaries = sim.run(t_max=2*365.0)

    # Print every 30th time step
    for s in summaries[::30]:
        print(
            f"t={s['t']:.1f}, S={s['S']}, E={s['E']}, I={s['I']}, R={s['R']}, N={s['N']}"
        )
     
#%%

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
            sim.bats[i].strain_age = 1.0     # matches nuI = 1 in R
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

plt.plot(times, S, label="Susceptible (S)", linewidth=2)
plt.plot(times, E, label="Exposed (E)", linewidth=2)
plt.plot(times, I, label="Infectious (I)", linewidth=2)
plt.plot(times, R, label="Recovered (R)", linewidth=2)

plt.xlabel("Time")
plt.ylabel("Number of bats")
plt.title("SEIR Dynamics in Bat Population")
plt.legend()
plt.grid(True)

plt.tight_layout()
plt.show()

plt.savefig("seir_plot.png", dpi=300, bbox_inches="tight")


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
plt.savefig("transmission_tree.png", dpi=300, bbox_inches="tight")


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
plt.savefig("strain_tree.png", dpi=300, bbox_inches="tight")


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

plt.savefig("strain_lineage_time.png", dpi=300, bbox_inches="tight")
