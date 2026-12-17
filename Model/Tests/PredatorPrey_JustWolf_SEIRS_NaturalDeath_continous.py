# -*- coding: utf-8 -*-
"""
Wolf SEIR model on a grid
- Natural death
- Carrying capacity
- 30-tick incubation (Exposed) before Infectious
- continous movement
"""

import random
import math
import matplotlib.pyplot as plt
import matplotlib.animation as animation

# -------------------- Parameters --------------------
INITIAL_WOLVES = 20
WORLD_SIZE = 10

# Demography
WOLF_REPRODUCE = 2            # percent per tick
WOLF_NATURAL_DEATH = 0.01     # probability per tick (all states)
WOLF_CARRYING_CAPACITY = 150  # max wolves allowed

# Disease (SEIR)
INCUBATION_TICKS = 30         # E -> I after this many ticks
DISEASE_SPREAD_CHANCE = 0.30  # per-tick chance to infect an S on the same cell (I only)
DISEASE_DEATH_CHANCE = 0.02   # per-tick death chance for I
DISEASE_RECOVER_CHANCE = 0.01 # per-tick recovery chance for I

# Offspring status (usually newborns start Susceptible)
OFFSPRING_STATUS = "S"        # "S" is typical; change if you want maternal immunity, etc.

# -------------------- Agent --------------------
class Wolf:
    def __init__(self, x, y, status="S", inc_timer=0):
        self.x = x
        self.y = y
        # status in {"S","E","I","R","dead"}
        self.status = status
        # incubation timer only relevant for E
        self.inc_timer = inc_timer

    def move(self):
        # small continuous step in x,y
        step_size = 0.5  # adjust for speed
        self.x += random.uniform(-step_size, step_size)
        self.y += random.uniform(-step_size, step_size)
    
        # keep inside world (bounce off walls)
        if self.x < 0: self.x = -self.x
        if self.y < 0: self.y = -self.y
        if self.x > WORLD_SIZE: self.x = 2*WORLD_SIZE - self.x
        if self.y > WORLD_SIZE: self.y = 2*WORLD_SIZE - self.y


    def step(self, wolf_list):
        # movement
        self.move()

        # natural death (applies to S/E/I/R)
        if random.random() < WOLF_NATURAL_DEATH:
            self.status = "dead"
            return False

        # disease progression + transmission
        self.disease_progress_and_transmit(wolf_list)
        if self.status == "dead":
            return False

        # reproduction (only if under carrying capacity)
        if len(wolf_list) < WOLF_CARRYING_CAPACITY:
            self.reproduce(wolf_list)

        return True

    def reproduce(self, wolf_list):
        if random.random() * 100 < WOLF_REPRODUCE:
            wolf_list.append(
                Wolf(self.x, self.y, status=OFFSPRING_STATUS)
            )

    def infect(self, other):
        """Attempt to infect a susceptible wolf -> becomes Exposed with full incubation timer."""
        if other.status == "S" and random.random() < DISEASE_SPREAD_CHANCE:
            other.status = "E"
            other.inc_timer = INCUBATION_TICKS

    def disease_progress_and_transmit(self, wolf_list):
        if self.status == "E":
            self.inc_timer -= 1
            if self.inc_timer <= 0:
                self.status = "I"
            return
    
        if self.status == "I":
            if random.random() < DISEASE_DEATH_CHANCE:
                self.status = "dead"
                return
            if random.random() < DISEASE_RECOVER_CHANCE:
                self.status = "R"
                return
    
            # transmit to S within a small radius
            for w in wolf_list:
                if w is not self and w.status == "S":
                    dist = math.hypot(self.x - w.x, self.y - w.y)
                    if dist < 1.0 and random.random() < DISEASE_SPREAD_CHANCE:
                        self.infect(w)


        # S or R do nothing disease-wise this tick
        # ("dead" is handled by caller)

# -------------------- Simulation core --------------------
def setup():
    # initializes the simulation by creating N wolves in random locations, with the first two starting off infectious.
    wolves = [Wolf(random.randrange(WORLD_SIZE), random.randrange(WORLD_SIZE),
                   status="I" if i < 5 else "S")
              for i in range(INITIAL_WOLVES)]
    return wolves

def step(wolves):
    if not wolves:
        return False
    wolves[:] = [w for w in wolves if w.step(wolves)]
    return True

# -------------------- Data recording --------------------
wolf_counts = []
wolf_s_history = []
wolf_e_history = []
wolf_i_history = []
wolf_r_history = []
ticks = []

# -------------------- Run + Animate --------------------
wolves = setup()

fig, ax = plt.subplots(figsize=(6, 6))

def update(frame):
    global wolves
    cont = step(wolves)
    if not cont:
        anim.event_source.stop()

    # record
    wolf_counts.append(len(wolves))
    wolf_s_history.append(sum(1 for w in wolves if w.status == "S"))
    wolf_e_history.append(sum(1 for w in wolves if w.status == "E"))
    wolf_i_history.append(sum(1 for w in wolves if w.status == "I"))
    wolf_r_history.append(sum(1 for w in wolves if w.status == "R"))
    ticks.append(frame)

    # draw
    ax.clear()
    colors = []
    for w in wolves:
        if w.status == "I":
            colors.append("red")      # Infectious
        elif w.status == "E":
            colors.append("orange")   # Exposed (incubating)
        elif w.status == "R":
            colors.append("gray")     # Recovered
        else:
            colors.append("black")    # Susceptible
    ax.scatter([w.x for w in wolves], [w.y for w in wolves], c=colors, s=30)

    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Tick {frame} | Wolves: {len(wolves)} / {WOLF_CARRYING_CAPACITY}")

anim = animation.FuncAnimation(fig, update, frames=400, interval=150, repeat=False)
plt.show()

#%%
# -------------------- Plots after animation --------------------
# SEIR curves
plt.figure(figsize=(9,5))
plt.plot(ticks, wolf_s_history, label="Susceptible (S)", color="black")
plt.plot(ticks, wolf_e_history, label="Exposed (E)", color="orange")
plt.plot(ticks, wolf_i_history, label="Infectious (I)", color="red")
plt.plot(ticks, wolf_r_history, label="Recovered (R)", color="blue")
plt.xlabel("Ticks"); plt.ylabel("Wolves")
plt.title(f"Wolf SEIR dynamics (incubation={INCUBATION_TICKS} ticks)")
plt.legend()
plt.show()
