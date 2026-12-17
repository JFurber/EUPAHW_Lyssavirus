#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Bat SEIS model on a grid
- Natural death
- Carrying capacity
- 30-tick incubation (Exposed) before Infectious
- Continuous movement
- Roosting behavior (sine behaviour leave at positive, return at negative)
"""

import random
import math
import matplotlib.pyplot as plt
import matplotlib.animation as animation

# -------------------- Parameters --------------------
INITIAL_BATS = 20
WORLD_SIZE = 100

# Roost settings
ROOST_CENTER = (WORLD_SIZE / 2, WORLD_SIZE / 2)  # central roost
ROOST_SIZE = 15.0                                 # size of starting box

# Demography
BAT_REPRODUCE = 0.1            # percent per tick
BAT_NATURAL_DEATH = 0.001     # probability per tick (all states)
BAT_CARRYING_CAPACITY = 150  # max bats allowed

# Disease (SEIR)
ticks_per_day = 60   # adjust to speed up/slow down the day/night cycle
INCUBATION_TICKS = 30   * ticks_per_day       # E -> I after this many ticks
DISEASE_SPREAD_CHANCE = 0.10  # per-tick chance to infect an S nearby (I only)
DISEASE_DEATH_CHANCE = 0.02   # per-tick death chance for I
DISEASE_RECOVER_CHANCE = 0.01 # per-tick recovery chance for I

# Offspring status (usually newborns start Susceptible)
OFFSPRING_STATUS = "S"

# -------------------- Agent --------------------
class Bat:
    def __init__(self, x, y, status="S", inc_timer=0):
        self.x = x
        self.y = y
        self.status = status   # {"S","E","I","R","dead"}
        self.inc_timer = inc_timer

    def move(self, tick):
        step_size = 5.0
        cx, cy = ROOST_CENTER
        roost_x = cx - ROOST_SIZE / 2
        roost_y = cy - ROOST_SIZE / 2

        # one sine cycle = 1 day
        # ticks_per_day = 100   # adjust this
        phase = math.sin(2 * math.pi * tick / ticks_per_day)

        if phase > 0:
            # ----------------------
            # NIGHT: stochastic wandering (pure random walk)
            # ----------------------
            dx = random.uniform(-step_size, step_size)
            dy = random.uniform(-step_size, step_size)
            self.x += dx
            self.y += dy

        else:
            # ----------------------
            # DAY: force bats back into roost
            # ----------------------
            if not (roost_x <= self.x <= roost_x + ROOST_SIZE and
                    roost_y <= self.y <= roost_y + ROOST_SIZE):

                # move directly toward roost center
                dir_x = cx - self.x
                dir_y = cy - self.y
                dist = math.hypot(dir_x, dir_y)
                if dist > 0:
                    dir_x /= dist
                    dir_y /= dist

                # strong deterministic pull back, plus small jitter
                dx = 2.0 * dir_x + random.uniform(-0.2, 0.2)
                dy = 2.0 * dir_y + random.uniform(-0.2, 0.2)
                self.x += dx
                self.y += dy
            else:
                # once inside, stay put with only tiny jitter
                self.x += random.uniform(-0.2, 0.2)
                self.y += random.uniform(-0.2, 0.2)

        # ----------------------
        # Keep inside world bounds
        # ----------------------
        if self.x < 0: self.x = -self.x
        if self.y < 0: self.y = -self.y
        if self.x > WORLD_SIZE: self.x = 2 * WORLD_SIZE - self.x
        if self.y > WORLD_SIZE: self.y = 2 * WORLD_SIZE - self.y



    def step(self, bat_list, tick):
        # movement
        self.move(tick) # pass the time value into each step so they know whether it is before or after time to return to roost

        # natural death
        if random.random() < BAT_NATURAL_DEATH:
            self.status = "dead"
            return False

        # disease progression + transmission
        self.disease_progress_and_transmit(bat_list)
        if self.status == "dead":
            return False

        # reproduction
        if len(bat_list) < BAT_CARRYING_CAPACITY:
            self.reproduce(bat_list)

        return True

    def reproduce(self, bat_list):
        if random.random() * 100 < BAT_REPRODUCE:
            bat_list.append(Bat(self.x, self.y, status=OFFSPRING_STATUS))

    def infect(self, other):
        if other.status == "S" and random.random() < DISEASE_SPREAD_CHANCE:
            other.status = "E"
            other.inc_timer = INCUBATION_TICKS

    def disease_progress_and_transmit(self, bat_list):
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
                self.status = "S" # return to susceptible, rather than recovered - could change to R
                return

            # transmit to susceptibles within small radius
            for w in bat_list:
                if w is not self and w.status == "S":
                    dist = math.hypot(self.x - w.x, self.y - w.y)
                    if dist < 1.0:
                        self.infect(w)

# -------------------- Simulation core --------------------
def setup():
    cx, cy = ROOST_CENTER
    bats = [Bat(
                cx + random.uniform(-ROOST_SIZE/2, ROOST_SIZE/2), # start within roost
                cy + random.uniform(-ROOST_SIZE/2, ROOST_SIZE/2),
                status="I" if i < 5 else "S") # first 5 bats are infected.
              for i in range(INITIAL_BATS)]
    return bats

def step(bats, tick):
    if not bats:
        return False
    bats[:] = [w for w in bats if w.step(bats, tick)]
    return True

# -------------------- Data recording --------------------
bat_counts = []
bat_s_history = []
bat_e_history = []
bat_i_history = []
bat_r_history = []
ticks = []

# -------------------- Run + Animate --------------------
bats = setup()

fig, ax = plt.subplots(figsize=(6, 6))

def update(frame):
    global bats
    cont = step(bats, frame)
    if not cont:
        anim.event_source.stop()

    # record
    bat_counts.append(len(bats))
    bat_s_history.append(sum(1 for w in bats if w.status == "S"))
    bat_e_history.append(sum(1 for w in bats if w.status == "E"))
    bat_i_history.append(sum(1 for w in bats if w.status == "I"))
    bat_r_history.append(sum(1 for w in bats if w.status == "R"))
    ticks.append(frame)

    # draw
    ax.clear()
    
    # Draw the roost as a rectangle
    cx, cy = ROOST_CENTER
    roost_x = cx - ROOST_SIZE/2
    roost_y = cy - ROOST_SIZE/2
    rect = plt.Rectangle((roost_x, roost_y), ROOST_SIZE, ROOST_SIZE,
                         fill=False, edgecolor="blue", linewidth=2, linestyle="--")
    ax.add_patch(rect)

    #Bats
    colors = []
    for w in bats:
        if w.status == "I":
            colors.append("red")
        elif w.status == "E":
            colors.append("orange")
        elif w.status == "R":
            colors.append("gray")
        else:
            colors.append("black")
    ax.scatter([w.x for w in bats], [w.y for w in bats], c=colors, s=30)

    ax.set_xlim(0, WORLD_SIZE)
    ax.set_ylim(0, WORLD_SIZE)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Tick {frame} | Bats: {len(bats)} / {BAT_CARRYING_CAPACITY}")

anim = animation.FuncAnimation(fig, update, frames=4000, interval=5, repeat=False)
plt.show()

#%%
# -------------------- Plots after animation --------------------
plt.figure(figsize=(9,5))
plt.plot(ticks, bat_s_history, label="Susceptible (S)", color="black")
plt.plot(ticks, bat_e_history, label="Exposed (E)", color="orange")
plt.plot(ticks, bat_i_history, label="Infectious (I)", color="red")
plt.plot(ticks, bat_r_history, label="Recovered (R)", color="blue")
plt.xlabel("Ticks"); plt.ylabel("Bats")
plt.title(f"Bat SEIR dynamics (incubation={INCUBATION_TICKS} ticks)")
plt.legend()
plt.show()
