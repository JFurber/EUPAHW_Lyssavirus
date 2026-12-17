# -*- coding: utf-8 -*-
"""
Wolf SEIR model on a grid
- Natural death
- Carrying capacity
- 30-tick incubation (Exposed) before Infectious
- Continuous movement
- Roosting behavior (leave at start, return at tick 90)
"""

import random
import math
import matplotlib.pyplot as plt
import matplotlib.animation as animation

# -------------------- Parameters --------------------
INITIAL_WOLVES = 20
WORLD_SIZE = 20

# Roost settings
ROOST_CENTER = (WORLD_SIZE / 2, WORLD_SIZE / 2)  # central roost
ROOST_SIZE = 2.0                                 # size of starting box

# Demography
WOLF_REPRODUCE = 2            # percent per tick
WOLF_NATURAL_DEATH = 0.01     # probability per tick (all states)
WOLF_CARRYING_CAPACITY = 150  # max wolves allowed

# Disease (SEIR)
INCUBATION_TICKS = 30         # E -> I after this many ticks
DISEASE_SPREAD_CHANCE = 0.10  # per-tick chance to infect an S nearby (I only)
DISEASE_DEATH_CHANCE = 0.02   # per-tick death chance for I
DISEASE_RECOVER_CHANCE = 0.01 # per-tick recovery chance for I

# Offspring status (usually newborns start Susceptible)
OFFSPRING_STATUS = "S"

# -------------------- Agent --------------------
class Wolf:
    def __init__(self, x, y, status="S", inc_timer=0):
        self.x = x
        self.y = y
        self.status = status   # {"S","E","I","R","dead"}
        self.inc_timer = inc_timer

    def move(self, tick):
        step_size = 0.5
        cx, cy = ROOST_CENTER

        if tick < 45:
            # Leave roost (outward drift + jitter)
            dx = random.uniform(-step_size, step_size)
            dy = random.uniform(-step_size, step_size)
            # vx and vy gives them a gentle drift outward from the roost
            vx = (self.x - cx) * 0.02
            vy = (self.y - cy) * 0.02
            self.x += dx + vx
            self.y += dy + vy

        else:
            # Return to roost
            # Biased random walk toward roost
            cx, cy = ROOST_CENTER
            dir_x = cx - self.x
            dir_y = cy - self.y
            dist = math.hypot(dir_x, dir_y)
            if dist > 0:
                dir_x /= dist
                dir_y /= dist

            dx = random.uniform(-step_size, step_size) + 0.4 * dir_x
            dy = random.uniform(-step_size, step_size) + 0.4 * dir_y

        self.x += dx
        self.y += dy

        # Keep inside world bounds
        if self.x < 0: self.x = -self.x
        if self.y < 0: self.y = -self.y
        if self.x > WORLD_SIZE: self.x = 2*WORLD_SIZE - self.x
        if self.y > WORLD_SIZE: self.y = 2*WORLD_SIZE - self.y

    def step(self, wolf_list, tick):
        # movement
        self.move(tick) # pass the time value into each step so they know whether it is before or after time to return to roost

        # natural death
        if random.random() < WOLF_NATURAL_DEATH:
            self.status = "dead"
            return False

        # disease progression + transmission
        self.disease_progress_and_transmit(wolf_list)
        if self.status == "dead":
            return False

        # reproduction
        if len(wolf_list) < WOLF_CARRYING_CAPACITY:
            self.reproduce(wolf_list)

        return True

    def reproduce(self, wolf_list):
        if random.random() * 100 < WOLF_REPRODUCE:
            wolf_list.append(Wolf(self.x, self.y, status=OFFSPRING_STATUS))

    def infect(self, other):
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
                self.status = "S"
                return

            # transmit to susceptibles within small radius
            for w in wolf_list:
                if w is not self and w.status == "S":
                    dist = math.hypot(self.x - w.x, self.y - w.y)
                    if dist < 1.0:
                        self.infect(w)

# -------------------- Simulation core --------------------
def setup():
    cx, cy = ROOST_CENTER
    wolves = [Wolf(
                cx + random.uniform(-ROOST_SIZE/2, ROOST_SIZE/2),
                cy + random.uniform(-ROOST_SIZE/2, ROOST_SIZE/2),
                status="I" if i < 5 else "S")
              for i in range(INITIAL_WOLVES)]
    return wolves

def step(wolves, tick):
    if not wolves:
        return False
    wolves[:] = [w for w in wolves if w.step(wolves, tick)]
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
    cont = step(wolves, frame)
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
    
    # Draw the roost as a rectangle
    cx, cy = ROOST_CENTER
    roost_x = cx - ROOST_SIZE/2
    roost_y = cy - ROOST_SIZE/2
    rect = plt.Rectangle((roost_x, roost_y), ROOST_SIZE, ROOST_SIZE,
                         fill=False, edgecolor="blue", linewidth=2, linestyle="--")
    ax.add_patch(rect)

    #Wolves
    colors = []
    for w in wolves:
        if w.status == "I":
            colors.append("red")
        elif w.status == "E":
            colors.append("orange")
        elif w.status == "R":
            colors.append("gray")
        else:
            colors.append("black")
    ax.scatter([w.x for w in wolves], [w.y for w in wolves], c=colors, s=30)

    ax.set_xlim(0, WORLD_SIZE)
    ax.set_ylim(0, WORLD_SIZE)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Tick {frame} | Wolves: {len(wolves)} / {WOLF_CARRYING_CAPACITY}")

anim = animation.FuncAnimation(fig, update, frames=400, interval=150, repeat=False)
plt.show()

#%%
# -------------------- Plots after animation --------------------
plt.figure(figsize=(9,5))
plt.plot(ticks, wolf_s_history, label="Susceptible (S)", color="black")
plt.plot(ticks, wolf_e_history, label="Exposed (E)", color="orange")
plt.plot(ticks, wolf_i_history, label="Infectious (I)", color="red")
plt.plot(ticks, wolf_r_history, label="Recovered (R)", color="blue")
plt.xlabel("Ticks"); plt.ylabel("Wolves")
plt.title(f"Wolf SEIR dynamics (incubation={INCUBATION_TICKS} ticks)")
plt.legend()
plt.show()
