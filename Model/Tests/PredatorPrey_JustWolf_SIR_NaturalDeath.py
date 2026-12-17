# -*- coding: utf-8 -*-
"""
Wolf SIR model on a grid with natural death + carrying capacity
"""

import random
import matplotlib.pyplot as plt
import matplotlib.animation as animation

# Global parameters
INITIAL_WOLVES = 20
WORLD_SIZE = 20

# Wolf reproduction & natural death
WOLF_REPRODUCE = 2          # percent chance per tick
WOLF_NATURAL_DEATH = 0.01   # probability per tick of natural death
WOLF_CARRYING_CAPACITY = 150  # maximum wolves allowed

# Disease parameters
DISEASE_SPREAD_CHANCE = 0.3   # chance per tick to infect another wolf on same patch
DISEASE_DEATH_CHANCE = 0.02   # chance per tick an infected wolf dies
DISEASE_RECOVER_CHANCE = 0.01 # chance per tick to recover


class Wolf:
    def __init__(self, x, y, status="S"):
        self.x = x
        self.y = y
        self.status = status  # "S"=susceptible, "I"=infected, "R"=recovered, "dead"=removed

    def move(self):
        self.x = (self.x + random.choice([-1, 0, 1])) % WORLD_SIZE
        self.y = (self.y + random.choice([-1, 0, 1])) % WORLD_SIZE

    def step(self, wolf_list):
        self.move()

        # Natural death
        if random.random() < WOLF_NATURAL_DEATH:
            self.status = "dead"
            return False

        # Disease progression
        self.disease_progress(wolf_list)

        if self.status == "dead":
            return False

        # Reproduction only if below carrying capacity
        if len(wolf_list) < WOLF_CARRYING_CAPACITY:
            self.reproduce(wolf_list)

        return True

    def reproduce(self, wolf_list):
        if random.random() * 100 < WOLF_REPRODUCE:
            wolf_list.append(Wolf(self.x, self.y, status=self.status))

    def disease_progress(self, wolf_list):
        """Handle infection, death, recovery, and transmission."""
        if self.status == "I":
            if random.random() < DISEASE_DEATH_CHANCE:
                self.status = "dead"
                return
            if random.random() < DISEASE_RECOVER_CHANCE:
                self.status = "R"
                return
            # Spread infection
            for w in wolf_list:
                if w is not self and w.x == self.x and w.y == self.y and w.status == "S":
                    if random.random() < DISEASE_SPREAD_CHANCE:
                        w.status = "I"


def setup():
    wolf_list = [Wolf(random.randrange(WORLD_SIZE),
                      random.randrange(WORLD_SIZE),
                      status="I" if i < 2 else "S")  # start with 2 infected
                 for i in range(INITIAL_WOLVES)]
    return wolf_list


def step(wolf_list):
    if not wolf_list:
        return False
    wolf_list[:] = [w for w in wolf_list if w.step(wolf_list)]
    return True


# Data recording
wolf_counts = []
wolf_s_history = []
wolf_i_history = []
wolf_r_history = []
ticks = []

# Setup
wolves = setup()

fig, ax = plt.subplots(figsize=(6, 6))

def update(frame):
    global wolves
    cont = step(wolves)
    if not cont:
        anim.event_source.stop()

    # record data
    wolf_counts.append(len(wolves))
    wolf_s_history.append(sum(1 for w in wolves if w.status == "S"))
    wolf_i_history.append(sum(1 for w in wolves if w.status == "I"))
    wolf_r_history.append(sum(1 for w in wolves if w.status == "R"))
    ticks.append(frame)

    # draw world
    ax.clear()
    wolf_colors = []
    for w in wolves:
        if w.status == "I":
            wolf_colors.append("red")
        elif w.status == "R":
            wolf_colors.append("gray")
        else:
            wolf_colors.append("black")
    ax.scatter([w.x for w in wolves], [w.y for w in wolves], c=wolf_colors, s=30)

    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Tick {frame} | Wolves: {len(wolves)} / {WOLF_CARRYING_CAPACITY}")

anim = animation.FuncAnimation(fig, update, frames=300, interval=200, repeat=False)
plt.show()

#%%
# After animation: plot SIR curves
plt.figure(figsize=(8,5))
plt.plot(ticks, wolf_s_history, label="Susceptible", color="black")
plt.plot(ticks, wolf_i_history, label="Infected", color="red")
plt.plot(ticks, wolf_r_history, label="Recovered", color="blue")
plt.xlabel("Ticks")
plt.ylabel("Wolf population")
plt.title("Wolf disease dynamics (SIR + natural death + carrying capacity)")
plt.legend()
plt.show()
