# -*- coding: utf-8 -*-
"""
Sheep, Wolf and Grass ABM from NetLogo

Patch = environment
Sheep & Wolf = agents with rules
setup() builds the world
step() advances one tick
update() runs one step + redraws world

"""
import random
import matplotlib.pyplot as plt
import matplotlib.animation as animation

# Global parameters
INITIAL_SHEEP = 50
INITIAL_WOLVES = 3
SHEEP_GAIN_FROM_FOOD = 4
WOLF_GAIN_FROM_FOOD = 20
SHEEP_REPRODUCE = 4  # percent
WOLF_REPRODUCE = 5   # percent
GRASS_REGROWTH_TIME = 30
MODEL_VERSION = "sheep-wolves-grass"  # or "sheep-wolves"

WORLD_SIZE = 10 #the grid size (50×50).
MAX_SHEEP = 30000 #prevents infinite sheep growth if wolves die out.

# Disease parameters (for wolves)
DISEASE_SPREAD_CHANCE = 0.5   # chance per tick to infect another wolf on same patch
DISEASE_DEATH_CHANCE = 0.05   # chance per tick an infected wolf dies
DISEASE_RECOVER_CHANCE = 0.01 # chance per tick to recover (set 0 if always fatal)


class Patch:
    """
    Each cell in the grid is a Patch.
    It can be green (grass) or brown (bare soil).
    If it’s brown, it has a countdown timer before grass regrows.
    """
    def __init__(self):
        if MODEL_VERSION == "sheep-wolves-grass":
            self.pcolor = random.choice(["green", "brown"])
            self.countdown = GRASS_REGROWTH_TIME if self.pcolor == "green" else random.randrange(GRASS_REGROWTH_TIME)
        else:
            self.pcolor = "green"
            self.countdown = 0

    def grow_grass(self):
        """
        Each tick, brown patches reduce their countdown.
        When it hits 0, they turn green again.
        """
        if self.pcolor == "brown":
            if self.countdown <= 0:
                self.pcolor = "green"
                self.countdown = GRASS_REGROWTH_TIME
            else:
                self.countdown -= 1


class Animal:
    def __init__(self, x, y, energy):
        """
        All animals have a position (x, y) and an energy level.
        """
        self.x = x
        self.y = y
        self.energy = energy

    def move(self):
        """
        Animals move randomly one step in any direction.
        "% WORLD_SIZE" makes the world wrap around (toroidal grid).
        """
        self.x = (self.x + random.choice([-1, 0, 1])) % WORLD_SIZE
        self.y = (self.y + random.choice([-1, 0, 1])) % WORLD_SIZE


class Sheep(Animal): # subclass of Animal
    def step(self, patches, sheep_list):
        """
        Each tick, sheep move, lose energy, eat grass if available, possibly die, and maybe reproduce.
        Returns True if still alive, False if dead.
        """
        self.move()
        if MODEL_VERSION == "sheep-wolves-grass":
            self.energy -= 1
            self.eat_grass(patches)
            if self.energy < 0:
                return False
        self.reproduce(sheep_list)
        return True

    def eat_grass(self, patches):
        """
        If the sheep is on a green patch, it eats the grass: patch becomes brown, sheep gains energy.
        """
        patch = patches[self.x][self.y]
        if patch.pcolor == "green":
            patch.pcolor = "brown"
            patch.countdown = GRASS_REGROWTH_TIME
            self.energy += SHEEP_GAIN_FROM_FOOD

    def reproduce(self, sheep_list):
        """
        Sheep reproduce randomly.
        Energy is split between parent and offspring.
        """
        if random.random() * 100 < SHEEP_REPRODUCE:
            self.energy //= 2
            sheep_list.append(Sheep(self.x, self.y, self.energy))


class Wolf(Animal): # subclass of Animal
    def __init__(self, x, y, energy, status="S"):
        super().__init__(x, y, energy)
        self.status = status  # "S"=susceptible, "I"=infected, "R"=recovered

    def step(self, sheep_list, wolf_list):
        self.move()
        self.energy -= 1

        # Disease dynamics first
        self.disease_progress(wolf_list)

        # If wolf died from disease or starvation, remove it
        if self.energy < 0 or self.status == "dead":
            return False

        # Normal predator behavior
        self.eat_sheep(sheep_list)
        self.reproduce(wolf_list)
        return True

    def eat_sheep(self, sheep_list):
        """Wolf eats sheep if they are on the same patch."""
        candidates = [s for s in sheep_list if s.x == self.x and s.y == self.y]
        if candidates:
            prey = random.choice(candidates)
            sheep_list.remove(prey)
            self.energy += WOLF_GAIN_FROM_FOOD

    def reproduce(self, wolf_list):
        if random.random() * 100 < WOLF_REPRODUCE:
            self.energy //= 2
            wolf_list.append(Wolf(self.x, self.y, self.energy, status=self.status))

    def disease_progress(self, wolf_list):
        """Handle infection, death, recovery, and transmission."""
        if self.status == "I":  # infected
            # Chance to die
            if random.random() < DISEASE_DEATH_CHANCE:
                self.status = "dead"
                return

            # Chance to recover
            if random.random() < DISEASE_RECOVER_CHANCE:
                self.status = "R"
                return

            # Spread to other wolves in the same cell
            for w in wolf_list:
                if w is not self and w.x == self.x and w.y == self.y and w.status == "S":
                    if random.random() < DISEASE_SPREAD_CHANCE:
                        w.status = "I"


def setup():
    patches = [[Patch() for _ in range(WORLD_SIZE)] for _ in range(WORLD_SIZE)] # Creates a 2D grid of Patch objects.
    sheep_list = [Sheep(random.randrange(WORLD_SIZE), random.randrange(WORLD_SIZE),
                        random.randrange(2 * SHEEP_GAIN_FROM_FOOD))
                  for _ in range(INITIAL_SHEEP)] # Creates the initial sheep at random positions with random energy.
    wolf_list = [Wolf(random.randrange(WORLD_SIZE),
                  random.randrange(WORLD_SIZE),
                  random.randrange(2 * WOLF_GAIN_FROM_FOOD),
                  status="I" if i < 3 else "S")  # infect 3 wolves initially
             for i in range(INITIAL_WOLVES)]
    return patches, sheep_list, wolf_list # Returns everything to start the simulation.


def step(patches, sheep_list, wolf_list):
    if not sheep_list and not wolf_list:
        return False # If no animals left, stop.
    if not wolf_list and len(sheep_list) > MAX_SHEEP:
        print("The sheep have inherited the earth!")
        return False 

    sheep_list[:] = [s for s in sheep_list if s.step(patches, sheep_list)] # Updates all sheep and wolves. Keeps only the survivors.
    wolf_list[:] = [w for w in wolf_list if w.step(sheep_list, wolf_list)]

    if MODEL_VERSION == "sheep-wolves-grass": # If grass model is on, regrow patches.
        for row in patches:
            for patch in row:
                patch.grow_grass()

    return True # Simulation continues.


# define lists to keep count
sheep_counts = []
wolf_counts = []
ticks = []
wolf_s_history = []
wolf_i_history = []
wolf_r_history = []

# Visualization
patches, sheep, wolves = setup()

fig, ax = plt.subplots(figsize=(6, 6)) # Set up the world and figure for plotting.

def update(frame):
    global patches, sheep, wolves
    cont = step(patches, sheep, wolves)
    if not cont:
        anim.event_source.stop()
        
    # record data each frame
    sheep_counts.append(len(sheep))
    wolf_counts.append(len(wolves))
    ticks.append(frame)
    
    # --- draw only the world (no graph here for population) ---
    grid = [[1 if patches[x][y].pcolor == "green" else 0 for y in range(WORLD_SIZE)] for x in range(WORLD_SIZE)]
    ax.clear()
    ax.imshow(grid, cmap="Greens", origin="lower")

    wolf_colors = []
    for w in wolves:
        if w.status == "I":
            wolf_colors.append("red")
        elif w.status == "R":
            wolf_colors.append("gray")
        else:
            wolf_colors.append("black")
            

    # inside update or step loop
    wolf_s_history.append(sum(1 for w in wolves if w.status == "S"))
    wolf_i_history.append(sum(1 for w in wolves if w.status == "I"))
    wolf_r_history.append(sum(1 for w in wolves if w.status == "R"))

    # Plot animals
    ax.scatter([s.x for s in sheep], [s.y for s in sheep], c="white", s=10, edgecolors="black")
    ax.scatter([w.x for w in wolves], [w.y for w in wolves], c=wolf_colors, s=20)
    # ax.scatter([w.x for w in wolves], [w.y for w in wolves], c="black", s=20)


    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Tick {frame} | Sheep: {len(sheep)} Wolves: {len(wolves)}") # Shows the current tick and populations in the title.

anim = animation.FuncAnimation(fig, update, frames=200, interval=500, repeat=False) 
plt.show()
#%%

# after animation window is closed, plot population history
plt.figure(figsize=(8, 5))
plt.plot(ticks, sheep_counts, color="green", label="Sheep")
plt.plot(ticks, wolf_counts, color="black", label="Wolves")
plt.xlabel("Ticks")
plt.ylabel("Population")
plt.title("Population Dynamics After Simulation")
plt.legend()
plt.show()


#%%

# Plot disease curves for wolves
plt.figure(figsize=(8,5))
plt.plot(wolf_s_history, label="Susceptible wolves", color="black")
plt.plot(wolf_i_history, label="Infected wolves", color="red")
# plt.plot(wolf_r_history, label="Recovered wolves", color="blue")
plt.xlabel("Ticks")
plt.ylabel("Wolf population")
plt.title("Wolf disease dynamics over time")
plt.legend()
plt.show()