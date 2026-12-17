# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""
import random
import matplotlib.pyplot as plt
import matplotlib.animation as animation

# Global parameters
INITIAL_SHEEP = 100
INITIAL_WOLVES = 50
SHEEP_GAIN_FROM_FOOD = 4
WOLF_GAIN_FROM_FOOD = 20
SHEEP_REPRODUCE = 4  # percent
WOLF_REPRODUCE = 5   # percent
GRASS_REGROWTH_TIME = 30
MODEL_VERSION = "sheep-wolves-grass"  # or "sheep-wolves"

WORLD_SIZE = 50 #the grid size (50×50).
MAX_SHEEP = 30000 #prevents infinite sheep growth if wolves die out.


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


class Sheep(Animal):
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


class Wolf(Animal):
    def step(self, sheep_list, wolf_list):
        self.move()
        self.energy -= 1
        self.eat_sheep(sheep_list)
        if self.energy < 0:
            return False
        self.reproduce(wolf_list)
        return True

    def eat_sheep(self, sheep_list):
        candidates = [s for s in sheep_list if s.x == self.x and s.y == self.y]
        if candidates:
            prey = random.choice(candidates)
            sheep_list.remove(prey)
            self.energy += WOLF_GAIN_FROM_FOOD

    def reproduce(self, wolf_list):
        if random.random() * 100 < WOLF_REPRODUCE:
            self.energy //= 2
            wolf_list.append(Wolf(self.x, self.y, self.energy))


def setup():
    patches = [[Patch() for _ in range(WORLD_SIZE)] for _ in range(WORLD_SIZE)]
    sheep_list = [Sheep(random.randrange(WORLD_SIZE), random.randrange(WORLD_SIZE),
                        random.randrange(2 * SHEEP_GAIN_FROM_FOOD))
                  for _ in range(INITIAL_SHEEP)]
    wolf_list = [Wolf(random.randrange(WORLD_SIZE), random.randrange(WORLD_SIZE),
                      random.randrange(2 * WOLF_GAIN_FROM_FOOD))
                 for _ in range(INITIAL_WOLVES)]
    return patches, sheep_list, wolf_list


def step(patches, sheep_list, wolf_list):
    if not sheep_list and not wolf_list:
        return False
    if not wolf_list and len(sheep_list) > MAX_SHEEP:
        print("The sheep have inherited the earth!")
        return False

    sheep_list[:] = [s for s in sheep_list if s.step(patches, sheep_list)]
    wolf_list[:] = [w for w in wolf_list if w.step(sheep_list, wolf_list)]

    if MODEL_VERSION == "sheep-wolves-grass":
        for row in patches:
            for patch in row:
                patch.grow_grass()

    return True


# Visualization
patches, sheep, wolves = setup()

fig, ax = plt.subplots(figsize=(6, 6))

def update(frame):
    global patches, sheep, wolves
    cont = step(patches, sheep, wolves)
    if not cont:
        anim.event_source.stop()

    grid = [[1 if patches[x][y].pcolor == "green" else 0 for y in range(WORLD_SIZE)] for x in range(WORLD_SIZE)]
    ax.clear()
    ax.imshow(grid, cmap="Greens", origin="lower")

    # Plot animals
    ax.scatter([s.x for s in sheep], [s.y for s in sheep], c="white", s=10, edgecolors="black")
    ax.scatter([w.x for w in wolves], [w.y for w in wolves], c="black", s=20)

    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"Tick {frame} | Sheep: {len(sheep)} Wolves: {len(wolves)}")

anim = animation.FuncAnimation(fig, update, frames=200, interval=200, repeat=False)
plt.show()
