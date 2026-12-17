#%% Require mesa to be version 2.3.2 to work with this example
import mesa
print(mesa.__version__)

# import sys
# !{sys.executable} -m pip install mesa==2.3.2

#%% Define Agent class

from mesa import Agent
#Initial definition of Rabbit and fox agent
class Rabbit(Agent):
    def __init__(self, unique_id, model):
        super().__init__(unique_id, model)

    def step(self):
        pass

class Fox(Agent):
    def __init__(self, unique_id, model):
        super().__init__(unique_id, model)

    def step(self):
        pass

#%% Define Environment class
from mesa.space import MultiGrid

class Environment(MultiGrid):
    def __init__(self, width, height):
        super().__init__(width, height, torus=True)

    def place_agents(self):
        pass

# %% Define Model class - inherits from the Model class. 

from mesa import Model
from mesa.time import RandomActivation

class PredatorPrey(Model):
    def __init__(self, width, height, num_rabbits, num_foxes):
        self.schedule = RandomActivation(self) #initialises the random schedule
        self.grid = Environment(width, height) #initialises the grid
        self.num_rabbits = num_rabbits #initialises the number of rabbits
        self.num_foxes = num_foxes #initialises the number of foxes
        self.place_agents()

    def place_agents(self):
        pass

    def step(self):
        self.schedule.step()

# %%
import random

#updated version

class Rabbit(Agent):
    def __init__(self, unique_id, model):
        super().__init__(unique_id, model)

    def move(self): # gets the neighbourhood around the rabbit's current position and randomly chooses a new positions
        possible_moves = self.model.grid.get_neighborhood(
            self.pos,
            moore=True,
            include_center=False
        )
        new_position = random.choice(possible_moves)

        self.model.grid.move_agent(self, new_position)

    def step(self): # calls the move method
        self.move()

class Fox(Agent):
    def __init__(self, unique_id, model):
        super().__init__(unique_id, model)
        self.energy = 10

    def move(self): # gets the neighbourhood around the fox's current position and randomly chooses a new positions
        possible_moves = self.model.grid.get_neighborhood(
            self.pos,
            moore=True,
            include_center=False
        )
        new_position = random.choice(possible_moves)

        self.energy -= 1
        if self.model.grid[new_position][0] is not None:
            prey = self.model.grid[new_position][0]
            if isinstance(prey, Rabbit):
                self.energy += 10 # if fox moves onto a cell with a rabbit, it eats the rabbit and gains 10 energy
                self.model.grid.move_agent(prey, (-1, -1))
            else:
                pass

        if self.energy <= 0:
            self.model.grid.move_agent(self, (-1, -1)) #If the fox's energy falls to 0 or below, it dies

    def step(self):
        self.move()

# %% Run the Model
# Create it with a 10x10 grid, 10 rabbits, and 3 foxes. Run for 100 steps.
import matplotlib.pyplot as plt

model = PredatorPrey(10, 10, 10, 3)

# Before your simulation loop
# rabbit_counts = []
# fox_counts = []
for i in range(100):
    model.step()
    num_rabbits = model.num_rabbits
    num_foxes = model.num_foxes
    print(f"Step {i}: Rabbits = {num_rabbits}, Foxes = {num_foxes}")

# After the simulation loop
# plt.plot(rabbit_counts, label="Rabbits")
# plt.plot(fox_counts, label="Foxes")
# plt.xlabel("Step")
# plt.ylabel("Count")
# plt.legend()
# plt.show()
# %%
