#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Bat SEI model
- Natural death
- Carrying capacity
- 30-tick incubation (Exposed) before Infectious
- Continuous movement
- Roosting behavior (sine behaviour leave at positive, return at negative)
- 'Gate' on the roost
- ' maturity' of the bats -
- Mutation dynamics
"""

import random
import math
import matplotlib.pyplot as plt
import matplotlib.animation as animation
import pandas as pd

# -------------------- Parameters --------------------
INITIAL_BATS = 10
WORLD_SIZE = 6000

# Roost settings
ROOST_CENTER = (WORLD_SIZE / 2, WORLD_SIZE / 2)  # central roost
ROOST_SIZE = 9.15                                 # size of starting box

# Demography
# BAT_REPRODUCE = 0.1            # percent per tick
BAT_NATURAL_DEATH = 0.000001     # probability per tick (all states)
BAT_CARRYING_CAPACITY = 150  # max bats allowed


# -------------------- Timekeeping --------------------
TICKS_PER_DAY = int(1440/2)
DAYS_PER_YEAR = 365
MONTH_LENGTHS = [31,28,31,30,31,30,31,31,30,31,30,31]

def get_time(tick):
    day_of_year = (tick // TICKS_PER_DAY) % DAYS_PER_YEAR
    minute_of_day = tick % TICKS_PER_DAY
    
    # sine curve for daylight (0 = midnight, 1 = noon)
    light = 0.5 * (math.sin(2*math.pi*minute_of_day/TICKS_PER_DAY - math.pi/2) + 1)
    
    # month + day in month
    m = 1
    d = day_of_year
    for ml in MONTH_LENGTHS:
        if d < ml:
            break
        d -= ml
        m += 1
    
    return {
        "minute": minute_of_day,
        "day_of_year": day_of_year,
        "month": m,
        "day_in_month": d+1,
        "light": light
    }

# Age & Lifespan
YEARS_TO_TICKS = TICKS_PER_DAY * DAYS_PER_YEAR
MAX_LIFESPAN_YEARS = 19

# -------------------- Timekeeping --------------------
# Disease (SEIR)
INCUBATION_TICKS = 30   * TICKS_PER_DAY       # E -> I after this many ticks
DISEASE_SPREAD_CHANCE = 0.10  # per-tick chance to infect an S nearby (I only)
DISEASE_DEATH_CHANCE = 0.0000002   # per-tick death chance for I

# Offspring status (usually newborns start Susceptible)
OFFSPRING_STATUS = "S"


# -------------------- Agent --------------------

next_bat_id = 0

# Define strain properties
class Strain:
    def __init__(self, name, transmission_rate, incubation_ticks, death_rate, mutation_rate):
        self.name = name
        self.transmission_rate = transmission_rate
        self.incubation_ticks = incubation_ticks
        self.death_rate = death_rate
        self.mutation_rate = mutation_rate

# Initial strain
strain_a = Strain(name="A", transmission_rate=0.1, incubation_ticks=30 * TICKS_PER_DAY, 
                  death_rate=0.0000002, mutation_rate=0.0000001)

# Store strains in a dictionary for easy access
strains = {"A": strain_a}


class Bat:
    def __init__(self, x, y, status="S", strain=None, inc_timer=0, age_ticks=0, mature=False, bat_id=None):
        global next_bat_id
        self.id = bat_id if bat_id is not None else next_bat_id
        if bat_id is None:
            next_bat_id += 1
        
        self.x = x
        self.y = y
        self.status = status
        self.strain = strain  # Add strain information
        self.inc_timer = inc_timer
        self.age_ticks = age_ticks
        self.mature = mature
        self.settled = False
        self.inside_ticks = 0

        # Properties for realistic return
        self.has_fed = False
        self.planned_return_tick = None


        # --- Age ---
        self.age_ticks = age_ticks
        avg_life = MAX_LIFESPAN_YEARS * YEARS_TO_TICKS
        self.lifespan_ticks = random.gauss(avg_life, 0.2 * avg_life)
        if self.lifespan_ticks < 0.5 * avg_life:
            self.lifespan_ticks = 0.5 * avg_life

        # --- Maturity ---
        if age_ticks >= 365 * TICKS_PER_DAY:
            self.mature = True
        else:
            self.mature = False


    def move(self, tick):
        # newborn pups (first 21 days) cannot fly
        if self.age_ticks < 21 * TICKS_PER_DAY:
            return  # stay in roost
        
        # movement speeds
        inside_step = 1.0      # slow jitter inside roost
        outside_step = 100.0     # faster flight outside
        sleep_jitter = 0.1     # almost stationary

        cx, cy = ROOST_CENTER
        roost_x = cx - ROOST_SIZE / 2
        roost_y = cy - ROOST_SIZE / 2  

        # Gate on east edge (middle)
        gate_x = roost_x + ROOST_SIZE
        gate_y = cy

        inside_roost = (roost_x <= self.x <= roost_x + ROOST_SIZE and
                        roost_y <= self.y <= roost_y + ROOST_SIZE)

        time_info = get_time(tick)
        light = time_info["light"]
        # NIGHT: bats can leave and return at random times
        if light > 0.5:
            self.settled = False
            self.inside_ticks = 0
            if inside_roost:
                # move toward gate until outside
                dir_x = gate_x - self.x
                dir_y = gate_y - self.y
                dist = math.hypot(dir_x, dir_y)
                if dist > 0:
                    dir_x /= dist
                    dir_y /= dist
                self.x += 1.5 * dir_x + random.uniform(-inside_step, inside_step)
                self.y += 1.5 * dir_y + random.uniform(-inside_step, inside_step)
            else:
                # Add random feeding event if not already fed
                if not self.has_fed and random.random() < 0.05:
                    self.feed(tick)
                # If bat has fed and has a planned return, check if it's time to return
                if self.has_fed and self.planned_return_tick is not None and tick >= self.planned_return_tick:
                    # move toward the gate to return
                    dir_x = gate_x - self.x
                    dir_y = gate_y - self.y
                    dist = math.hypot(dir_x, dir_y)
                    if dist > 0:
                        dir_x /= dist
                        dir_y /= dist
                    self.x += 8.0 * dir_x + random.uniform(-outside_step*0.05, outside_step*0.05)
                    self.y += 8.0 * dir_y + random.uniform(-outside_step*0.05, outside_step*0.05)
                else:
                    # wander freely outside (larger step)
                    dx = random.uniform(-outside_step, outside_step)
                    dy = random.uniform(-outside_step, outside_step)
                    self.x += dx
                    self.y += dy

                # If it's almost daylight, force return
                # Assume light transitions at 0.5, so check if light is about to drop below 0.5
                # Use a threshold (e.g., 0.55) to start returning before day
                if light < 0.75:
                    dir_x = gate_x - self.x
                    dir_y = gate_y - self.y
                    dist = math.hypot(dir_x, dir_y)
                    if dist > 0:
                        dir_x /= dist
                        dir_y /= dist
                    self.x += 8.0 * dir_x + random.uniform(-outside_step*0.05, outside_step*0.05)
                    self.y += 8.0 * dir_y + random.uniform(-outside_step*0.05, outside_step*0.05)

        # DAY: all bats must be in the roost
        else:
            if not inside_roost:
                # move toward the gate
                dir_x = gate_x - self.x
                dir_y = gate_y - self.y
                dist = math.hypot(dir_x, dir_y)
                if dist > 0:
                    dir_x /= dist
                    dir_y /= dist
                self.x += 8.0 * dir_x + random.uniform(-outside_step*0.05, outside_step*0.05)
                self.y += 8.0 * dir_y + random.uniform(-outside_step*0.05, outside_step*0.05)
            else:
                # inside: count ticks
                self.inside_ticks += 1
                if not self.settled and self.inside_ticks > 10:
                    self.settled = True

                if self.settled:
                    # sleeping
                    self.x += random.uniform(-sleep_jitter, sleep_jitter)
                    self.y += random.uniform(-sleep_jitter, sleep_jitter)
                else:
                    # moving around before settling
                    self.x += random.uniform(-inside_step, inside_step)
                    self.y += random.uniform(-inside_step, inside_step)

                # keep inside roost box
                if self.x < roost_x: self.x = roost_x
                if self.x > roost_x + ROOST_SIZE: self.x = roost_x + ROOST_SIZE
                if self.y < roost_y: self.y = roost_y
                if self.y > roost_y + ROOST_SIZE: self.y = roost_y + ROOST_SIZE

            # Reset feeding/return for next night
            self.has_fed = False
            self.planned_return_tick = None

        # ----------------------
        # Keep inside world bounds
        # ----------------------
        if self.x < 0: self.x = -self.x
        if self.y < 0: self.y = -self.y
        if self.x > WORLD_SIZE: self.x = 2 * WORLD_SIZE - self.x
        if self.y > WORLD_SIZE: self.y = 2 * WORLD_SIZE - self.y

    def feed(self, tick):
        # Call this when the bat finds food at night
        self.has_fed = True
        # Plan a random return time between now and end of night
        # Estimate end of night as next time light < 0.5
        # For simplicity, use a random offset (e.g., 10% to 90% of night left)
        # minute = get_time(tick)["minute"] - NOT USED
        night_length = TICKS_PER_DAY / 2  # half the day is night
        offset = random.uniform(0.1, 0.9) * night_length
        self.planned_return_tick = int(tick + offset)



    def step(self, bat_list, tick):
        # movement
        self.move(tick)
    
        # age update
        self.age_ticks += 1
        if self.age_ticks >= self.lifespan_ticks:
            self.status = "dead"
            return False
    
        # ---- maturity check ----
        # fledge after 21 days, then wait until 1 year for sexual maturity
        if not self.mature and self.age_ticks >= 365 * TICKS_PER_DAY:
            self.mature = True
    
        # natural death (extra random chance)
        if random.random() < BAT_NATURAL_DEATH:
            self.status = "dead"
            return False
    
        # disease progression + transmission
        self.disease_progress_and_transmit(bat_list)
        if self.status == "dead":
            return False
    
        # reproduction (seasonal, adults only)
        if len(bat_list) < BAT_CARRYING_CAPACITY:
            self.reproduce(bat_list, tick)
    
        return True


    def reproduce(self, bat_list, tick):
        if not self.mature:
            return  # only adults reproduce

        time_info = get_time(tick)
        month = time_info["month"]
        day_in_month = time_info["day_in_month"]

        # Breed only once between July–August
        if month in [7, 8] and not hasattr(self, "bred_this_year"):
            pup = Bat(self.x, self.y, status=OFFSPRING_STATUS,
                      age_ticks=0, mature=False)
            bat_list.append(pup)
            self.bred_this_year = time_info["day_of_year"]

        # Reset breeding flag at start of year
        if month == 1 and day_in_month == 1 and hasattr(self, "bred_this_year"):
            del self.bred_this_year


    
    def infect(self, other):
    # Ensure the other bat is susceptible and assign the strain
        if other.status == "S" and random.random() < self.strain.transmission_rate:
            other.status = "E"
            other.inc_timer = self.strain.incubation_ticks
            other.strain = self.strain  # Assign the same strain as the infectious bat
                
    def disease_progress_and_transmit(self, bat_list):
        global strains
        # Ensure the bat has a strain
        if self.strain is None:
            self.strain = strain_a  # Assign default strain if missing
        
        if self.status == "E":
            # Count down incubation
            self.inc_timer -= 1
            if self.inc_timer <= 0:
                self.status = "I"
            return
    
        if self.status == "I":
            # Infectious bats never recover
            if random.random() < self.strain.death_rate:
                self.status = "dead"
                return
            
            # Mutation: chance to mutate to a new strain
            if random.random() < self.strain.mutation_rate:
                new_strain_name = self.strain.name + random.choice(["X", "Y", "Z"])
                if new_strain_name not in strains:
                    # Create a new strain with slightly altered properties
                    new_strain = Strain(
                        name=new_strain_name,
                        transmission_rate=self.strain.transmission_rate * random.uniform(0.8, 1.2),
                        incubation_ticks=int(self.strain.incubation_ticks * random.uniform(0.8, 1.2)),
                        death_rate=self.strain.death_rate * random.uniform(0.8, 1.2),
                        mutation_rate=self.strain.mutation_rate * random.uniform(0.8, 1.2)
                    )
                    strains[new_strain_name] = new_strain
                
                # Update the bat's strain to the new mutated strain
                self.strain = strains[new_strain_name]
            
            # Transmit to susceptibles
            for w in bat_list:
                if w is not self and w.status == "S":
                    dist = math.hypot(self.x - w.x, self.y - w.y)
                    if dist < 0.1 and random.random() < self.strain.transmission_rate:
                        w.status = "E"
                        w.inc_timer = self.strain.incubation_ticks
                        w.strain = self.strain  # Assign the same strain
    

# -------------------- Simulation core --------------------
def setup():
    cx, cy = ROOST_CENTER
    bats = [Bat(
                cx + random.uniform(-ROOST_SIZE/2, ROOST_SIZE/2),
                cy + random.uniform(-ROOST_SIZE/2, ROOST_SIZE/2),
                status="I" if i < 1 else "S",
                strain=strain_a if i < 1 else None,  # Assign strain to infectious bats
                age_ticks=random.randint(0, MAX_LIFESPAN_YEARS * YEARS_TO_TICKS),
                mature=False)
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

strain_history = {}  # Dictionary to track strain counts over time

def record_data(bats, tick):
    global strain_history
    strain_counts = {strain_name: 0 for strain_name in strains.keys()}
    s_count = e_count = i_count = r_count = 0
    
    for bat in bats:
        if bat.status == "S":
            s_count += 1
        elif bat.status == "E":
            e_count += 1
            strain_counts[bat.strain.name] += 1
        elif bat.status == "I":
            i_count += 1
            strain_counts[bat.strain.name] += 1
        elif bat.status == "dead":
            r_count += 1
    
    bat_s_history.append(s_count)
    bat_e_history.append(e_count)
    bat_i_history.append(i_count)
    bat_r_history.append(r_count)
    ticks.append(tick)
    
    for strain_name, count in strain_counts.items():
        if strain_name not in strain_history:
            strain_history[strain_name] = []
        strain_history[strain_name].append(count)


def plot_strain_dynamics():
    plt.figure(figsize=(10, 6))
    for strain_name, counts in strain_history.items():
        plt.plot(ticks, counts, label=f"Strain {strain_name}")
    plt.xlabel("Ticks")
    plt.ylabel("Number of Bats")
    plt.title("Strain Dynamics Over Time")
    plt.legend()
    plt.show()
# %%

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

    mature_x, mature_y, mature_c = [], [], []
    immature_x, immature_y, immature_c = [], [], []
    
    for w in bats:
        # color by infection status
        if w.status == "I":
            c = "red"
        elif w.status == "E":
            c = "orange"
        else:
            c = "black"
    
        if w.mature:
            mature_x.append(w.x)
            mature_y.append(w.y)
            mature_c.append(c)
        else:
            immature_x.append(w.x)
            immature_y.append(w.y)
            immature_c.append(c)
    
    # plot circles for mature bats
    ax.scatter(mature_x, mature_y, c=mature_c, s=30, marker="o")
    
    # plot crosses for immature bats
    ax.scatter(immature_x, immature_y, c=immature_c, s=30, marker="x")


    ax.set_xlim(0, WORLD_SIZE)
    ax.set_ylim(0, WORLD_SIZE)
    ax.set_xticks([])
    ax.set_yticks([])
    # ax.set_title(f"Tick {frame} | Bats: {len(bats)} / {BAT_CARRYING_CAPACITY}")
    time_info = get_time(frame)
    ax.set_title(
        # f"tick {get_time(frame)}"
        f"Day {time_info['day_of_year']+1} "
        f"(Month {time_info['month']}, Day {time_info['day_in_month']}) | "
        f"Bats: {len(bats)} / {BAT_CARRYING_CAPACITY}"
    )


anim = animation.FuncAnimation(fig, update, frames=10000, interval=0.01, repeat=False)
plt.show()

# #%%
# # -------------------- Plots after animation --------------------
# plt.figure(figsize=(9,5))
# plt.plot(ticks, bat_s_history, label="Susceptible (S)", color="black")
# plt.plot(ticks, bat_e_history, label="Exposed (E)", color="orange")
# plt.plot(ticks, bat_i_history, label="Infectious (I)", color="red")
# plt.xlabel("Ticks"); plt.ylabel("Bats")
# plt.title(f"Bat SEIR dynamics (incubation={INCUBATION_TICKS} ticks)")
# plt.legend()
# plt.show()


#%% run simulation

"""
Runs the simulations and records only at the end of each day 
"""

def run_simulation(num_ticks=YEARS_TO_TICKS*5):
    bats = setup()
    records = []

    for tick in range(num_ticks):
        if not bats:
            break
        step(bats, tick)

        # Only record at the end of each day
        if (tick + 1) % TICKS_PER_DAY == 0:
            for idx, w in enumerate(bats):
                records.append({
                    "tick": tick,
                    "day" : tick//TICKS_PER_DAY,
                    "bat_id": w.id,
                    # "x": w.x,
                    # "y": w.y,
                    "status": w.status,
                    "strain": w.strain.name if w.strain is not None else "N/A",  # Record strain name
                    "age_years": w.age_ticks / (TICKS_PER_DAY * DAYS_PER_YEAR),
                    "mature": w.mature
                })

    df = pd.DataFrame(records)
    return df

# Run and capture
df = run_simulation(num_ticks=YEARS_TO_TICKS*5)
print(df.head())


#%% Plot counts of mature and juveniles against time

import matplotlib.pyplot as plt

# Group by tick and maturity
adults = df[df['mature'] == True].groupby('day').size()
juveniles = df[df['mature'] == False].groupby('day').size()

plt.figure(figsize=(10,5))
plt.plot(adults.index, adults.values, label='Adults')
plt.plot(juveniles.index, juveniles.values, label='Juveniles')
plt.xlabel('Day')
plt.ylabel('Number of Bats')
plt.title('Number of Adults and Juveniles Over Time')
plt.legend()
plt.show()

#%%

births = df[df['status'] == 'S'].groupby('day').size()
deaths = df[df['status'] == 'dead'].groupby('day').size()

plt.figure(figsize=(10, 5))
plt.plot(births.index, births.values, label='Births')
plt.plot(deaths.index, deaths.values, label='Deaths')
plt.xlabel('Day')
plt.ylabel('Number of Events')
plt.title('Births and Deaths Over Time')
plt.legend()
plt.show()

#%% Plot counts of SEI against time

# Group by day and status, then unstack to get SEI counts per day
sei_counts = df.groupby(['day', 'status']).size().unstack(fill_value=0)

# Plot SEI over time
sei_counts.plot(figsize=(10,5))
plt.xlabel('Day')
plt.ylabel('Number of Bats')
plt.title('SEI Counts Over Time')
plt.show()

#%% Plot counts of strains over time

# Group by day and strain, then count the number of bats with each strain on each day
strain_counts = df.groupby(['day', 'strain']).size().unstack(fill_value=0)

# Plot strain prevalence over time
plt.figure(figsize=(10, 5))
for strain in strain_counts.columns:
    plt.plot(strain_counts.index, strain_counts[strain], label=f'Strain {strain}')

plt.xlabel('Day')
plt.ylabel('Number of Bats')
plt.title('Strain Prevalence Over Time')
plt.legend()
plt.show()