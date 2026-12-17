#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Feb 23 11:14:24 2026

@author: jf0060
"""

import matplotlib.pyplot as plt
import matplotlib.animation as animation
from matplotlib.ticker import MaxNLocator
import pandas as pd

import working_bat_model as model
# print(dir(model)) #check what is in model

#%%



        
        
TICKS_PER_DAY = int(1440/2)
DAYS_PER_YEAR = 365
WORLD_SIZE = 6000
strain_a = model.Strain(
    name="A",
    transmission_rate=0.1,
    incubation_ticks=30 * TICKS_PER_DAY,
    death_rate=0.0000002,
    mutation_rate=0.0000001
)

config = model.ModelConfig(
    INITIAL_BATS = 20,

    summer_roost = model.Roost(name="Summer Roost", x=WORLD_SIZE / 2, y=WORLD_SIZE / 2, capacity=50),
    winter_roost = model.Roost(name="Winter Roost", x=WORLD_SIZE + 500 , y=WORLD_SIZE + 500, capacity=100),

    ROOST_SIZE = 9.15,

    BAT_NATURAL_DEATH = 0.0000005,
    BAT_CARRYING_CAPACITY = 150,

    TICKS_PER_DAY = TICKS_PER_DAY,
    DAYS_PER_YEAR = DAYS_PER_YEAR,
    MONTH_LENGTHS = [31,28,31,30,31,30,31,31,30,31,30,31],

    YEARS_TO_TICKS = TICKS_PER_DAY * DAYS_PER_YEAR,
    MAX_LIFESPAN_YEARS = 19,

    # INCUBATION_TICKS = 30 * TICKS_PER_DAY,
    DISEASE_SPREAD_CHANCE = 0.10,
    DISEASE_DEATH_CHANCE = 0.0000002,

    OFFSPRING_STATUS = "S",
    next_bat_id = 0,

    strain_a = strain_a,

    strains = {"A": strain_a},
    
    transmission_record = [],
    mutation_record = []
)
        
        
#%% run simulation

"""
Runs the simulations and records only at the end of each day 
"""

def run_simulation(config, num_ticks=None):

    if num_ticks is None:
        num_ticks = int(config.YEARS_TO_TICKS * 10)

    # Reset global-like state stored in config
    config.next_bat_id = 0
    config.transmission_records = []
    config.mutation_records = []

    # Reset roosts
    config.summer_roost.bats = []
    config.winter_roost.bats = []

    # Setup initial bats
    bats = model.setup(
        config
    )

    records = []
    dispersal_records = []
    transmission_records = []

    for tick in range(num_ticks):

        # Step the model
        model.step(bats, tick, dispersal_records, config)

        # Daily logging
        if (tick + 1) % config.TICKS_PER_DAY == 0:

            if bats:
                for w in bats:
                    records.append({
                        "tick": tick,
                        "day": tick // config.TICKS_PER_DAY,
                        "bat_id": w.id,
                        "status": w.status,
                        "strain": w.strain.name if w.strain else "N/A",
                        "age_years": w.age_ticks / (config.TICKS_PER_DAY * config.DAYS_PER_YEAR),
                        "mature": w.mature,
                        "roost": w.roost.name if w.roost else "None"
                    })
            else:
                records.append({
                    "tick": tick,
                    "day": tick // config.TICKS_PER_DAY,
                    "bat_id": None,
                    "status": "none",
                    "strain": "N/A",
                    "age_years": None,
                    "mature": None,
                    "roost": "None"
                })

    df = pd.DataFrame(records)
    df["strain"] = df["strain"].astype(str)

    dispersal_df = pd.DataFrame(dispersal_records)
    transmission_record = pd.DataFrame(config.transmission_records)
    mutation_record = pd.DataFrame(config.mutation_records)

    return df, dispersal_df, transmission_record, mutation_record

# Run and capture
df, dispersal_df, transmission_record, mutation_record = run_simulation(config,num_ticks=None)

# Print the first few rows of each DataFrame
print("Standard Bat Records:")
print(df.head())

print("\nDispersal Events:")
print(dispersal_df.head())

#%% create summary dataframe

df["day"] = df["tick"] // TICKS_PER_DAY 
dispersal_df["day"] = dispersal_df["tick"] // TICKS_PER_DAY

dispersal_df["roost"] = "Exited"


# Combine death records with the main DataFrame
df_combined = pd.concat([df, dispersal_df], ignore_index=True)


def build_summary(combined_df):
    summary_rows = []
    


    # Group by tick (or day if you prefer)
    for day, group in df_combined.groupby("day"):
        day = group["day"].iloc[0]

        # Basic counts
        total = len(group)
        summer = (group["roost"] == "Summer Roost").sum()
        winter = (group["roost"] == "Winter Roost").sum()
        exited = (group["roost"] == "Exited").sum()
        # dispersed = (group["roost"] == "Dispersed").sum() if "Dispersed" in group["roost"].unique() else 0

        # SEIR counts
        S = (group["status"] == "S").sum()
        E = (group["status"] == "E").sum()
        I = (group["status"] == "I").sum()
        D = (group["status"] == "dead_disease").sum()
        D_n = (group["status"] == "dead_natural").sum()
        R = (group["status"] == "removed").sum()

        # Strain counts (auto-detect)
        strain_counts = group["strain"].value_counts().to_dict()

        # Age stats
        mean_age = group["age_years"].mean()
        median_age = group["age_years"].median()

        # Build row
        row = {
            "day": day,
            "total": total,
            "summer": summer,
            "winter": winter,
            "exited": exited,
            "S": S,
            "E": E,
            "I": I,
            "D": D,
            "D_n": D_n,
            "R" : R,
            "mean_age": mean_age,
            "median_age": median_age,
        }

        # Add strain columns dynamically
        for strain_name, count in strain_counts.items():
            row[f"strain_{strain_name}"] = count

        summary_rows.append(row)

    # Convert to DataFrame
    df_summary = pd.DataFrame(summary_rows)

    # Fill missing strain columns with 0
    df_summary = df_summary.fillna(0)

    return df_summary

df_summary = build_summary(df)
df_summary.head()



#%% 1 Population size over time

MONTH_NAMES = ["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]

# Cumulative day boundaries: [0, 31, 59, 90, ...]
CUM_MONTH = [0]
for m in config.MONTH_LENGTHS:
    CUM_MONTH.append(CUM_MONTH[-1] + m)
    
YEAR_LENGTH = CUM_MONTH[-1] # 365


def shade_seasons(ax, max_day):
    MONTH_LENGTHS = [31,28,31,30,31,30,31,31,30,31,30,31]

    # Build cumulative month boundaries
    CUM_MONTH = [0]
    for m in MONTH_LENGTHS:
        CUM_MONTH.append(CUM_MONTH[-1] + m)

    SUMMER_START_MONTH = 4   # April
    SUMMER_END_MONTH   = 9   # September

    year_length = CUM_MONTH[-1]  # 365
    num_years = max_day // year_length + 1

    for year in range(num_years):
        offset = year * year_length

        # Summer shading
        ax.axvspan(
            offset + CUM_MONTH[SUMMER_START_MONTH - 1],
            offset + CUM_MONTH[SUMMER_END_MONTH],
            color="gold",
            alpha=0.2
        )

        # Hibernation shading (before summer)
        ax.axvspan(
            offset,
            offset + CUM_MONTH[SUMMER_START_MONTH - 1],
            color="lightblue",
            alpha=0.15
        )

        # Hibernation shading (after summer)
        ax.axvspan(
            offset + CUM_MONTH[SUMMER_END_MONTH],
            offset + year_length,
            color="lightblue",
            alpha=0.15
        )


def plot_population_summer(time, summer):
    fig, ax = plt.subplots(figsize=(14,6))

    # Main plot
    ax.plot(time, summer, label="Summer Roost", alpha=0.8)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))

    # Seasonal shading
    shade_seasons(ax, max(time))

    # --- Secondary x-axis for Month/Year ---
    def days_to_monthyear(days):
        # Determine year
        year = days // YEAR_LENGTH
        day_in_year = days % YEAR_LENGTH

        # Determine month
        month = 0
        while month < 12 and day_in_year >= CUM_MONTH[month+1]:
            month += 1

        return f"{MONTH_NAMES[month]} Y{year}"

    # Create secondary axis
    secax = ax.secondary_xaxis("top", functions=(lambda d: d, lambda d: d))

    # Show only January of each year
    tick_positions = []
    tick_labels = []
    
    max_day = int(max(time))
    num_years = max_day // YEAR_LENGTH + 1
    
    for year in range(num_years):
        day_position = year * YEAR_LENGTH  # January = day 0 of each year
        tick_positions.append(day_position)
        tick_labels.append(f"Jan Y{year}")

    secax.set_xticks(tick_positions)
    secax.set_xticklabels(tick_labels)

    for label in secax.get_xticklabels():
        label.set_rotation(0)
        label.set_verticalalignment("center")
        label.set_horizontalalignment("center")

    
    # Move secondary axis downward
    # secax.spines["bottom"].set_position(("outward", 55))

    # Labels
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Number of bats")
    ax.set_title("Population Dynamics Over Time")
    ax.legend()

    plt.tight_layout()
    plt.show()

plot_population_summer(
    time=df_summary["day"],
    # total=df_summary["total"],
    summer=df_summary["summer"]
    # winter=df_summary["winter"]
)

def plot_population_total(time, total):
    fig, ax = plt.subplots(figsize=(12,5))

    ax.plot(time, total, label="Total Population", alpha=0.8)

    ax.yaxis.set_major_locator(MaxNLocator(integer=True))

    # --- Seasonal shading ---
    DAYS_PER_MONTH = 30  # or use your calendar if you have one
    SUMMER_START_MONTH = 4   # April
    SUMMER_END_MONTH   = 9   # September

    summer_start_day = (SUMMER_START_MONTH - 1) * DAYS_PER_MONTH
    summer_end_day   = SUMMER_END_MONTH * DAYS_PER_MONTH

    max_day = int(max(time))
    year_length = 12 * DAYS_PER_MONTH
    num_years = max_day // year_length + 1

    for year in range(num_years):
        year_offset = year * year_length

        # Summer shading
        ax.axvspan(
            year_offset + summer_start_day,
            year_offset + summer_end_day,
            color="gold",
            alpha=0.2
        )

        # Hibernation shading (before summer)
        ax.axvspan(
            year_offset,
            year_offset + summer_start_day,
            color="lightblue",
            alpha=0.15
        )

        # Hibernation shading (after summer)
        ax.axvspan(
            year_offset + summer_end_day,
            year_offset + year_length,
            color="lightblue",
            alpha=0.15
        )

    plt.xlabel("Time (days)")
    plt.ylabel("Number of bats")
    plt.title("Population Dynamics Over Time")
    plt.legend()
    plt.tight_layout()
    plt.show()

plot_population_total(
    time=df_summary["day"],
    total=df_summary["total"]
)




#%% Update transmission_record for those who mutate but don't pass on


# Step 1: Filter out rows where strain is "N/A"
dispersal_df_filtered = dispersal_df[dispersal_df["strain"] != "N/A"]

# Step 2: Identify unique strains in the filtered dispersal_df
unique_strains = set(dispersal_df_filtered["strain"]) - set(transmission_record["strain_name"])
print("Unique strains:", unique_strains)

# Step 2: Add bats with unique strains to transmission_record
unique_bat_rows = []
for _, row in dispersal_df.iterrows():
    if row["strain"] in unique_strains:
        unique_bat_rows.append({
            "tick": row["tick"],  # Use the tick from dispersal_df
            "infector_id": row["bat_id"],  # Bat ID as infector_id
            "infectee_id": np.nan,  # No transmission
            "strain_name": row["strain"]  # Strain from dispersal_df
        })

# Append unique bats to the transmission_record dataframe
transmission_record = pd.concat([transmission_record, pd.DataFrame(unique_bat_rows)], ignore_index=True)

# Step 3: Add mutation_type flag
unique_mutations = set(transmission_record["strain_name"]) - set(
    transmission_record.loc[transmission_record["infector_id"].isin(transmission_record["infectee_id"]), "strain_name"]
)
transmission_record["mutation_type"] = transmission_record["strain_name"].apply(
    lambda strain: "unique" if strain in unique_mutations else "normal"
)

# Save the updated dataframe as a CSV
transmission_record.to_csv("transmission_record_with_flags.csv", index=False)


#%% Create Tree - x-axis has no meaning

from Bio import Phylo
from io import StringIO
import pandas as pd


# Step 1: Identify immigrating bats
# Bats that are infector_id but never appear as infectee_id
all_infectors = set(transmission_record["infector_id"])
all_infectees = set(transmission_record["infectee_id"])
immigrating_bats = all_infectors - all_infectees

print("Immigrating Bats:", immigrating_bats)  # Example: {0, 4, 59}

# Step 2: Build a hierarchical tree structure
def build_tree(data):
    tree_dict = {}
    for _, row in data.iterrows():
        infector = str(row["infector_id"])
        infectee = str(row["infectee_id"])
        
        # Add infector node if not present
        if infector not in tree_dict:
            tree_dict[infector] = []
        
        # Add infectee node as child
        tree_dict[infector].append(infectee)
    return tree_dict

tree_dict = build_tree(transmission_record)

# Step 3: Convert tree_dict to Newick format
def dict_to_newick(node, tree_dict):
    if node not in tree_dict or len(tree_dict[node]) == 0:
        return node  # Leaf node
    else:
        children = ",".join([dict_to_newick(child, tree_dict) for child in tree_dict[node]])
        return f"({children}){node}"

# Generate Newick format tree
main_tree_newick = ",".join([dict_to_newick(str(root), tree_dict) for root in immigrating_bats])
print("Main Tree Newick:", main_tree_newick)  # Example: (11)0,(12)4,(58,52)59;

# Step 4: Visualize the tree using Biopython
tree = Phylo.read(StringIO(f"({main_tree_newick});"), "newick")

# Customize the tree visualization
print("\nVisualizing the tree:")
Phylo.draw_ascii(tree)  # ASCII visualization in the console


# plt.figure(figsize=(10, 6))
Phylo.draw(tree, do_show=False)  # Prevent immediate display
# plt.savefig("phylogenetic_tree_with_immigrants.png", dpi=300)
# plt.show()

main_tree_newick = f"{main_tree_newick.rstrip(';')};"

with open("tree.nwk", "w") as f:
    f.write(main_tree_newick)


# Save the transmission_record dataframe as a CSV file
transmission_record.to_csv("transmission_record.csv", index=False)

#%% Create Tree - with x axis representing 1 per transmission

from Bio import Phylo
from io import StringIO
import pandas as pd

# Step 1: Identify immigrating bats
# Bats that are infector_id but never appear as infectee_id
all_infectors = set(transmission_record["infector_id"])
all_infectees = set(transmission_record["infectee_id"])
immigrating_bats = all_infectors - all_infectees

print("Immigrating Bats:", immigrating_bats)  # Example: {0, 4, 59}

# Step 2: Build a hierarchical tree structure
def build_tree(data):
    tree_dict = {}
    for _, row in data.iterrows():
        infector = str(row["infector_id"])
        infectee = str(row["infectee_id"])
        
        # Add infector node if not present
        if infector not in tree_dict:
            tree_dict[infector] = []
        
        # Add infectee node as child
        tree_dict[infector].append(infectee)
    return tree_dict

tree_dict = build_tree(transmission_record)

# Step 3: Convert tree_dict to Newick format
def dict_to_newick(node, tree_dict):
    if node not in tree_dict or len(tree_dict[node]) == 0:
        return f"{node}:1"
    else:
        children = ",".join([dict_to_newick(child, tree_dict) for child in tree_dict[node]])
        return f"({children}){node}:1"

main_tree_newick = ",".join(
    dict_to_newick(str(root), tree_dict) for root in immigrating_bats
)

full_newick = f"({main_tree_newick});"


with open("tree1.nwk", "w") as f:
    f.write(full_newick)

with open("tree1.nwk") as f:
    print(f.read())




# # Generate Newick format tree
# main_tree_newick = ",".join([dict_to_newick(str(root), tree_dict) for root in immigrating_bats])
# print("Main Tree Newick:", main_tree_newick)  # Example: (11)0,(12)4,(58,52)59;

# # Step 4: Visualize the tree using Biopython
tree = Phylo.read(StringIO(f"({main_tree_newick});"), "newick")

# Customize the tree visualization
print("\nVisualizing the tree:")
Phylo.draw_ascii(tree)  # ASCII visualization in the console


# plt.figure(figsize=(10, 6))
Phylo.draw(tree, do_show=False)  # Prevent immediate display
# plt.savefig("phylogenetic_tree_with_immigrants.png", dpi=300)
# plt.show()

main_tree_newick = f"{main_tree_newick.rstrip(';')};"

with open("tree.nwk", "w") as f:
    f.write(main_tree_newick)




#%%  2 SEIR disease dynamics

def plot_seir(time, S, E, I, D):
    plt.figure(figsize=(10,5))
    plt.plot(time, S, label="Susceptible")
    plt.plot(time, E, label="Exposed")
    plt.plot(time, I, label="Infectious")
    plt.plot(time, D, label="Disease Deaths")

    plt.xlabel("Time (days)")
    plt.ylabel("Number of bats")
    plt.title("SEI Disease Dynamics")
    plt.legend()
    plt.tight_layout()
    plt.show()


plot_seir(
    time=df_summary["day"], S=df_summary["S"],E=df_summary["E"],I=df_summary["I"], D=df_summary["D"])


#%% Plot counts of strains over time

# Group by day and strain, then count the number of bats with each strain on each day
strain_counts = df.groupby(['day', 'strain']).size().unstack(fill_value=0)

strain_counts = strain_counts.drop(columns=["N/A"], errors="ignore")

# Plot strain prevalence over time
plt.figure(figsize=(10, 5))
for strain in strain_counts.columns:
    plt.plot(strain_counts.index, strain_counts[strain], label=f'Strain {strain}')

plt.xlabel('Day')
plt.ylabel('Number of Bats')
plt.title('Strain Prevalence Over Time')
plt.legend()
plt.show()



#%% 5 Age structure histogram

def plot_age_structure(df_summary):

    # plot
    plt.figure(figsize=(8,5))
    plt.hist(df_summary["median_age"], bins=20, color="slateblue", edgecolor="black")
    plt.xlabel("Age (years)")
    plt.ylabel("Number of bats")
    plt.title("Age Structure of the Colony (Median Age)")
    plt.tight_layout()
    plt.show()


plot_age_structure(df_summary)


#%% Plot counts of mature and juveniles against time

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
plt.plot(births.index, births.values, label='Susceptibles')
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

#%%

# Group dispersal events by day
dispersal_counts = dispersal_df.groupby('day').size()

# Plot dispersal events over time
plt.figure(figsize=(10, 5))
plt.plot(dispersal_counts.index, dispersal_counts.values, label="Dispersal Events")
plt.xlabel("Day")
plt.ylabel("Number of Dispersals")
plt.title("Dispersal Events Over Time")
plt.legend()
plt.show()

#%% Plot roosts
import matplotlib.pyplot as plt
import numpy as np

df_plot = df

# Map roost categories to numeric values
roost_map = {
    "Winter Roost": 0,
    "Summer Roost": 1
}

df_plot['roost_num'] = df_plot['roost'].map(roost_map)

# Sort by bat and day
df_plot = df_plot.sort_values(['bat_id', 'day'])

plt.figure(figsize=(10, 6))

# Create offsets for each bat
unique_bats = df_plot['bat_id'].unique()
offsets = np.linspace(-0.15, 0.15, len(unique_bats))

for (bat, sub), offset in zip(df_plot.groupby('bat_id'), offsets):

    # Extract arrays (no modification to df)
    x = sub['day'].to_numpy()
    y = sub['roost_num'].astype(float).to_numpy()

    # Shift both roost levels
    y = y + offset

    plt.plot(x, y, marker='o', label=f"Bat {bat}")

# Keep y-axis labels centered
plt.yticks([0, 1], ["Winter Roost", "Summer Roost"])

plt.xlabel("Day")
plt.ylabel("Roost")
plt.title("Bat Roost Use Over Time")
plt.legend(title="bat_id", bbox_to_anchor=(1.05, 1), loc="upper left")
plt.subplots_adjust(right=0.8)
plt.grid(axis='x', linestyle='--', alpha=0.4)

plt.show()




# %%

reset_globals()  # Clear global variables

# -------------------- Test Run + Animate --------------------
bats = setup(summer_roost)

fig, ax = plt.subplots(figsize=(6, 6))

dispersal_records = []  # Track dispersal events globally

def update(frame):   
    global bats, dispersal_records
    tick = frame + start_tick
    cont = step(bats, tick, dispersal_records)  # Use the same step function as in run_simulation()
    if not cont and not bats:  # Stop animation if no bats remain and no return events are possible
        anim.event_source.stop()

    # record
    bat_counts.append(len(bats))
    bat_s_history.append(sum(1 for w in bats if w.status == "S"))
    bat_e_history.append(sum(1 for w in bats if w.status == "E"))
    bat_i_history.append(sum(1 for w in bats if w.status == "I"))
    ticks.append(frame)

    # Debugging: Check bat positions and roost population
    print(f"Tick {tick}: Summer Roost Population = {len(summer_roost.bats)}")
    for bat in summer_roost.bats:
        print(f"Bat {bat.id}: x={bat.x}, y={bat.y}, status={bat.status}, mature={bat.mature}")

    # draw
    ax.clear()
    
    # Draw the summer roost as a rectangle
    roost_x = summer_roost.x - ROOST_SIZE / 2
    roost_y = summer_roost.y - ROOST_SIZE / 2
    rect = plt.Rectangle((roost_x, roost_y), ROOST_SIZE, ROOST_SIZE,
                         fill=False, edgecolor="blue", linewidth=2, linestyle="--")
    ax.add_patch(rect)

    mature_x, mature_y, mature_c = [], [], []
    immature_x, immature_y, immature_c = [], [], []
    
    for w in bats:
        # Color by infection status
        if w.status == "I":
            c = "red"  # Infectious bats
        elif w.status == "E":
            c = "orange"  # Exposed bats
        else:
            c = "black"  # Susceptible bats

        # Separate mature and immature bats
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
    time_info = get_time(tick)
    ax.set_title(
        # f"tick {get_time(frame)}"
        f"Day {time_info['day_of_year']+1} "
        f"(Month {time_info['month']}, Day {time_info['day_in_month']}) | "
        f"Bats: {len(bats)} / {BAT_CARRYING_CAPACITY} | "
        f"Summer Roost: {len(summer_roost.bats)} / {summer_roost.capacity}"
    )
    # ax.legend(loc="upper right")

start_month = 9  # April
start_day = 18   # 15th day of the month
start_tick = calculate_start_tick(start_month, start_day)

# anim = animation.FuncAnimation(fig, update, frames=range(start_tick, start_tick + int(YEARS_TO_TICKS * 0.1)),
#                                 interval=10, repeat=False)
# plt.show()


# anim = animation.FuncAnimation(fig, update, frames=10000, interval=0.01, repeat=False)
# plt.show()

anim = animation.FuncAnimation(fig, update, frames=int(YEARS_TO_TICKS * 0.1), interval=10, repeat=False)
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

