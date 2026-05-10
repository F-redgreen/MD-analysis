# same as classify but outputs a cumulative plot

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

# enable to generate an event count .csv
generate_csv = False

# enable to generate log messages for debugging
DEBUG = True
def log(s):
    if DEBUG:
        print(s)

# variables
species = "NO_new"
# subscripts: ₂ ₅ ₃
plot_title = "NO_new 100ps"
text_size = 10
temperatures = ("298K", "323K", "348K")
num_of_files = 40  # per velocity should probs be 40
num_traj_indexes = 5  # should probably be 5

# plotting setup
plt.figure(figsize=(4, 3),dpi=300)
colors = ['b', 'g', 'r']  # colours for each temperature
styles = ['-','--',':'] # linestyles for each temperature

for i, temperature in enumerate(temperatures):

    # define the directory path
    dir_path = "Data\\{}\\{}".format(species, temperature)

    # constants
    adsorption_threshold = 2000  # fs
    upper_surface_position = 39  # angstrom
    lower_surface_position = 26  # angstrom

    # initialise counters and lists
    trapping_count = 0
    adsorption_count = 0
    absorption_count = 0
    scattering_count = 0
    desorption_count = 0
    missing_files = 0
    cumulative_interval = 1000
    cumulative_start = 0
    if '200ps' in species:
        cumulative_stop = 200000
    else:
        cumulative_stop = 100000

    file_names = []  # files actually utilised in analysis

    trapped_times = []
    adsorbed_times = []
    absorbed_times = []

    # initialize the dictionary to store cumulative adsorption counts
    adsorption_counts_over_time = {end_point: 0 for end_point in range(cumulative_start, cumulative_stop + cumulative_interval, cumulative_interval)}

    # iterate over each of the trajectory indexes
    for vel_index in range(1, num_traj_indexes + 1):

        # iterate over all the files and process them
        for file_number in range(1, num_of_files + 1):

            # stores the number of adsorbed trajectories for each file
            adsorbed_at_timestep = []

            for end_point in range(cumulative_start, cumulative_stop+cumulative_interval, cumulative_interval):
                event_detected = False
                trapped_time = 0
                absorption_time = 0
                adsorption_time = 0
                absorption_occurred = False

                file_path = os.path.join(dir_path, f"trajectory_{vel_index}.{file_number}.csv")

                # sometimes the files aren't generated
                if not os.path.isfile(file_path):
                    # print(file_number)
                    missing_files += 1
                    continue

                # deal with empty files (containing only header)
                with open(file_path, 'r') as f:
                    lines = [f.readline().strip() for _ in range(2)]

                    # if there's only one line or the second line is empty, count it as scattered
                    if len(lines) == 1 or not lines[1]:
                        # print(f"{file_path} is header-only")
                        scattering_count += 1
                        continue

                # populate list with all utilised files
                file_names.append(file_path)

                df = pd.read_csv(file_path, header=None, skiprows=1)
                timesteps = df.iloc[:, 0].to_numpy()
                zvals = df.iloc[:, 1].to_numpy()

                # main logic loop
                for time, z in zip(timesteps, zvals):

                    # end of the file
                    if time >= end_point:  # check if timesteps[len(timesteps)]//2!
                        trapped_times.append(trapped_time)
                        absorbed_times.append(absorption_time)
                        adsorbed_times.append(adsorption_time)

                        # absorbed
                        if z <= lower_surface_position:
                            absorption_count += 1
                            event_detected = True
                            break

                        # adsorbed
                        if z <= upper_surface_position and z >= lower_surface_position:
                            adsorption_count += 1
                            adsorption_counts_over_time[end_point] += 1
                            event_detected = True
                            break

                        # desorbed/scattered
                        if z > upper_surface_position:
                            if trapped_time < adsorption_threshold:
                                scattering_count += 1
                                event_detected = True
                                break
                            else:
                                desorption_count += 1
                                event_detected = True
                                break
                        break

                if event_detected:
                    continue

    print(f"{missing_files} missing files.")

    total_events = scattering_count + adsorption_count + desorption_count + absorption_count

    print(adsorption_counts_over_time)

    # extract the keys (timesteps) and values (adsorption counts) from the dictionary
    timesteps = sorted(adsorption_counts_over_time.keys())
    adsorption_counts = [adsorption_counts_over_time[time] for time in timesteps]

    # convert timesteps to picoseconds (if they are in femtoseconds)
    timesteps_ps = np.array(timesteps) / 1000  # Assuming timesteps are in femtoseconds

    # normalise adsorption counts by max value (so 0ps always 1)
    max_adsorption_count = max(adsorption_counts)
    max_possible_adsorbed = num_of_files * num_traj_indexes
    normalized_adsorption_counts = [count / max_adsorption_count for count in adsorption_counts]
    
    if generate_csv:
        data = pd.DataFrame({
            "Timestep": timesteps_ps,
            "Count": adsorption_counts,
            "Probability": normalized_adsorption_counts
            })
        csvpath = f"Data\\Surface_res_prob_data\\{species}_{temperature}_surface_res_data.csv"
        if not os.path.exists(csvpath):
            data.to_csv(csvpath, index=False)
        

    # plotting for the current temperature
    plt.plot(timesteps_ps, normalized_adsorption_counts, linestyle=styles[i], color=colors[i], label=f'{temperature}', lw=2)

# add labels and legend once for the entire plot
plt.xlabel('Time (ps)', fontsize=text_size+4)
plt.ylabel('Probability', fontsize=text_size+4)

plt.title(plot_title, fontsize=text_size+4)
plt.xlim(timesteps_ps.min(), timesteps_ps.max())
plt.ylim(0, 1)  # set y lim to highest value in events list thing
plt.tick_params(axis='x', labelsize=text_size)  # Change the font size of the x-axis ticks
plt.tick_params(axis='y', labelsize=text_size)  # Change the font size of the y-axis ticks
plt.grid(True)
plt.legend(fontsize=text_size)
plt.tight_layout()
plt.show()