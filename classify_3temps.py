# version 11/09/24, edited to output events, but counts only at the end of each trajectory; and the time of first absorption
# also creates a .csv containing event counts if switch enabled
# NOTE: ads files contain total adsorption (surface residence) time; including after absorption and readsorption, etc!

# this is a script to analyse the .csv files output by 'organise.py'
# notably, generates event count data
# before using this script, first convert the files to .csv using 'organise.py'
# variables such as species, temperature and dir path need to be edited before use

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

# enable to generate an event count .csv
generate_csv = True

# enable to generate log messages for debugging
DEBUG = True
def log(s):
    if DEBUG:
        print(s)

# variables
species = "HNO3_200ps"
temperatures = ("298K", "323K", "348K")
num_of_files = 40 # artefact of how RunSim works. Per velocity should probs be 40
num_traj_indexes = 5 # artefact of how RunSim works. should probably be 5

for temperature in temperatures:

    # define the directory path
    dir_path = "Data\\{}\\{}".format(species, temperature)

    # constants
    adsorption_threshold = 10000  # fs
    upper_surface_position = 39  # angstrom
    lower_surface_position = 26  # angstrom

    # initialise counters and lists
    trapping_count = 0
    adsorption_count = 0
    absorption_count = 0
    scattering_count = 0
    desorption_count = 0
    missing_files = 0

    file_names = [] # files actually utilised in analysis

    # plotting setup
    fig, ax = plt.subplots(figsize=(10,6))
    text_size = 21
    trapped_times = []
    adsorbed_times = []
    adsorbed_depth = []
    absorbed_times = []

    # iterate over each of the trajectory indexes
    for vel_index in range(1,num_traj_indexes + 1):

        # iterate over all the files and process them
        for file_number in range(1, num_of_files + 1):

            event_detected = False
            absorption_occurred = False
            trapped_time = 0
            absorption_time = 0
            adsorption_time = 0

            file_path = os.path.join(dir_path, f"trajectory_{vel_index}.{file_number}.csv")
            
            # sometimes the files aren't generated
            if not os.path.isfile(file_path):
                missing_files += 1
                continue
            
            # deal with empty files (containing only header)
            with open(file_path, 'r') as f:
                lines = [f.readline().strip() for _ in range(2)]

                # if there's only one line or the second line is empty, count it as scattered
                if len(lines) == 1 or not lines[1]:
                    #print(f"{file_path} is header-only")
                    scattering_count += 1

                    # adsorption time data file generation
                    f = open(f"Data\\Total_res_time_ads_files\\{species}_{temperature}_ads.csv", "a")
                    f.write(f"{vel_index}_{file_number}  {adsorption_time}\n")

                    f.close()
                    continue
            
            # populate list with all utilised files
            file_names.append(file_path)

            df = pd.read_csv(file_path, header=None, skiprows=1)
            timesteps = df.iloc[:, 0].to_numpy()
            zvals = df.iloc[:, 1].to_numpy()

            # plot z values for the current run (fs -> ps)
            #ax.set_yticks(range(0,70,2)) to analyse in better detail
            ax.plot(timesteps/1000, zvals, label=f'Run {file_number}')

            # main logic loop
            for time, z in zip(timesteps, zvals):
                
                # trapped
                if z <= upper_surface_position:
                    trapped_time += 100
                # absorbed
                if z < lower_surface_position:
                    absorption_time += 100
                    absorption_occurred = True
                # adsorbed
                if z >= lower_surface_position and z <= upper_surface_position:
                    adsorption_time += 100
                    adsorbed_depth.append(z)

                # when to end analysis
                if time == timesteps[-1]: # check 

                    trapped_times.append(trapped_time)
                    absorbed_times.append(absorption_time)
                    adsorbed_times.append(adsorption_time)

                    # adsorption data file generation
                    f = open(f"Data\\Total_res_time_ads_files\\{species}_{temperature}_ads.csv", "a")
                    f.write(f"{vel_index}_{file_number}  {adsorption_time}\n")

                    f.close()

                    # increment event counters
                    if z <= lower_surface_position:
                        absorption_count += 1
                        event_detected = True
                        break

                    if z <= upper_surface_position and z >= lower_surface_position:
                        adsorption_count += 1
                        event_detected = True
                        break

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

    trap_avg = np.mean(trapped_times).round()
    ads_avg = np.mean(adsorbed_times).round()
    abs_avg = np.mean(absorbed_times).round()
    depth_avg = np.mean(adsorbed_depth)
    total_events = scattering_count + adsorption_count + desorption_count + absorption_count

    # generate .csv for histogram plots
    event_data = {
        'Adsorption': [adsorption_count],
        'Absorption': [absorption_count],
        'Desorption': [desorption_count],
        'Scattering': [scattering_count]
    }
    events_csv_loc = f'Data\\Event_counts\\hist_data_{species}_{temperature}.csv'
    if not os.path.isfile(events_csv_loc) and generate_csv:
        events_df = pd.DataFrame(event_data, columns=['Adsorption', 'Absorption', 'Desorption', 'Scattering'])
        events_df.to_csv(events_csv_loc, index=False)

    # various prints and plots
    print(f"Mean residence time for {species} at {temperature}: {trap_avg}")
    print(f"Mean adsorbed time for {species} at {temperature}: {ads_avg}")
    print(f"Mean absorbed time for {species} at {temperature}: {abs_avg}")
    print(f"Mean absorbed depth for {species} at {temperature}: {depth_avg:.2f}")
    print(f"Adsorption count: {adsorption_count}")
    print(f"Absorption count: {absorption_count}")
    print(f"Desorption count: {desorption_count}")
    print(f"Scattering count: {scattering_count}")
    print(f"Total events: {total_events}")

    # go through list of times and increment counter for each time that is > time threshold
    ax.set_xlabel('Timestep (ps)', fontsize=text_size)
    ax.set_ylabel('Z Position (Å)', fontsize=text_size)
    ax.tick_params(axis='y', labelsize=text_size)
    ax.tick_params(axis='x', labelsize=text_size)
    plt.title(f'{species} at {temperature}', fontsize=text_size) 

    plot_colour = "black"  
    
    plt.tight_layout()
    plt.show()