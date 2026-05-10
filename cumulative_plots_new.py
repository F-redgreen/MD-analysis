# plots the probability of a molecule being on the surface at x timestep
# automatically saves the figure with formatted title, plot and file name

import matplotlib.pyplot as plt
import pandas as pd

# Define the species and the list of temperatures
species = 'O3'
temperatures = ['298K', '323K', '348K']
# Initialize a dictionary to store the data for each temperature
all_molecules_on_surface = {}

# returns a formatted version of the chemical symbol and timestep
def format_title(title):
    title_words = title.split('_') # split symbol from duration, ie H2O2 from 200ps
    if '2' in title_words[0]:
        new_title = title_words[0].replace('2', '₂')
    if '3' in title_words[0]:
        new_title = title_words[0].replace('3', '₃')
    if '5' in title_words[0]:
        new_title = title_words[0].replace('5', '₅')
    if '_' in title_words[0]:
        new_title = title_words[0].replace('_', ' ')
    else:
        new_title = title_words[0]
    
    # add a space and then re-introduce the timestep if 200ps since it's in the species name
    if len(title_words) > 1:
        new_title = new_title + ' '
        new_title += title_words[1]
    else:
        # if not specified just put 100ps in the title
        new_title = new_title + ' 100ps'
    print(f'Returning {new_title}')
    return new_title

# returns the chemical symbol without the timestep
def folder_name(species):
    species_words = species.split('_')
    print(f'saving to {species_words[0]}')
    return species_words[0]

for temperature in temperatures:
    print(f'processing {temperature}')
    # Construct the file path for the current temperature
    ads_path = f'Data\\EOE_ads_files\\{species}_{temperature}.csv'
    # Assign upper time limit based on species
    if '200ps' in species:
        max_step = 200
    else:
        max_step = 100

    # Load the CSV file and define time range
    df = pd.read_csv(ads_path)
    timesteps = range(0, max_step, 1)

    # Populate list with residence times (ps)
    ads_list = df['Adsorption'].to_list()
    ads_list = [i/1000 for i in ads_list]  # Convert to ps
    ads_list.sort()

    # Calculate the total number of molecules
    total_molecules = len(ads_list)

    # List for tracking number of molecules on the surface for each timestep
    molecules_on_surface = []

    # Loop through timesteps
    for timestep in timesteps:
        # Count how many molecules are still on the surface
        on_surface = sum(1 for ads_time in ads_list if ads_time >= timestep)
        # Normalize the count to get the probability
        probability = on_surface / total_molecules
        molecules_on_surface.append(probability)

    # Store the result for the current temperature
    all_molecules_on_surface[temperature] = molecules_on_surface

# Plot the results for all temperatures on the same graph
plt.figure(figsize=(8, 6))

for temperature in temperatures:
    plt.plot(timesteps, all_molecules_on_surface[temperature], label=f'{temperature}')

text_size = 25
plt.xlabel('Timestep (ps)', fontsize=text_size)
plt.ylabel(f'Probability of surface residence', fontsize=text_size)
plt.ylim(0,1)
plt.title(f'{format_title(species)}', fontsize=text_size)
plt.legend()
plt.grid(True)
plt.tick_params(axis='both', which='major', labelsize=text_size)
plt.legend(fontsize=text_size)
plt.tight_layout()
#plt.savefig(f'C:\\Users\\Fred_\\Documents\\PhD\\Paper\\Images\\{folder_name(species)}\\{species}_surface_res_prob.png')
plt.show()