import csv
import numpy as np
import matplotlib.pyplot as plt
import os
from scipy.signal import find_peaks 


# Place all files to plot in one folder for folder_path
# File name convention: ..._wavelength_sample_Background-or-else
cur_path = os.path.dirname(__file__) #"\\data\\Mar12th\\Filter Comparison" 
folder_path = cur_path + "\\data\\March 18th\\LC Prog"  #"\\data\\Mar6_MoS2_ethanol100_2W\\Maya Progression"

# Set scaled to True if want to normalize spectra to maximum intensity of 1
scaled = True     

# If file name does not contain wavelength, set manually as reference_wavelength
reference_wavelength = 532

# Extract all files from folder_path
file_paths = []
for (root, dirs, file) in os.walk(folder_path):
    for f in file:
        if '.txt' in f:
            file_paths.append(folder_path + "\\" + f)

# Extract data from the files from files_path
def load_spectrum(file_path):
    raman = []
    intensity = []
    params = {}

    with open(file_path, "r") as f:
        data_start = False
        for line in f:
            line = line.strip()

            if line.startswith(">>>>>Begin Spectral Data"):
                data_start = True
                continue
            
            if data_start:
                # Skip blank or malformed lines
                parts = line.split()
                if len(parts) != 2:
                    continue
                try:
                    x, y = map(float, parts)
                    raman.append(x)
                except:
                    pass
                else:
                    intensity.append(y)
            elif line.startswith("Integration Time"):
                parts = line.split()
                
                params["int time"] = float(parts[-1]) * 1000

            elif line.startswith("Scans to average"):
                parts = line.split()
                params["scans"] = int(parts[-1])

            elif line.startswith("Data from"):
                parts = line.split()
                params["spectrometer"] = parts[2][:4]



    raman = np.array(raman)
    intensity = np.array(intensity)

    return raman, intensity, params

# This function was initially used to fine peaks, but is now used for normalization
def peak_height_in_range(x, y, x_min, x_max):
    indices_in_range = []
    for i in range(len(x)):
        if x[i] >= x_min and x[i] <= x_max:
            indices_in_range.append(i)
    max_y = y[indices_in_range[0]]
    for i in indices_in_range:
        if y[i] > max_y:
            max_y = y[i]
    return max_y

# Raman shift function
def raman_shift(wavelength, excitation_wavelength):
    shift = (1 / excitation_wavelength - 1 / wavelength) * (10 ** 7)
    
    return shift


# Set this range to cover the entire spectrum
range_min, range_max = 200, 3000


spectra = {}
background = {}
all_params = {}
noise_L = []


for path in file_paths:
    x, y, params = load_spectrum(path)
    p = peak_height_in_range(x, y, range_min, range_max)

    name = path.split("_")
    chemical = name[-2]
    label = name[-1][:-4] 
    wavelength = name[-3]
    
    if wavelength.isnumeric():
        excitation_wavelength = float(wavelength)
    else:
        excitation_wavelength = reference_wavelength

    all_params[chemical] = params

    shifted_x = []
    # Computed exact shift value
    shift_value = 2.403

    if params["spectrometer"] == "MAYP":
        
        shift_value = 0

    for value in x:
        #if value < excitation_wavelength:
         #   continue
        
        shifted_x.append(raman_shift(value + shift_value, excitation_wavelength))

    if label == "Background":
        background[chemical] = [shifted_x, y]
    else:
        spectra[chemical] = [shifted_x, y]
    


plt.figure(figsize=(10, 6))


peaks = []

# Plot all spectra and find peaks
for chemical in spectra.keys():
    y = np.subtract(spectra[chemical][1], background[chemical][1])
    x = spectra[chemical][0]

    if scaled:
        p = peak_height_in_range(x, y, range_min, range_max)
    else:
        p = 1
    filtered_spectrum = [x, y / p]
    
    int_time = all_params[chemical]["int time"]
    scans = all_params[chemical]["scans"]

    # This part finds the peak using the find_peaks function in the scipy.signal module
    indices = find_peaks(y,  height=50, prominence=50)[0]
    x_peaks = []
    y_peaks = []
    for j in indices:
        x_peaks.append(x[j])
        y_peaks.append((y/p)[j])
    
    peaks.append(x_peaks)

    plt.plot(x_peaks, y_peaks, '^g')

    plt.plot(*filtered_spectrum, label=f"{chemical}: Integration time: {int_time:.0f} ms, Scans to Average: {scans}", alpha = 0.6)


# Identify peaks from all spectra within a delta -> work in progress, not used officially
# delta = 20
# matching_peaks = []

# if len(peaks) == 2:
#     for i in peaks[0]:
#         print(i)
#         for j in peaks[1]:
#             print(j)
#             if abs(i - j) <= delta:
#                 matching_peaks.append(i)
        
#     print(f"********************** {matching_peaks} **********************")



# If want to plot a reference spectrum in the form of a txt file from OceanView also, then uncomment 
# second_path = "raman data\\RamanShift__0__13-48-59-485-ethanol-maya.txt"
# x, y, params = load_spectrum(second_path)
# p = peak_height_in_range(x, y, range_min, range_max)

# int_time = params["int time"]
# scans = params["scans"]

# plt.plot(x , y/p, label=f"Maya Spectrum; Integration time: {int_time:.0f} ms, Scans to Average: {scans}", alpha = 0.6)


if scaled:
    plt.ylim(-0.2,1.2)
else:
    plt.ylim(-50,1500)

ref_ethanol = 'sbds_reference_Ethanol.csv'

def read_csv(file_name):
    x = []
    y = []
    
    with open(file_name, mode='r') as file:
        reader = csv.reader(file)
        next(reader)  
        
        for row in reader:
            x.append(float(row[0]))  
            y.append(float(row[1])) 
    filename, _ = os.path.splitext(file_name)

    x = np.array(x)
    y = np.array(y)
    return x, y, filename

def plot_data(x, y, filename):
    # Normalize
    p_ref = peak_height_in_range(x, y, range_min, range_max)
    chem = filename.split('_')[-1]
    plt.plot(x, y/p_ref, label = f"Raman Reference Spectrum of {chem}")


x_eth, y_eth, name_eth = read_csv(ref_ethanol)
plot_data(x_eth, y_eth, name_eth)

plt.xlabel("Raman Shift (cm⁻¹)")
plt.ylabel("Intensity (a.u.)")
plt.title("Raman Spectra")
plt.xlim(0, 4000)

plt.grid()
plt.legend(loc= 'upper right', fontsize=10)
plt.tight_layout()
plt.show()







