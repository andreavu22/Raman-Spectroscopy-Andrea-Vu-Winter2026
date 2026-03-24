#!/usr/bin/env python
# coding: utf-8

# In[3]:


import csv
import numpy as np
import matplotlib.pyplot as plt
import os
from scipy.signal import savgol_filter


# cur_path = os.path.dirname(__file__)

# folder_path = cur_path + "\\data\\Feb2nd\\acetone"
excitation_wavelength = 785.0

folder_path = "rawdata\\toluene"

file_paths = []
for (root, dirs, file) in os.walk(folder_path):
    for f in file:
        if '.txt' in f:
            file_paths.append(folder_path + "\\" + f)


def load_spectrum(file_path):
    raman = []
    intensity = []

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

    raman = np.array(raman)
    intensity = np.array(intensity)

    return raman, intensity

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

# METHOD 1: Standard deviation at “flat” region
# def noise_level(x, y, x_min, x_max):
#     values_in_range = []

#     for i in range(len(x)):
#         if x[i] >= x_min and x[i] <= x_max:
#             values_in_range.append(y[i])

#     noise = np.std(values_in_range)

#     return noise


# Method 2: masking peaks
def snr_spectrum(x, y, k=1.2):
    signal_vals = np.array(y, dtype=float)
    # for i in range(len(x)):
    #     if x[i] >= sig_min and x[i] <= sig_max:
    #         signal_vals.append(y[i])

    signal_sum = np.nanmedian(signal_vals)

    rms_1 = np.std(y)
    med_1 = np.median(y)
    threshold = med_1 + k * rms_1

    y_masked = np.array(y, dtype=float)
    for i in range(len(y_masked)):
        if y_masked[i] >= threshold:
            y_masked[i] = np.nan

    noise = np.nanstd(y_masked)

    # baseline = np.nanmedian(y_masked)

    snr = signal_sum / noise

    # Uncomment if want to plot the masked spectrum
    # plt.figure(figsize=(10, 5))
    # plt.plot(x,y_masked, label = f"kσ thresholding with k = {k}\nThreshold = median(y) + k*std(y) = {threshold:.2f}\nNoise = {noise:.2f}, SNR = {snr:.2f}")
    # plt.xlabel("Raman Shift (cm⁻¹)")
    # plt.ylabel("Intensity (a.u.)")
    # plt.title("Raman Spectrum after Masking Peaks")
    # plt.xlim(0, 1700)
    # plt.ylim(0,1)
    # plt.grid()
    # plt.legend()
    # plt.tight_layout()
    # plt.show()

    return snr, signal_sum, noise



def raman_shift(wavelength):
    shift = (1 / excitation_wavelength - 1 / wavelength) * (10 ** 7)
    
    return shift


# PICK RANGE TO LOOK FOR PEAK
range_min, range_max = 0, 1500

# PICK RANGE FOR NOISE
noise_min, noise_max = 830, 920

spectra = []
background = []

noise_L = []


for path in file_paths:
    x, y = load_spectrum(path)
    # p = peak_height_in_range(x, y, range_min, range_max)

    name = path.split("_")
    chemical = name[-2]
    label = name[-1][:-4] 
    
    shifted_x = []
    for value in x:
        #if value < excitation_wavelength:
         #   continue
        shifted_x.append(raman_shift(value))

    if label == "Background":
        background = [shifted_x, y]
    else:
        spectra = [shifted_x, y, chemical]

    
    # noise = noise_level(x, y / p, noise_min, noise_max)
    # SNR, signal_sum, noise = snr_spectrum(x, y / p)
    # noise_label = chemical +"," + label
    # noise_L.append((noise_label, SNR, signal_sum, noise))

    # snr, sig, noise = snr_spectrum(x, y/p, sig_min, sig_max)
    # noise_L.append((path, snr, sig, noise))

x_fixed = spectra[0]
y_fixed = np.subtract(spectra[1], background[1])
p = peak_height_in_range(x_fixed, y_fixed, range_min, range_max)
y_fixed = y_fixed/p


filtered_spectrum = [x_fixed, y_fixed]

SNR, signal_sum, noise = snr_spectrum(x_fixed, y_fixed)
# noise_L.append(SNR, signal_sum, noise)
# print(f'SNR = {SNR}, noise = {noise}')




plt.figure(figsize=(10, 5))

    
plt.plot(*filtered_spectrum, label=spectra[2], alpha = 0.6)


# for SNR, signal_sum, noise in noise_L:
#     name = path.split(",")
#     # print(name, noise)
#     type = name[-1]
#     # subs = name[7][:-4]
#     # int_time = name[6]
#     spectr = name[0]
#     # LED = name[6][:-3]
#     print(f'SNR = {SNR}, noise = {noise}')



plt.xlabel("Raman Shift (cm⁻¹)")
plt.ylabel("Intensity (a.u.)")
plt.title("Raman Spectrum")
plt.xlim(0, 1700)
# plt.axvline(920)

plt.ylim(0,1)
plt.grid()
plt.legend(loc= 'upper right', fontsize=10)
plt.tight_layout()
plt.show()



#normalized?


# In[ ]:




