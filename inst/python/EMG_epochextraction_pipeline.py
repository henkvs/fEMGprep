# -*- coding: utf-8 -*-
"""
Created on Fri Apr 26 09:46:35 2024

@author: steenbergenhvan1
"""
# allowing for popup of plots
%matplotlib qt

import mne # use pip install "numpy<2.0.0" if there are issues
import os
import sys
import bioread
import numpy as np
sys.path.append(r"C:\Users\steenbergenhvan1\Surfdrive\Virtual_P\My Documents\Research\Research Tools\MNE_fEMG")
from EMG_MNE_tools import *

# Load data from BrainVision files
# Get the current directory

current_directory = r"C:\Users\steenbergenhvan1\surfdrive\Virtual_P\My Documents\Research\Collaboration\HSpencer\2026.01.EmpathyMalesOxy\Data"
target_directory =  r"C:\Users\steenbergenhvan1\surfdrive\Virtual_P\My Documents\Research\Collaboration\HSpencer\2026.01.EmpathyMalesOxy\Data"

os.chdir(current_directory)

# Loop through all .acq files in the directory
for file_name in os.listdir(current_directory):
    if file_name.endswith(".acq"):
        acq_file_path = os.path.join(current_directory, file_name)
        print(f"Processing file: {acq_file_path}")
        # Load and process the file here

        # %%  Chapter 1. Load the EMG data
        
        #acq_file_path = os.path.join(current_directory, '428.acq')
        
        # Read the .acq file with bioread
        data = bioread.read(acq_file_path)
        
        # Extract channels 2, 5, and the 8 binary signals for the markers (Python indexing starts from 0)
        channel_indices = [0, 2, 3,4,5,6,7,8,9,10]  # Adjust these indexes based on your specific needs
        channels = [data.channels[i] for i in channel_indices]
        
        # Prepare data arrays and channel information for MNE
        data_arrays = [ch.data for ch in channels]
        ch_names = [ch.name for ch in channels]
        sfreq = channels[0].samples_per_second  # Assuming all channels have the same sampling frequency
        ch_types = ['eeg' for _ in channels]  # Adjust this based on your data type (eeg, meg, eog, etc.)
        
        # Create MNE info structure
        info = mne.create_info(ch_names=ch_names, sfreq=sfreq, ch_types=ch_types)
        
        # Create an MNE RawArray object
        raw = mne.io.RawArray(data_arrays, info)
        
        # now we have the data ready in MNE to plot and preprocess!
        
        # Plot the data interactively
        #raw.plot(n_channels=len(channels), title='Interactive plot of selected channels from .acq file')
        
        
        # %%  Chapter 2. Create status channel so that we can read the LPT triggers
        
        convert_binary_to_decimal_stimchannel(raw)
        
        # rename the EMG channels
        rename_dict = {
            'EMG A, X, EMG2-R': 'EMG1',
            'EMG B, X, EMG2-R': 'EMG2'
        }
        
        # Rename the channels
        raw.rename_channels(rename_dict)
        
        
        # %%  Chapter 3. Divide by 1000 so the amplitude is in EEG range and MNE can easily plot it
        
        # Define a custom function that will be applied to the channel data
        def scale_amplitude(data):
            return data / 1000
        
        # divide by 1000 so the amplitude is in EEG range and MNE can easily plot it
        raw.apply_function(scale_amplitude, picks=['EMG1','EMG2'], channel_wise=True)
        
        #raw.plot()
        
        
        # %%  Chapter 4. Preprocessing the EMG data
        
        # Apply bandpass filter
        raw.filter(30, 500, fir_design='firwin')
        
        # Apply notch filter at 50 Hz
        #raw.notch_filter(freqs=50, notch_widths=1)
        
        # %% Chapter 5. Adding events and segmenting the data
        
        events = mne.find_events(raw, stim_channel="stim", shortest_event=1,initial_event=True)
        
        fig = mne.viz.plot_events(
            events, sfreq=raw.info["sfreq"]
        )
        
        #raw.plot(events = events)
        
        # only include data of the 8 blocks of the stress task (defined by unique markers 62 and 80)

        
        
        # %% Chapter 6. Epoching and applying RMS
        
        raw_seg2_EpochsAllTrials = mne.Epochs(raw,
                                              events=mne.find_events(raw, stim_channel="stim", shortest_event=1,initial_event=True),
                                              event_id= {'marker': 18,'marker': 19,'marker': 20},
                                              tmin=-1, tmax=2, 
                                              preload=True, 
                                              baseline=None)
        # multiply by a billion to get proper scales later on in files. 
        raw_seg2_EpochsAllTrials.apply_function( lambda x: x * 1_000_000_000, picks=['EMG1','EMG2'], channel_wise=True)
        
        export_rms_epochs_to_csv(raw_seg2_EpochsAllTrials,output_file =  os.path.join(target_directory, file_name.replace(".acq", "_fEMG_Slocked.csv")) )
        
  