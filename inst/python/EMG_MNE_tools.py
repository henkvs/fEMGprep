# MNE python helper functions to analayse fEMG data
# Version 27 Jan 2026
# Author: dr. Henk van Steenbergen, Leiden University, the Netherlands

import mne
import csv
import numpy as np
from scipy.stats import zscore
import pandas as pd
from tqdm import tqdm

def convert_binary_to_decimal_stimchannel(raw):
    # Assuming 'raw' is your MNE Raw object
    # Extract the data for the last 8 channels
    last_8_channels_data = raw.get_data(picks=range(-8, 0))

    # Convert the data to binary. This step is based on the assumption that values > 2.5 represent a 1, and <= 2.5 represent a 0
    binary_data = np.where(last_8_channels_data > 2.5, 1, 0)

    # Correctly calculate the byte values with the LSB to MSB order
    # The reshape of (2 ** np.arange(0, 8)) to (8, 1) allows broadcasting across each sample correctly
    byte_values = np.sum(binary_data * (2 ** np.arange(0, 8)).reshape(8, 1), axis=0)

    # Create a new Info object for the status channel
    status_info = mne.create_info(['stim'], raw.info['sfreq'], ['stim'])

    # Create a new RawArray for the status channel
    status_raw = mne.io.RawArray(byte_values[np.newaxis, :], status_info)

    # Append the new status channel to the original raw object
    raw.add_channels([status_raw], force_update_info=True)

    # Remove the 8 bits
    channels_to_remove = [ch for ch in raw.info['ch_names'] if ch.startswith('Digital input')]
    raw.drop_channels(channels_to_remove)


def extract_segment_from_markers(raw, start_marker, end_marker, timebefore=0, timeafter=0):
    """
    Extracts a segment from the continuous data based on start and end markers, with optional
    time adjustments before and after the markers.
    
    Warning! This function changes the first_time propery of the returned raw data
    The events themselves will not change there timepoint
    However if you later need to add annotations they do respect the first_time property
    Problem may depend on the type of MNE data you loaded
    See https://mne.discourse.group/t/events-shift-after-raw-add-channels/3591
    Seemss it has never been solved
    
    Parameters:
    - raw: The raw MNE-Python object containing the continuous data.
    - start_marker: The event ID used to mark the start of the segment.
    - end_marker: The event ID used to mark the end of the segment.
    - timebefore: Optional time in seconds to start before the start_marker (default is 0).
    - timeafter: Optional time in seconds to end after the end_marker (default is 0).

    Returns:
    - raw_segment: A new MNE Raw object containing only the data segment between the adjusted markers.
    - None if the start or end marker cannot be found.
    """
    
    # Example usage:
    # raw = mne.io.read_raw_fif('your_file_here.fif', preload=True)
    # Adjust the following line to include timebefore and timeafter as needed
    # raw_segment = extract_segment_from_markers(raw, 62, 80, timebefore=5, timeafter=10)
    # if raw_segment:
    #     print("Segment successfully extracted.")
    
    # Find events in the raw data
    events = mne.find_events(raw, shortest_event=1)
    
    # Initialize start and end sample variables
    start_sample = None
    end_sample = None
    
    # Loop through events to find the start and end samples
    for event in events:
        if event[2] == start_marker and start_sample is None:
            start_sample = event[0] 
        elif event[2] == end_marker and start_sample is not None and end_sample is None:
            end_sample = event[0] 
            break  # Exit loop after finding the first occurrence
    
    # Check if both start and end markers were found
    if start_sample is not None and end_sample is not None:
        # Adjust start and end times with the provided offsets
        start_time = (start_sample / raw.info['sfreq']) - timebefore - raw.first_time
        end_time = (end_sample / raw.info['sfreq']) + timeafter - raw.first_time
        
        # Ensure start_time is not negative
        start_time = max(start_time, 0)
        
        # Extract the segment of interest
        raw_segment = raw.copy().crop(tmin=start_time, tmax=end_time)
        return raw_segment
    else:
        print("Start or end marker not found.")
        return None


def import_and_match_markers_to_mne(raw, filepath, markers_to_match, columns_to_import=None):
    """
    Imports specified markers from a tab-delimited file, matches them with existing markers in an MNE Raw object,
    and adds separate annotations for each specified column in the file. For columns that include a time shift
    (indicated by a colon followed by a number), the number is used to adjust the annotation onset time
    in milliseconds, and is not included in the description.
    
    Parameters:
    - raw: The MNE Raw object containing the EEG data and existing markers.
    - filepath: Path to the tab-delimited file containing new markers and additional info.
    - markers_to_match: A semicolon-separated string of markers to be matched in order.
    - columns_to_import: Optional list of column indexes to be imported as annotations. If None, all columns are imported.
    
    It returns a new raw object with the new annotations added
    """
    
    # Parse the markers to be matched into a list and convert them to integers for comparison
    markers_list = markers_to_match.split("; ")
    markers_int_list = [int(marker) for marker in markers_list]
    
    # Consistently find events
    events = mne.find_events(raw, shortest_event=1)

    # Filter events to keep only those that are in markers_int_list
    events = events[[event[2] in markers_int_list for event in events]]
    
    # Read the tab-delimited file
    with open(filepath, 'r') as file:
        reader = csv.reader(file, delimiter='\t')
        header = next(reader)  # Capture the header to use for column names
        
        if columns_to_import is None:
            columns_to_import = range(len(header))  # Import all columns if none specified
        else:
            # Ensure provided indexes are within the header's range
            columns_to_import = [i for i in columns_to_import if i < len(header)]
        
        column_names = [header[i] for i in columns_to_import]  # Extract names for selected columns
        
        imported_markers = []
        for row in reader:
            # Construct dict from selected columns, checking for index presence in row
            marker_data = {column_names[i]: row[index] for i, index in enumerate(columns_to_import) if index < len(row)}
            imported_markers.append(marker_data)
    
    # Additional steps to match markers and create annotations as previously described...
    
    # Check if the number of markers matches
    if len(imported_markers) != len(events):
        raise ValueError("Error: The number of markers to match does not equal the number of occurrences of those markers.")
    
    # Initialize lists for annotations
    onsets = []
    durations = []
    descriptions = []
    
    for i, event in enumerate(events):
        marker_data = imported_markers[i]
        base_onset = event[0] / raw.info['sfreq']  # Convert sample number to time in seconds
        
        for key, value in marker_data.items():
            # Check for and apply time shift
            parts = value.split(':', 1)
            description = parts[0]
            time_shift = float(parts[1]) / 1000.0 if len(parts) > 1 else 0
            
            onsets.append(base_onset + time_shift - raw.first_time) # note first_time is needed because when cropped data the event timings do not get updated!!
            durations.append(0)  # Duration is 0 for markers
            descriptions.append(f"{description}")
    
    # Create and set the new annotations to the raw object
    new_annotations = mne.Annotations(onsets, durations, descriptions)
    raw.set_annotations(new_annotations)
    return raw

def calculate_rms(data, window_size, step_size):
    """
    Calculate RMS over sliding windows for a single channel.
    
    Parameters:
    - data: 1D numpy array, the data from one channel.
    - window_size: int, the number of samples in each window.
    - step_size: int, the number of samples to step forward for the next window.
    
    Returns:
    - rms_values: 1D numpy array, RMS values for each window.
    """
    n_windows = int((len(data) - window_size) / step_size) + 1
    rms_values = np.empty(n_windows)
    
    for i in range(n_windows):
        start = i * step_size
        end = start + window_size
        window = data[start:end]
        rms_values[i] = np.sqrt(np.mean(window**2)) * 100
    
    return rms_values



def calculate_rms_epochs(epochs, bin_size=0.1, overlap=0.0, emg_channels=['EMG1', 'EMG2'], 
                         bin_onset=0.0, bin_number=None):
    """
    Calculate RMS over sliding windows for each epoch of EMG channels in epoched data and add this to newly added _RMS channels of specified EMG channels
    in a copy of the original epochs object, starting from a specified bin onset time and for a specified number of bins.

    Parameters:
    - epochs: MNE epochs object.
    - bin_size: float, size of each bin in seconds (default 0.1 seconds).
    - overlap: float, overlap between consecutive bins as a fraction (default 0.0, no overlap).
    - emg_channels: list of str, names of EMG channels (default ['EMG1', 'EMG2']).
    - bin_onset: float, start time for binning relative to the beginning of each epoch (default 0.0 seconds).
    - bin_number: int or None, number of RMS bins to calculate for each epoch (default None, calculates the maximum possible number of bins).

    Returns:
    - epochs_rms: A new MNE epochs object with RMS data replacing existing RMS channels.
    """
    new_channels = [f'{channel}_RMS' for channel in emg_channels]
    epochs_rms = epochs.copy().add_reference_channels(new_channels)
    
    
    
    
    sfreq = epochs_rms.info['sfreq']  # Sampling frequency
    window_length = int(bin_size * sfreq)  # Convert bin size to samples
    step_size = int(window_length * (1 - overlap))  # Calculate step size based on overlap
    onset_sample = int(bin_onset * sfreq)  # Convert bin onset to samples

    for emg_channel in emg_channels:
        rms_channel_name = f'{emg_channel}_RMS'
        rms_channel_index = epochs_rms.ch_names.index(rms_channel_name)  # Index of the RMS channel to be updated

        for epoch_idx in range(len(epochs_rms)):
            data = epochs_rms[epoch_idx].get_data(picks=emg_channel).squeeze()  # Data for the current epoch and channel
            data_length = data.shape[-1]
            total_possible_bins = (data_length - onset_sample - window_length) // step_size + 1  # Maximum number of bins

            # Determine the number of bins to calculate based on the bin_number parameter or the maximum possible
            num_bins = bin_number if bin_number is not None and bin_number <= total_possible_bins else total_possible_bins

            # Initialize an empty array for the RMS interpolated values
            rms_interpolated = np.zeros(data_length)
            #rms_interpolated = data 

            for bin_idx in range(num_bins):
                start_index = onset_sample + bin_idx * step_size
                end_index = start_index + window_length
                bin_data = data[start_index:end_index]
                rms_value = np.sqrt(np.mean(bin_data**2))  # Calculate RMS for the bin
                rms_interpolated[start_index:end_index] = rms_value

            # Update the RMS channel data for this epoch
            epochs_rms._data[epoch_idx, rms_channel_index, :] = rms_interpolated

    return epochs_rms




def export_rms_epochs_to_csv(epochs, bin_size=0.1, overlap=0.0, emg_channels=['EMG1', 'EMG2'], 
                                bin_onset=0.0, bin_number=None, output_file='rms_output.csv'):
    """
    Calculate RMS over sliding windows for each epoch of EMG channels in epoched data and write results
    to a CSV file in long format.

    Parameters:
    - epochs: MNE epochs object.
    - bin_size: float, size of each bin in seconds (default 0.1 seconds).
    - overlap: float, overlap between consecutive bins as a fraction (default 0.0, no overlap).
    - emg_channels: list of str, names of EMG channels (default ['EMG1', 'EMG2']).
    - bin_onset: float, start time for binning relative to the beginning of each epoch (default 0.0 seconds).
    - bin_number: int or None, number of RMS bins to calculate for each epoch (default None).
    - output_file: str, path to the output CSV file (default 'rms_output.csv').
    """
    sfreq = epochs.info['sfreq']  # Sampling frequency
    window_length = int(bin_size * sfreq)  # Convert bin size to samples
    step_size = int(window_length * (1 - overlap))  # Calculate step size based on overlap
    onset_sample = int(bin_onset * sfreq)  # Convert bin onset to samples

 
    rms_records = []
    total_iterations = len(emg_channels) * len(epochs)

    with tqdm(total=total_iterations, desc="Calculating RMS") as pbar:
        for emg_channel in emg_channels:
            for epoch_idx in range(len(epochs)):
                data = epochs[epoch_idx].get_data(picks=emg_channel).squeeze()  # (n_times,)
                data_length = data.shape[-1]
                total_possible_bins = (data_length - onset_sample - window_length) // step_size + 1
                num_bins = bin_number if bin_number is not None and bin_number <= total_possible_bins else total_possible_bins
    
                for bin_idx in range(num_bins):
                    start_index = onset_sample + bin_idx * step_size
                    end_index = start_index + window_length
                    bin_data = data[start_index:end_index]
                    rms_value = np.sqrt(np.mean(bin_data**2))
                    rms_records.append({
                        'output_file': output_file,
                        'epoch_1based': epoch_idx + 1,
                        'channel': emg_channel,
                        'bin_index_1based': bin_idx + 1,
                        'rms_value': rms_value
                    })
                pbar.update(1)
    
    # Convert to DataFrame and write to CSV
    df = pd.DataFrame(rms_records)
    df.to_csv(output_file, index=False)



def calculate_rms_epochs_zscores(epochs, bin_size=0.1, overlap=0.0, emg_channels=['EMG1', 'EMG2'],
                         bin_onset=0.0, bin_number=None, z_startbin = 0, z_endbin = None, z_thresh = 3.5,  diagnostic_mode = False):
    
    # if diagnostic_mode is True than abs values > z_thresh will get NaN values so they are visible in the plot and will not be dropped
    """
    Calculate RMS over sliding windows for each epoch of EMG channels in epoched data and add this to newly added _RMS channels,
    _RMSz1, _RMSz2, _RMSz3, and _RMSz4 channels of specified EMG channels in a copy of the original epochs object.
    """
    new_channels = [f'{channel}_RMS' for channel in emg_channels] + \
                   [f'{channel}_RMSz1' for channel in emg_channels] + \
                   [f'{channel}_RMSz2' for channel in emg_channels] + \
                   [f'{channel}_RMSz3' for channel in emg_channels] + \
                   [f'{channel}_RMSz4' for channel in emg_channels]
    epochs_rms = epochs.copy().add_reference_channels(sorted(new_channels))
    sfreq = epochs_rms.info['sfreq']
    window_length = int(bin_size * sfreq)
    step_size = int(window_length * (1 - overlap))
    onset_sample = int(bin_onset * sfreq)

    # Preallocate structure to hold the RMS values for all epochs by channel and bin
    rms_bin_values = {emg: [[] for _ in range(epochs.get_data(copy=False).shape[0])] for emg in emg_channels}
    deriv_rms_bin_values = {emg: [[] for _ in range(epochs.get_data(copy=False).shape[0])] for emg in emg_channels}

    # Map epochs to event IDs
    event_id_map = {idx: event for idx, event in enumerate(epochs.events[:, 2])}

    for emg_channel in emg_channels:
        for epoch_idx in range(len(epochs_rms)):
            data = epochs_rms[epoch_idx].get_data(copy=False,picks=emg_channel).squeeze()
            data_length = data.shape[-1]
            total_possible_bins = (data_length - onset_sample - window_length) // step_size + 1
            num_bins = bin_number if bin_number is not None and bin_number <= total_possible_bins else total_possible_bins
            
            if z_endbin is None:
                z_endbin = num_bins - 1

            rms_values = np.full(num_bins,np.nan)
            rms_interpolated = np.full(data_length,np.nan)

            binnminus1 = np.nan
            for bin_idx in range(num_bins):
                start_index = onset_sample + bin_idx * step_size
                end_index = start_index + window_length
                bin_data = data[start_index:end_index]
                rms_value = np.sqrt(np.mean(bin_data**2))
                
                if bin_idx == (z_startbin - 1):
                    binnminus1 = rms_value
                
                if bin_idx < z_startbin or bin_idx > z_endbin :
                    rms_values[bin_idx] = np.nan
                    rms_bin_values[emg_channel][epoch_idx].append(np.nan)
                else:
                    rms_values[bin_idx] = rms_value
                    rms_bin_values[emg_channel][epoch_idx].append(rms_value)
                
                # Apply RMS value directly to the respective bin
                epochs_rms._data[epoch_idx, epochs_rms.ch_names.index(f'{emg_channel}_RMS'), start_index:end_index] = rms_value


            # Compute z-scores for RMS and derivative RMS values
            rms_zscores = zscore(rms_values,nan_policy='omit')
            
            rms_valuesforderiv = rms_values
            rms_valuesforderiv[z_startbin-1] = binnminus1
            
            deriv_rms = np.diff(rms_valuesforderiv, prepend = np.nan)
            
            deriv_rms_bin_values[emg_channel][epoch_idx].extend(deriv_rms)
            deriv_rms_zscores = zscore(deriv_rms,nan_policy='omit')
            
            if diagnostic_mode:
                rms_zscores[np.abs(rms_zscores) > z_thresh] = np.nan
                deriv_rms_zscores[np.abs(deriv_rms_zscores) > z_thresh] = np.nan

            # Apply z-scores directly to bins
            for bin_idx in range(num_bins):
                start_index = onset_sample + bin_idx * step_size
                end_index = start_index + window_length
                epochs_rms._data[epoch_idx, epochs_rms.ch_names.index(f'{emg_channel}_RMSz1'), start_index:end_index] = rms_zscores[bin_idx]   / 1000000
                epochs_rms._data[epoch_idx, epochs_rms.ch_names.index(f'{emg_channel}_RMSz2'), start_index:end_index] = deriv_rms_zscores[bin_idx]   / 1000000

            

    # Now calculate and update RMSz3 and RMSz4 for each channel and bin across epochs grouped by event_id
    for emg_channel in emg_channels:
        for bin_idx in range(num_bins):
            # Collect RMS values for this bin across all epochs and organize by event_id
            bin_rms_values_by_event = {}
            bin_deriv_rms_values_by_event = {}

            for epoch_idx in range(len(epochs)):
                event_id = event_id_map[epoch_idx]
                if event_id not in bin_rms_values_by_event:
                    bin_rms_values_by_event[event_id] = []
                    bin_deriv_rms_values_by_event[event_id] = []
                
                if bin_idx < len(rms_bin_values[emg_channel][epoch_idx]):
                    bin_rms_values_by_event[event_id].append(rms_bin_values[emg_channel][epoch_idx][bin_idx])
                    bin_deriv_rms_values_by_event[event_id].append(deriv_rms_bin_values[emg_channel][epoch_idx][bin_idx])

            # Compute z-scores by event_id and update RMSz3 and RMSz4 channels
            for event_id in bin_rms_values_by_event:
                if len(bin_rms_values_by_event[event_id]) > 1:  # Ensure there's enough data for z-score calculation
                    rms_zscores = zscore(bin_rms_values_by_event[event_id])
                    deriv_rms_zscores = zscore(bin_deriv_rms_values_by_event[event_id],nan_policy='omit')
                    
                    if diagnostic_mode:
                        rms_zscores[np.abs(rms_zscores) > z_thresh] = np.nan
                        deriv_rms_zscores[np.abs(deriv_rms_zscores) > z_thresh] = np.nan
                    
                    for i, epoch_idx in enumerate([idx for idx, eid in event_id_map.items() if eid == event_id]):
                        if bin_idx < len(rms_bin_values[emg_channel][epoch_idx]):
                            start_index = onset_sample + bin_idx * step_size
                            end_index = start_index + window_length
                            epochs_rms._data[epoch_idx, epochs_rms.ch_names.index(f'{emg_channel}_RMSz3'), start_index:end_index] = rms_zscores[i]  / 1000000
                            epochs_rms._data[epoch_idx, epochs_rms.ch_names.index(f'{emg_channel}_RMSz4'), start_index:end_index] = deriv_rms_zscores[i]  / 1000000


    # Iterate over each EMG channel to filter epochs based on z-scores
    for emg_channel in emg_channels:
        suffixes = ['_RMSz1', '_RMSz2', '_RMSz3', '_RMSz4']
        epochs_to_drop = []

        # Collect z-scores for all epochs and determine which to drop
        for epoch_idx in range(len(epochs_rms)):
            # Check z-scores across all four z-score channels
            z_scores = [epochs_rms[epoch_idx].get_data(copy=False,picks=f'{emg_channel}{suffix}').squeeze() for suffix in suffixes]
            # Flatten the list of arrays into a single array for threshold checking
            all_z_scores = np.concatenate(z_scores)
            
            # Drop condition based on z-score threshold
            if np.any(all_z_scores > z_thresh / 1000000) or np.any(all_z_scores < -z_thresh / 1000000):
                epochs_to_drop.append(epoch_idx)
        
        # Drop the marked epochs; note this only needs to be done once outside the inner loop
        if epochs_to_drop:
            epochs_rms.drop(epochs_to_drop, reason=f'BAD_{emg_channel}')
            epochs_to_drop = []  # Clear the list after dropping for this channel

    return epochs_rms

