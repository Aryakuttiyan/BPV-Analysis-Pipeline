from process_data import timestamp_extraction, low_pass_filter, extract_peaks, remove_artifacts, interpolate_missed_beats, interpolate_and_resample, extract_subject_from_filename, manual_peak_detection, hhmmss_to_seconds
from bpv_metrics import get_lf_powers, get_avg_lf
import numpy as np
import pandas as pd
import os
import math
import matplotlib.pyplot as plt
from pathlib import Path


# ############################################# USER Configuration ##################################################
SAMPLING_RATE = 1000
SAMPLE_SECONDS = 40


RESAMPLED_RATE = 2
PROMINENCE = 4
WINDOW_SIZE = 20
UPPER_LIMIT = 1.2

############################################################################################################################
# test 2 windows
# test 5 windows
# test all the other tVNS data files
# look at all the indicies and see if they're what is expected


def file_processing():
    results = {}
    results["bpv parameters"] = ["Average Wavelet LF Power"]

    string_bp_file = input("Enter relative filepath of bp data file: ")
    bp_file = Path(string_bp_file)

    string_output_folder = input("enter output folder relative filepath: ")

    output_folder = Path(string_output_folder)

    if bp_file.exists() and bp_file.is_file():
        t, peaks = analyze_bpv(bp_file)

    num_windows = int(input("How many windows do you want to analyze: "))

    if num_windows <= 0:
        raise ValueError("Must choose number of windows > 0")

    for i in range(num_windows):

        # get timestamps
        start = input(f"Window_{i} start timestamp (hh:mm:ss): ") 
        end = input(f"Window_{i} end timestamp (hh:mm:ss): ")

        if i == 0:
            # convert timestamps to samples
            start_samples = (hhmmss_to_seconds(start) + t[0]) * RESAMPLED_RATE
            base = start_samples# start total signal: 3480
            end_samples = hhmmss_to_seconds(end) * RESAMPLED_RATE # end baseline: 3660

            end_samples = end_samples - base
            start_samples = 0

        elif i == num_windows - 1:
            
            start_samples = hhmmss_to_seconds(start) * RESAMPLED_RATE
            end_samples = len(peaks)

            start_samples = start_samples - base

        else:
            start_samples = hhmmss_to_seconds(start) * RESAMPLED_RATE
            end_samples = hhmmss_to_seconds(end) * RESAMPLED_RATE # end during: 3928
            
            end_samples = end_samples - base
            start_samples = start_samples - base



        ################# testing ################

        # get start and end idxs for middle window
        n = RESAMPLED_RATE * SAMPLE_SECONDS

        start_idx = math.ceil((end_samples + start_samples)/2) - math.floor(n/2)
        end_idx = start_idx + n - 1
            
        lf_powers, entire_lf_within_coi = get_lf_powers(peaks, RESAMPLED_RATE)

    # Calculate average lf powers within windows
        avg_lf = get_avg_lf(lf_powers, SAMPLE_SECONDS, RESAMPLED_RATE, entire_lf_within_coi, start_idx + 1, end_idx + 1)

        results[f"window_{i}"] = avg_lf 

    before = results["window_0"]
    if num_windows > 1:
        after = results[f"window_{int(num_windows) - 1}"]
        results["delta (last window - first window)"] = after - before
    
    bpv_full_df = pd.DataFrame(results)

    subject = extract_subject_from_filename(str(bp_file))
    #folder_path = os.path.join(output_folder)
    os.makedirs(output_folder, exist_ok=True)
    output_filename = output_folder / f"{subject}-WAVELET_bpv.csv"
    bpv_full_df.to_csv(output_filename, index=False)

def analyze_bpv(input_file):
    bp = np.loadtxt(input_file)

    bp = timestamp_extraction(bp, SAMPLING_RATE)

    ts = 1/SAMPLING_RATE
    t = np.arange(0, len(bp)/SAMPLING_RATE, ts)

    bp = low_pass_filter(bp, SAMPLING_RATE)

    peak_idxs = extract_peaks(bp, t, PROMINENCE)

    peak_vals, peak_idxs = remove_artifacts(bp, t, peak_idxs, WINDOW_SIZE)
   
    manual_peak_detection(bp, t, peak_idxs, bp[peak_idxs])

    peak_vals, peak_times = interpolate_missed_beats(bp, t, bp[peak_idxs], peak_idxs, WINDOW_SIZE, UPPER_LIMIT)

    peak_vals_uniform, t_uniform = interpolate_and_resample(peak_vals, peak_times, RESAMPLED_RATE)
    
    # plt.plot(t, bp, color="orange")
    # plt.scatter(t_uniform, peak_vals_uniform, color="blue")
    # plt.title("Resampled BP with plotted Systolic Peaks")
    # plt.show()

    return t_uniform, peak_vals_uniform

####################################################################################################3
######################################## RUN HERE ###################################################
file_processing()


