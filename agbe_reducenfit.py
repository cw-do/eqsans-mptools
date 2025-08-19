#!/usr/bin/env python3
from mantid.simpleapi import *
import os, concurrent.futures
import sys, time
sys.path.append('/SNS/EQSANS/shared/script/eqsanstools')
from eqsans_drtsans_script import *
from drtsans.dataobjects import load_iqmod, save_iqmod
from drtsans.stitch import stitch_profiles
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from scipy.interpolate import interp1d
from scipy.optimize import curve_fit, minimize
from scipy.interpolate import LinearNDInterpolator
from multiprocessing import Pool, cpu_count
import glob
import inspect 


print('check inspect...')
print(inspect.getfile(stitch_profiles))

# Note: This script wrapper is not officially supported by SNS
# Instruction:
# To run the script 
#   [prompt]$ drtsans yourscriptname.py
#   [prompt]$ drtsans --dev yourscriptname.py
# Additional help can be found at https://sites.google.com/view/eqsans/home

# Configuration Files
# /SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/Sensitivity_patched_thinPMMA_4m_158598.nxs
# /SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/Sensitivity_patched_thinPMMA_2o5m_158599.nxs
# /SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/Sensitivity_patched_thinPMMA_1o3m_158600.nxs
# eq._darkfilename = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/EQSANS_158584.nxs.h5"
# eq._beamfluxfilename = "/SNS/EQSANS/shared/mp_tools/2025A_flux/bl6_flux_2025A_Jan_rebinned.txt"
# eq._sampleoffset = 314.5 #default
# eq. _detectoroffset = 80 #default

####################################
# BELOW IS REDUCTION CODE
# CHANGE AFTER CONSULTING WITH LOCAL CONTACT
####################################

DARK_FILE = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/EQSANS_167516.nxs.h5"
FLUX_FILE = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/flux/bl6_flux_2025B_Aug_rebinned.txt"  
MASK_FILE = "/SNS/EQSANS/shared/script/eqsanstools/mask_4m.nxs"
def callreduction1(samscatt, samtrans, bkgscatt, bkgtrans, emptybeam, sample_thick, output_directory, flood_file, sample_names, ipts_number, scalecomp, imax=-1, samoffset=314.5, detoffset=80):
    start_time = time.time()
    if imax < 0 :
        imax = len(samscatt)
      
    for i in range(0, imax):
        print('.reducing data # ', str(i+1), ' out of ', str(len(samscatt)), ' for ', sample_names[i])

        print('... single configuration')
        eq = EQVar()
        #eq._defaultjsonfile = ipts_directory + 'eqsans_reduction.json'
        eq._outputdir = output_directory
        eq._ipts = ipts_number
        eq._standardabsolutescale = 1
        eq._sampleaperturesize = 10
        eq._maskfilename = MASK_FILE
        eq._sensitivityfilename = flood_file
        eq._darkfilename = DARK_FILE
        eq._beamfluxfilename = FLUX_FILE
        eq._numqbins = 160
        eq._qbintype = "linear"
        eq._1dqbintype = "scalar" # annular, wedge, scalar
        eq._numqxqybins = 160
        eq._scalecomponents =  scalecomp
        eq._sampleoffset = samoffset #default
        print('.....current detectorOffset : ', eq._detectoroffset)
        eq._detectoroffset = detoffset
        print('.....new detectorOffset : ', eq._detectoroffset)
        #eq._qmin = 0.006
        #eq._qmax = 0.1
        eq._cuttofmin = 100 # custom tof
        eq._cuttofmax = 3000 # custom tof
        eq._wavelengthstep = 0.1
        eq._fitinelasticincoh = False
        #eq._selectminincoh = True
        #eq._incohfit_qmin = 0.1
        #eq._incohfit_qmax = 0.30
        #eq._incohfit_factor = 4
        #eq._incohfit_intensityweighted = True
        eq._outputwavelengthdependentprofile = True
        eq._useerrorweighting = False
        eq._showjson = False
        eq._empty = emptybeam
        eq._thickness = sample_thick[i]
        eq._bkgscatt = str(bkgscatt[i])
        eq._bkgtrans = str(bkgtrans[i])
        eq._samscatt = str(samscatt[i])
        eq._samtrans = str(samtrans[i])
        eq._filename = str(sample_names[i]) + '_NoErrWeight'
        eq._usetimeslice = False
        eq._timesliceinterval = 120
        iqname = eq._filename
        reduceNow(eq)
        print('. done.\n')
     
    end_time = time.time()
    print(".Total run time: {}s".format(end_time - start_time))    
    
    
def callreduction1_wedge(samscatt, samtrans, bkgscatt, bkgtrans, emptybeam, sample_thick, output_directory, flood_file, sample_names, ipts_number, scalecomp, imax=-1, samoffset=314.5, detoffset=80):
    start_time = time.time()
    if imax < 0 :
        imax = len(samscatt)
        
    for i in range(0, imax):
        print('.reducing data # ', str(i+1), ' out of ', str(len(samscatt)), ' for ', sample_names[i])

        print('... single configuration')
        eq = EQVar()
        #eq._defaultjsonfile = ipts_directory + 'eqsans_reduction.json'
        eq._outputdir = output_directory
        eq._ipts = ipts_number
        eq._standardabsolutescale = 1
        eq._sampleaperturesize = 10
        eq._maskfilename = MASK_FILE
        eq._sensitivityfilename = flood_file
        eq._darkfilename = DARK_FILE
        eq._beamfluxfilename = FLUX_FILE
        eq._numqbins = 160
        eq._qbintype = "linear"
        eq._1dqbintype = "wedge" # annular, wedge, scalar
        eq._numqxqybins = 160
        eq._wedgeminangles = [-10, 80]
        eq._wedgemaxangles = [10, 100]

        eq._scalecomponents =  scalecomp
        eq._sampleoffset = samoffset #default
        print('.....current detectorOffset : ', eq._detectoroffset)
        eq._detectoroffset = detoffset
        print('.....new detectorOffset : ', eq._detectoroffset)        
        #eq._qmin = 0.006
        #eq._qmax = 0.1
        #eq._cuttofmin = 500 # custom tof
        #eq._cuttofmax = 12000 # custom tof
        #eq._wavelengthstep = 0.2
        #eq._fitinelasticincoh = False
        #eq._selectminincoh = True
        #eq._incohfit_qmin = 0.1
        #eq._incohfit_qmax = 0.30
        #eq._incohfit_factor = 4
        #eq._incohfit_intensityweighted = True
        #eq._outputwavelengthdependentprofile = True
        #eq._useerrorweighting = True
        eq._showjson = False
        eq._empty = emptybeam
        eq._thickness = sample_thick[i]
        eq._bkgscatt = str(bkgscatt[i])
        eq._bkgtrans = str(bkgtrans[i])
        eq._samscatt = str(samscatt[i])
        eq._samtrans = str(samtrans[i])
        eq._filename = str(sample_names[i]) 
        iqname = eq._filename
        reduceNow(eq)
        print('.done.\n')
     
    end_time = time.time()
    print(".Total run time: {}s".format(end_time - start_time))  


  
   
def find_scale_all_detoffset(input_path='./agbe_34965/'):
    # Re-import necessary libraries after execution state reset
    import os
    import numpy as np
    import pandas as pd
    from scipy.optimize import curve_fit
    from scipy.interpolate import interp1d
    import matplotlib.pyplot as plt
    import glob

    # Define Gaussian function
    def gaussian(x, a, x0, sigma):
        return a * np.exp(-(x - x0)**2 / (2 * sigma**2))

    # Get all scaleall directories
    folder_string = input_path + "scaleall_*"
    scaleall_dirs = sorted(glob.glob(folder_string))

    # Target peak position
    target_q1 = 0.1069

    # Store results for plotting
    scaleall_values = []
    offset_variances = []
    offset_means = []

    # Iterate through each scaleall directory
    for scaleall_dir in scaleall_dirs:
        try:
            scaleall = float(scaleall_dir.split("scaleall_")[1])
        except ValueError:
            continue  # Skip if parsing fails
        print('.working for ', scaleall_dir)
        # Paths to ASCII files for different detector positions
        
        paths_to_files = {
            '4m': os.path.join(scaleall_dir, 'detoffset_4m/'),
            '2o5m': os.path.join(scaleall_dir, 'detoffset_2o5m/'),
            '1o3m': os.path.join(scaleall_dir, 'detoffset_1o3m/')
        }
        '''
        paths_to_files = {
            '2.5a': os.path.join(scaleall_dir, 'detoffset_2.5a/'),
            '5a': os.path.join(scaleall_dir, 'detoffset_5a/'),
            '10a': os.path.join(scaleall_dir, 'detoffset_10a/')
        }
        '''
        interpolated_offsets = {}
        all_results = {}
        # Process each detector position
        for position, path in paths_to_files.items():
            ascii_files = glob.glob(os.path.join(path, '*Iq.dat'))
            results = []

            for file in ascii_files:
                filename = os.path.basename(file)
                try:
                    offset = float(filename.split('detoffset')[1].split('_')[0])
                except ValueError:
                    continue  # Skip if offset parsing fails

                # Load data, skipping the first two rows
                data = np.loadtxt(file, skiprows=2)
                q, inten, inten_err, dq = data.T

                # Select data around q = 0.1 (±0.05)
                mask = (q >= 0.05) & (q <= 0.15)
                q_subset = q[mask]
                inten_subset = inten[mask]

                # Fit Gaussian curve
                try:
                    popt, _ = curve_fit(gaussian, q_subset, inten_subset, p0=[max(inten_subset), 0.1, 0.01])
                    q1 = popt[1]  # Peak position
                except RuntimeError:
                    q1 = np.nan  # If fit fails, assign NaN

                results.append({'offset': offset, 'q1': q1})

            # Convert results to DataFrame
            results_df = pd.DataFrame(results).dropna()
            if results_df.empty:
                continue
            all_results[position] = results_df
            # Interpolate to find offset for target_q1
            interp_func = interp1d(results_df['q1'], results_df['offset'], kind='linear', bounds_error=False, fill_value="extrapolate")
            interpolated_offsets[position] = interp_func(target_q1)

        # Compute variance and mean of interpolated offsets
        if len(interpolated_offsets) >1:
            variance_offset = np.var(list(interpolated_offsets.values()))
            mean_offset = np.mean(list(interpolated_offsets.values()))
            scaleall_values.append(scaleall)
            offset_variances.append(variance_offset)
            offset_means.append(mean_offset)


        # Plot q1 vs Offset for the current scaleall_x.xxx folder
        plt.figure(figsize=(10, 8))
        colors = {'4m': 'blue', '2o5m': 'orange', '1o3m': 'green'}
        for position, results_df in all_results.items():
            plt.plot(results_df['offset'], results_df['q1'], marker='o', label=f'{position} q1 vs offset', color=colors[position])
            plt.axhline(y=target_q1, color='r', linestyle='--', label=f'q1 = {target_q1}' if position == '4m' else "")
            plt.scatter(interpolated_offsets[position], target_q1, color=colors[position], label=f'Interpolated {position} offset = {interpolated_offsets[position]:.3f}')
            print(' running position: ', position)
            # Add trendline over a fixed range
            z = np.polyfit(results_df['offset'], results_df['q1'], 1)
            p = np.poly1d(z)
            x_range = np.linspace(0, 150, 100)
            plt.plot(x_range, p(x_range), linestyle='dashed', color=colors[position])
        
        # Highlight average interpolated offset
        average_offset = np.mean(list(interpolated_offsets.values()))
        plt.axvline(x=average_offset, color='purple', linestyle='--', label=f'Average offset = {average_offset:.3f}')

        plt.xlabel('Offset')
        plt.ylabel('q1')
        plt.title(f'q1 vs Offset for scaleall={scaleall:.3f}')
        #plt.xlim(0.98, 1.02)
        plt.legend()
        plt.grid()

        # Save the figure
        plt.savefig(input_path + f'./q1_vs_offset_all_positions_scaleall_{scaleall:.3f}.png')
        plt.close()

        
    # Convert results into a DataFrame
    variance_df = pd.DataFrame({'scale_all': scaleall_values, 'offset_variance': offset_variances, 'offset_mean': offset_means})

    # Restrict the scaleall_values and offset_variances within the range [0.95, 1.03]
    filter_xmin, filter_xmax = 0.935, 1.04
    filtered_indices = [i for i, val in enumerate(scaleall_values) if filter_xmin <= val <= filter_xmax]

    if len(filtered_indices) > 2:
        # Filter data
        filtered_scaleall_values = [scaleall_values[i] for i in filtered_indices]
        filtered_offset_variances = [offset_variances[i] for i in filtered_indices]

        # Perform polynomial fitting on the restricted range
        fit_coeffs_restricted = np.polyfit(filtered_scaleall_values, filtered_offset_variances, 2)
        fit_poly_restricted = np.poly1d(fit_coeffs_restricted)

        # Define a fitting range within the restricted region
        fit_x_restricted = np.linspace(filter_xmin, filter_xmax, 50)
        fit_y_restricted = fit_poly_restricted(fit_x_restricted)

        # Find the minimum variance point
        min_variance_index_restricted = np.argmin(fit_y_restricted)
        best_scale_all_restricted = fit_x_restricted[min_variance_index_restricted]

        # Interpolate offset_means for best_scale_all_restricted
        interp_offset_mean = interp1d(filtered_scaleall_values, [offset_means[i] for i in filtered_indices],
                                      kind='linear', bounds_error=False, fill_value="extrapolate")
        best_offset_mean = interp_offset_mean(best_scale_all_restricted)
    else:
        fit_x_restricted, fit_y_restricted, best_scale_all_restricted, best_offset_mean = None, None, None, None

    # Plot Offset Mean and Offset Variance vs Scale_all
    plt.figure(figsize=(10, 6))

    # Plot Offset Variance
    plt.scatter(scaleall_values, offset_variances, color='blue', label='Offset Variance Data')
    if fit_x_restricted is not None and fit_y_restricted is not None:
        plt.plot(fit_x_restricted, fit_y_restricted, color='red', linestyle='dashed', label='Fitted Variance Curve')

    # Plot Offset Mean
    plt.scatter(scaleall_values, offset_means, color='purple', label='Offset Mean Data')
    if best_scale_all_restricted:
        plt.axvline(x=best_scale_all_restricted, color='green', linestyle='--',
                    label=f'Min Variance Scale_all: {best_scale_all_restricted:.3f}')

    # Annotate the interpolated offset mean at best scale_all_restricted
    if best_offset_mean:
        plt.scatter(best_scale_all_restricted, best_offset_mean, color='black', marker='o', label=f'Interpolated Offset Mean: {best_offset_mean:.2f}')

    plt.xlabel('Scale_all Value')
    plt.ylabel('Offset Mean , Variance')
    plt.title('Offset Mean and Variance vs Scale_all Value')
    plt.xlim(1, 1.04)
    plt.ylim(-500, 2000)
    plt.legend()
    plt.grid()

    # Save and show plot
    plt.savefig(input_path+'offset_mean_variance_vs_scaleall.png')
    plt.close()
    #plt.show()

    # Save the table to a CSV file
    output_file = os.path.join(input_path, 'variance_analysis_results.csv')
    variance_df.to_csv(output_file, index=False)

    # Display the interpolated best_offset_mean
    if best_offset_mean:
        result_line = f"Interpolated Offset Mean at Best Scale_all ({best_scale_all_restricted:.6f}): {best_offset_mean:.3f}\n"
        print(result_line)
        with open(input_path + "result_scale_all_detoffset.txt", "w") as file:
            file.write(result_line)
        
    if isinstance(best_offset_mean, list):
        best_offset = float(best_offset_mean[0])
    elif isinstance(best_offset_mean, np.ndarray):
        best_offset = float(best_offset_mean.item()) if best_offset_mean.size==1 else float(best_offset_mean[0])
    else:
        best_offset = float(best_offset_mean)
        


    return best_scale_all_restricted, best_offset


def find_scale_y(input_path='./scale_y/', output_path='./'):
    import os
    import numpy as np
    import pandas as pd
    from scipy.optimize import curve_fit
    import glob
    import matplotlib.pyplot as plt
    from scipy.interpolate import interp1d

    # Define Gaussian function
    def gaussian(x, a, x0, sigma):
        return a * np.exp(-(x - x0)**2 / (2 * sigma**2))

    # Path to ASCII files (adjust as needed)
    path_to_files = input_path  # Update with your directory containing the files

    # Find all ASCII files
    ascii_files = glob.glob(os.path.join(path_to_files, '*wedge*.dat'))

    # Initialize results list
    results = []

    # Process files
    for file in ascii_files:
        # Extract scale_y and wedge info from filename
        filename = os.path.basename(file)
        scale_y = float(filename.split('sy')[1].split('_')[0])
        wedge = filename.split('wedge_')[1].split('_')[0]

        # Load data, skipping the first two rows
        data = np.loadtxt(file, skiprows=2)
        q, inten, inten_err, dq = data.T

        # Select data around q = 0.1 (±0.05)
        mask = (q >= 0.05) & (q <= 0.15)
        q_subset = q[mask]
        inten_subset = inten[mask]

        # Fit Gaussian curve
        try:
            popt, _ = curve_fit(gaussian, q_subset, inten_subset, p0=[max(inten_subset), 0.1, 0.01])
            q1 = popt[1]  # Peak position
        except RuntimeError:
            q1 = np.nan  # If fit fails, assign NaN

        # Append results
        results.append({'scale_y': scale_y, 'wedge': wedge, 'q1': q1})

    # Convert results to DataFrame
    results_df = pd.DataFrame(results)
    #print(results_df)
    # Pivot table to compare wedge_0 and wedge_1
    pivot_df = results_df.pivot(index='scale_y', columns='wedge', values='q1').reset_index()
    pivot_df['ratio'] = pivot_df['0'] / pivot_df['1']

    # Save the table to a CSV file
    output_file = os.path.join(output_path, 'q1_analysis_results_scale_y.csv')
    pivot_df.to_csv(output_file, index=False)

    print(f"Analysis complete. Results saved to {output_file}")

    # Plot ratio vs scale_y and interpolate
    csv_file = output_file # File containing the results
    data = pd.read_csv(csv_file)

    # Interpolate to find scale_y for ratio = 1
    interp_func = interp1d(data['ratio'], data['scale_y'], kind='linear', bounds_error=False, fill_value="extrapolate")
    scale_y_at_ratio_1 = interp_func(1)
    print("#####")
    print(f"The best value of scale_y for ratio = 1 is: {scale_y_at_ratio_1}")
    print("#####")
    # Plot ratio vs scale_y
    plt.figure(figsize=(8, 6))
    plt.plot(data['scale_y'], data['ratio'], marker='o', label='Ratio vs Scale_y')
    plt.scatter(scale_y_at_ratio_1, 1, color='green', label=f'Interpolated Scale_y = {scale_y_at_ratio_1:.5f}')
    plt.axhline(y=1, color='r', linestyle='--', label='Ratio = 1')
    plt.xlabel('Scale_y')
    plt.ylabel('Ratio')
    plt.title('Ratio vs Scale_y')
    plt.legend()
    plt.grid()
    fig_file = os.path.join(output_path, 'q1_vs_scale_y_plot.png')
    plt.savefig(fig_file)
    #plt.show()
    plt.close()
    print("Done.")
    return scale_y_at_ratio_1
    

def find_peaks_all(data_folder, post_fix=''):
    import os
    import numpy as np
    import pandas as pd
    from scipy.optimize import curve_fit
    from scipy.interpolate import interp1d
    import matplotlib.pyplot as plt
    import glob

    # Define Gaussian function
    def gaussian(x, a, x0, sigma):
        return a * np.exp(-(x - x0)**2 / (2 * sigma**2))

    # Path to ASCII files (adjust as needed)
    path_to_files = data_folder  # Update with your directory containing the files

    # Find all relevant ASCII files
    ascii_files = glob.glob(os.path.join(path_to_files, '*Iq.dat'))

    # Initialize results list
    results = []

    # Process files
    for file in ascii_files:
        # Extract scale_all value from filename
        filename = os.path.basename(file)
        #scale_all = float(filename.split('sa')[1].split('_')[0])

        # Load data, skipping the first two rows
        data = np.loadtxt(file, skiprows=2)
        q, inten, inten_err, dq = data.T

        # Select data around q = 0.1 (±0.05)
        mask = (q >= 0.05) & (q <= 0.15)
        q_subset = q[mask]
        inten_subset = inten[mask]

        # Fit Gaussian curve
        try:
            popt, _ = curve_fit(gaussian, q_subset, inten_subset, p0=[max(inten_subset), 0.1, 0.01])
            q1 = popt[1]  # Peak position
        except RuntimeError:
            q1 = np.nan  # If fit fails, assign NaN


        # Select data around q = 0.2 (±0.05)
        mask = (q >= 0.16) & (q <= 0.26)
        q_subset = q[mask]
        inten_subset = inten[mask]
        if len(inten_subset) > 5:
            # Fit Gaussian curve
            try:
                popt, _ = curve_fit(gaussian, q_subset, inten_subset, p0=[max(inten_subset), 0.21, 0.01])
                q2 = popt[1]  # Peak position
            except RuntimeError:
                q2 = np.nan  # If fit fails, assign NaN
        else:
            q2 = np.nan

        # Select data around q = 0.1 (±0.05)
        mask = (q >= 0.27) & (q <= 0.37)
        q_subset = q[mask]
        inten_subset = inten[mask]
        if len(inten_subset) > 5:
        
            # Fit Gaussian curve
            try:
                popt, _ = curve_fit(gaussian, q_subset, inten_subset, p0=[max(inten_subset), 0.32, 0.01])
                q3 = popt[1]  # Peak position
            except RuntimeError:
                q3 = np.nan  # If fit fails, assign NaN
        else:
            q3=np.nan
            
        r2 = q2/q1
        r3 = q3/q1

        # Append results
        results.append({'file': filename, 'q1': q1, 'q2': q2, 'q3': q3, 'r2':r2, 'r3':r3})

    # Convert results to DataFrame
    results_df = pd.DataFrame(results)

    # Save the table to a CSV file
    output_file = os.path.join('./', 'q1_analysis_results_peaks_checkall' + post_fix + '.csv')
    results_df.to_csv(output_file, index=False)

    print(f"Analysis complete. Results saved to {output_file}")








# Define Gaussian function
def gaussian(x, a, x0, sigma):
    return a * np.exp(-(x - x0)**2 / (2 * sigma**2))

def find_peaks(file_path):
    """Extract peak positions q1, q2, q3 from Iq.dat file."""
    data = np.loadtxt(file_path, skiprows=2)
    q, inten, _, _ = data.T
    
    def fit_peak(q_vals, inten_vals):
        try:
            popt, _ = curve_fit(gaussian, q_vals, inten_vals, p0=[max(inten_vals), np.mean(q_vals), 0.01])
            return popt[1]  # Peak position
        except RuntimeError:
            return np.nan
    
    peaks = []
    for center in [0.1, 0.21, 0.32]:
        mask = (q >= center - 0.05) & (q <= center + 0.05)
        peaks.append(fit_peak(q[mask], inten[mask]))
    
    return peaks  # Returns [q1, q2, q3]




    
# Function to process a single configuration (runs in parallel)
def reduce_scale_y_process_configuration(args):
    detoffset, output_directory, samscatt, samtrans, bkgscatt, bkgtrans, emptybeam, flood_file, config_name, scalecomp, samoffset, ipts_number = args
    sy = scalecomp[1]
    print(f'.... Reducing {config_name} with sy {sy}')
    sample_thick = [0.1] * len(samscatt)
    sample_names = [f'agbe_{config_name}_sy{sy:.3f}']
    
    params = {
        "samscatt": samscatt,
        "samtrans": samtrans,
        "bkgscatt": bkgscatt,
        "bkgtrans": bkgtrans,
        "emptybeam": emptybeam,
        "sample_thick": sample_thick,
        "output_directory": output_directory,
        "flood_file": flood_file,
        "sample_names": sample_names,
        "ipts_number": ipts_number,
        "scalecomp": scalecomp,
        "samoffset": samoffset,
        "detoffset": detoffset
    }
    
    callreduction1_wedge(**params)  # Run the reduction
    print(f'----- {config_name} reduction complete.')

# Main function: Runs all configurations in parallel using multiprocessing Pool with max 6 CPUs
def reduce_scale_y_multi(configurations, samoffset=314, detoffset=80, 
                            ipts_number=34965, output_path='./scale_y/'):

    output_directory = output_path

    # Configuration Data, take as input parameter
    '''
    configurations = [
        ("2.5a", 108816, 108812, 108814, 108810, 108809),
        ("5a", 108824, 108820, 108822, 108818, 108817),
        ("10a", 108832, 108828, 108830, 108826, 108825)
    ]
    '''
    flood_file = globals()["flood_4m"]
    print('using flood file: ', flood_file)
    # Prepare arguments for multiprocessing
    tasks = []
    for j in range(11):
        sy = 0.96 + j * 0.01
        scalecomp = [1, sy, 1]
        print(f'=== Processing sy: {sy}, scaleComponent: {scalecomp}')

        for config_name, samscatt, samtrans, bkgscatt, bkgtrans, emptybeam in configurations:
            tasks.append((detoffset, output_directory, [samscatt], [samtrans], [bkgscatt], [bkgtrans],
                          emptybeam, flood_file, config_name, scalecomp, samoffset, ipts_number))

    # Run tasks in parallel using Pool with max 6 CPUs
    with Pool(processes=3) as pool:
        pool.map(reduce_scale_y_process_configuration, tasks)

    print('===== reduce_scale_y_multi() complete. =====')
        



# Function to process a single configuration (runs in parallel)
def reduce_sa_detoffset_process_configuration(args):
    detoffset, output_directory, samscatt, samtrans, bkgscatt, bkgtrans, emptybeam, flood_file, config_name, scalecomp, samoffset, ipts_number = args
    sa = scalecomp[0]
    print(f'.... Reducing {config_name} with sa {sa} and detoffset {detoffset}')
    sample_thick = [0.1] * len(samscatt)
    sample_names = [f'agbe_{config_name}_sa{sa:.3f}_detoffset{detoffset:.0f}']
    
    params = {
        "samscatt": samscatt,
        "samtrans": samtrans,
        "bkgscatt": bkgscatt,
        "bkgtrans": bkgtrans,
        "emptybeam": emptybeam,
        "sample_thick": sample_thick,
        "output_directory": output_directory,
        "flood_file": flood_file,
        "sample_names": sample_names,
        "ipts_number": ipts_number,
        "scalecomp": scalecomp,
        "samoffset": samoffset,
        "detoffset": detoffset
    }
    
    callreduction1(**params)  # Run the reduction
    print(f'----- {config_name} reduction complete.')

# Main function: Runs all configurations in parallel using multiprocessing Pool with max 6 CPUs
def reduce_sa_detoffset_multi(configurations, sy=1, samoffset=290, ipts_number=34965, output_path = "./agbe_output/"):

    # Prepare arguments for multiprocessing
    tasks = []
    for j in range(11):
        sa = 1.011 + j * 0.002
        scalecomp = [sa, sy*sa, 1]
        print(f'=== Processing scaleComponent: {scalecomp}')
        sa_directory = output_path + f'scaleall_{sa:.3f}/'
        for i in range(12):
            detoffset = 20 + i * 10
            for config_name, samscatt, samtrans, bkgscatt, bkgtrans, emptybeam in configurations:
                flood_file = globals()[f"flood_{config_name}"]
                output_directory = sa_directory + 'detoffset_' + config_name + '/'
                tasks.append((detoffset, output_directory, [samscatt], [samtrans], [bkgscatt], [bkgtrans],
                              emptybeam, flood_file, config_name, scalecomp, samoffset, ipts_number))

    # Run tasks in parallel using Pool with max 6 CPUs
    with Pool(processes=6) as pool:
        pool.map(reduce_sa_detoffset_process_configuration, tasks)

    print('===== reduce_sa_detoffset_multi() complete. =====')





# Function to process a single configuration (runs in parallel)
def reduce_check_process_configuration(args):
    detoffset, output_directory, samscatt, samtrans, bkgscatt, bkgtrans, emptybeam, flood_file, config_name, scalecomp, samoffset, ipts_number = args

    print(f'.... Reducing {config_name} with ')
    sample_thick = [0.1] * len(samscatt)
    sample_names = [f'agbe_{config_name}']
    
    params = {
        "samscatt": samscatt,
        "samtrans": samtrans,
        "bkgscatt": bkgscatt,
        "bkgtrans": bkgtrans,
        "emptybeam": emptybeam,
        "sample_thick": sample_thick,
        "output_directory": output_directory,
        "flood_file": flood_file,
        "sample_names": sample_names,
        "ipts_number": ipts_number,
        "scalecomp": scalecomp,
        "samoffset": samoffset,
        "detoffset": detoffset
    }
    
    callreduction1(**params)  # Run the reduction
    print(f'----- {config_name} reduction complete.')

# Main function: Runs all configurations in parallel using multiprocessing Pool with max 6 CPUs
def reduce_check_multi(configurations, conf_string, scalecomp, samoffset, detoffset, ipts_number = 24648, output_path='./agbe_output/'):

    # Prepare arguments for multiprocessing
    tasks = []
    print(f'=== Processing scaleComponent: {scalecomp}')
    for config_name, samscatt, samtrans, bkgscatt, bkgtrans, emptybeam in configurations:
        if conf_string in ['4m', '2o5m', '1o3m']:
            print("The conf_string is one of [4m, 2o5m, 1o3m]. Using corresponding flood.")
            flood_file = globals()[f"flood_{conf_string}"]
        else:
            print("The conf_string is not in the list [4m, 2o5m, 1o3m].")


        output_directory = output_path
        tasks.append((detoffset, output_directory, [samscatt], [samtrans], [bkgscatt], [bkgtrans],
                      emptybeam, flood_file, config_name, scalecomp, samoffset, ipts_number))

    # Run tasks in parallel using Pool with max 6 CPUs
    with Pool(processes=3) as pool:
        pool.map(reduce_check_process_configuration, tasks)

    print('===== reduce_check_multi complete. =====')




    

if __name__ == "__main__":
    # reduce wedge for various scale_y
    # check q1 and obtain scale_y
    # reduce for scale_all and samoffset 
    # check q1 and find best combination
    # with obtained value, find the final reduction for checking

    '''
    reduce_scale_y() : wedge reduction with different scale_y factor
    find_scale_y() : look at the scale_y folder and 
                     find best scale_y value to give q1_x /q1_y =1
    reduce_scale_all_multi() : reduce 4m, 2.5m , 1.3m data for ranges of
                      scale_all and sampleOffset values. multi is multi-threading code.
                      uses 3 processes and reduce 4m, 2.5m, 1.3m in parallel.
    find_scale_all() : from the above output folders, find scale_all value that provides
                      least deviation of sampleOffset values to have q1 at 0.1069. 
                      Also, at that optimal scale_all value, find mean of sampleOffset values
                      of 4m, 2.5m, and 1.3m.
    reduce_check()  : use the obtained scale_y, scale_all, and sampleOffset value to reduce
                        AgBe data from 4m, 2.5m, and 1.3m
    find_peaks()    : Then, fit using gaussian and find peak positions and save them in csv
                        for review.
    
    '''
 
    
    # 2/20/2025. we collect new agbe for different sdd and wl. 
    # measured samoffset = 290
    # change the correct_frame.py so that offset =0 (which will be future default)
    # 1) we get scale_y using 4m 6A data  2) then we scan scale_all and detoffset using 6A data
    # 3) check 2.5m 6a. 10A q1 positions from 2.5m 
    # INPUT AREA    
    '''
    ipts_number = 34965
    agbe_scatt_4m, agbe_scatt_2o5m, agbe_scatt_1o3m = 158608, 158632, 158640
    agbe_trans_4m, agbe_trans_2o5m, agbe_trans_1o3m = 158604,  158628, 158636
    banjo_scatt_4m, banjo_scatt_2o5m, banjo_scatt_1o3m =  158606, 158630, 158638
    banjo_trans_4m, banjo_trans_2o5m, banjo_trans_1o3m =  158602, 158626, 158634
    empty_4m, empty_2o5m, empty_1o3m = 158601,  158625, 158633
    flood_4m = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/Sensitivity_patched_thinPMMA_4m_158598.nxs"
    flood_2o5m = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/Sensitivity_patched_thinPMMA_2o5m_158599.nxs"
    flood_1o3m = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025A_mp/Sensitivity_patched_thinPMMA_1o3m_158600.nxs"
    '''

    ipts_number = 36254
    flood_4m = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/Sensitivity_patched_5mmPMMA_4m_167518.nxs"
    flood_2o5m = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/Sensitivity_patched_5mmPMMA_2o5m_167520.nxs"
    flood_1o3m = "/SNS/EQSANS/shared/NeXusFiles/EQSANS/2025B_mp/Sensitivity_patched_5mmPMMA_1o3m_167522.nxs"



    # new list measured 2/25/2025
    configurations = [
        ("1o3m", 167590, 167587, 167588, 167585, 167584),
        ("2o5m", 167569, 167566, 167567, 167564, 167563),
        ("4m", 167548, 167545, 167546, 167543, 167542)
    ]   #6A at different SDD
    
    
    configurations_4m6a = [
        ("4m", 167548, 167545, 167546, 167543, 167542)
    ]    #4m 6a data
    
    configurations_4mwl = [
        ("10a", 167555, 167552, 167553, 167550, 167549),
        ("6a", 167548, 167545, 167546, 167543, 167542),
        ("2o5a", 167541, 167538, 167539, 167536, 167535)
    ]   
    configurations_4m = [
        ("4m10a", 167555, 167552, 167553, 167550, 167549),
        ("4m6a", 167548, 167545, 167546, 167543, 167542),
        ("4m2o5a", 167541, 167538, 167539, 167536, 167535)
    ]  
    configurations_2o5m = [
        ("2o5m2o5a", 167562, 167559, 167560, 167557, 167556),
        ("2o5m6a", 167569, 167566, 167567, 167564, 167563)
    ]  
    configurations_1o3m = [
        ("1o3m2o5a", 167583, 167580, 167581, 167578, 167577),
        ("1o3m6a", 167590, 167587, 167588, 167585, 167584)
    ]      
    configurations_4mfs = [
        ("4mfs", 167618, 167615, 167616, 167613, 167612)
    ]   #feb
    
    
    # echo $PYTHONPATH
    # /SNS/EQSANS/shared/codereview/test_ccd/202502_agbe/drtsans/src:
    
    # [1] first, use 4m 6a data to get scale_y
    # using larger angle ring will give better estimation [assumption]
    '''
    reduce_scale_y_multi(configurations_4m6a, 
                        samoffset=300, 
                        detoffset=0,
                        ipts_number=ipts_number,
                        output_path="./agbe_36254/scale_y/") 
    
    
    scale_y = find_scale_y(input_path = "./agbe_36254/scale_y/",
                            output_path = "./agbe_36254/") 
    
    #   0.9994188604687534  @ 4m6a/ 2-25-8-13
    # [2] find scale_all and detoffset values 
    scale_y = 0.9994188604687534   
    reduce_sa_detoffset_multi(configurations, 
                            sy=scale_y, 
                            samoffset=285, 
                            ipts_number=ipts_number,
                            output_path="./agbe_36254/")     
     
    
    scale_all, bestoffset = find_scale_all_detoffset(input_path='./agbe_36254/')
    '''
    
    
    #scale_all = 1.021, 60.99958206108212
    scale_all = 1.021
    scale_y = 0.9994188604687534 
    scalecomp = [scale_all , scale_all*scale_y, 1]
    print(scalecomp)
    '''
    # [3], check with different wavelength from same distance 4m
    conf_string = '4m'
    # when scale_all ==1.002, detoffset = 84.3808107924793
    # when scale_all ==1, detoffset = 79.030
    reduce_check_multi(configurations_4mwl, conf_string, scalecomp,
                        samoffset=285, 
                        detoffset=60.99958206108212,
                        ipts_number=36254,
                        output_path="./agbe_36254/check_all_4m/")
    find_peaks_all(data_folder = './agbe_36254/check_all_4m/') 
      
    # [4], check for frame-skipping data.
    configurations_4mfs = [
        ("4mfs", 161736, 161734, 161735, 161733, 161732)
    ]   #feb
        
    reduce_check_multi(configurations_4mfs, '4m', scalecomp, 
                        samoffset=285, 
                        detoffset=60.99958206108212, 
                        ipts_number=36254,
                        output_path="./agbe_36254/check_4mfs/") 
    find_peaks_all(data_folder = './agbe_36254/check_4mfs/', post_fix="_4mfs")      
    '''
    reduce_check_multi(configurations_4m, '4m', scalecomp, 
                        samoffset=285, 
                        detoffset=60.99958206108212, 
                        ipts_number=36254,
                        output_path="./agbe_36254/check_allconf/")
    reduce_check_multi(configurations_2o5m, '2o5m', scalecomp, 
                        samoffset=285, 
                        detoffset=60.99958206108212, 
                        ipts_number=36254,
                        output_path="./agbe_36254/check_allconf/")                        
    reduce_check_multi(configurations_1o3m, '1o3m', scalecomp, 
                        samoffset=285, 
                        detoffset=60.99958206108212, 
                        ipts_number=36254,
                        output_path="./agbe_36254/check_allconf/")                        
                         
    find_peaks_all(data_folder = './agbe_36254/check_allconf/', post_fix="_allconf")          
    
    
    
    
    
    
