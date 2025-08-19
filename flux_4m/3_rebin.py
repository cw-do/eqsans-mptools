import numpy as np
import pandas as pd
import argparse, os
from scipy import interpolate


# Set up the argument parser
parser = argparse.ArgumentParser(description="Rebin flux file.")
parser.add_argument('input', type=str, help="Path to the flux file to be rebinned")
args = parser.parse_args()
name, ext = os.path.splitext(args.input)

# Load file A (assuming it has columns [x, Y, Yerr])
#file_a = pd.read_csv('/SNS/EQSANS/shared/instrument_configuration/bl6_flux_at_sample', #delim_whitespace=True, names=['x', 'Y', 'Yerr'], skiprows=1)

# Load file B (assuming it has columns [x, Y, Yerr, Xerr])
file_b = pd.read_csv(args.input, delim_whitespace=True, names=['x', 'Y', 'Yerr', 'Xerr'], skiprows=2)

# Create an interpolation function for the Y and Yerr values from file B based on x values
interp_Y = interpolate.interp1d(file_b['x'], file_b['Y'], bounds_error=False, fill_value='extrapolate')
interp_Yerr = interpolate.interp1d(file_b['x'], file_b['Yerr'], bounds_error=False, fill_value='extrapolate')
x_array = np.linspace(0.55, 21.55, num=211)
x_array = np.round(x_array, 5)
# Interpolate Y and Yerr from file B to match the x values in file A
new_Y = interp_Y(x_array)
new_Yerr = interp_Yerr(x_array)

# Create the rebinned data as a new dataframe
rebinned_data = pd.DataFrame({
    'x': x_array,
    'Y': new_Y,
    'Yerr': new_Yerr
})

# Save the rebinned data to a new file (discarding Xerr)
new_fn = f"{name}_rebinned{ext}"
new_fn = "bl6_flux_2025B_Aug_rebinned_4m.txt"
rebinned_data.to_csv(new_fn, sep='\t', index=False, float_format='%.6f')

print("Rebinned data has been saved to " + new_fn)

