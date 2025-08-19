#!/usr/bin/env python3
import argparse
import os
import numpy as np
import matplotlib.pyplot as plt

def main():
    parser = argparse.ArgumentParser(
        description="Plot one or more 3-column ASCII data files with x, Y, and Yerr."
    )
    parser.add_argument(
        "files",
        nargs="+",
        help="Input text file(s) (first row is header, then three columns: x, Y, Yerr)",
    )
    args = parser.parse_args()

    plt.figure()
    for fname in args.files:
        # Load data, skipping the header row
        data = np.loadtxt(fname, skiprows=1)
        x, y, yerr = data.T

        # Plot with error bars (line plot with errorbars)
        label = os.path.basename(fname)
        plt.errorbar(
            x, y, yerr,
            fmt='-',
            label=label,
            capsize=2
        )

    plt.xlabel("wavelength (Å)")
    plt.ylabel("intensity (a.u.)")
    plt.xscale("linear")
    plt.yscale("log")
    plt.legend()
    plt.grid(True, which="both", ls="--", lw=0.5)
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()

