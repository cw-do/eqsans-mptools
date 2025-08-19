#!/usr/bin/env python3
"""
Plot SANS I(q) curves from *.Iq.dat files.

Features
- Log-log plot (x: q, y: intensity)
- Accepts either a single file OR a folder (globs for *.Iq.dat by default)
- Auto-detects delimiter (space/tab/comma) and skips 1–2 header rows (or any non-numeric lines)
- Handles files with 2–4 columns: [q, I, dI (optional), dQ (optional)]
- If dI is present, plots error bars; otherwise plots a line
- Legend names are the base filenames
"""

import argparse
import sys
from pathlib import Path
import re
import io

import numpy as np
import matplotlib.pyplot as plt


def is_numeric_line(line: str) -> bool:
    """Return True if the line appears to start with a numeric token."""
    s = line.strip()
    if not s:
        return False
    # Allow lines starting with comments
    if s.startswith(("#", "!", "%", ";")):
        return False
    # Replace commas with spaces to simplify tokenization
    s = s.replace(",", " ")
    first = s.split()[0] if s.split() else ""
    # Match floats like: 1, -1.2, 3.4e-5, .5, 5., 1E+03
    return bool(re.match(r"^[+\-]?(\d+(\.\d*)?|\.\d+)([eEdD][+\-]?\d+)?$", first))


def load_numeric_data(path: Path) -> np.ndarray:
    """
    Load numeric columns from a file.
    - Drops any non-numeric header lines (including the first 1–2 rows or more if needed)
    - Accepts space, tab, or comma as separators
    - Returns an NxM numpy array (M >= 2). Raises ValueError if not enough columns.
    """
    text_lines = path.read_text(errors="ignore").splitlines()

    # Keep only lines that look numeric at the start
    numeric_lines = [ln for ln in text_lines if is_numeric_line(ln)]

    if not numeric_lines:
        raise ValueError(f"No numeric data found in {path}")

    # Normalize delimiters: swap commas to spaces, collapse multiple spaces/tabs
    normalized = []
    for ln in numeric_lines:
        ln = ln.replace(",", " ")
        ln = re.sub(r"[ \t]+", " ", ln.strip())
        normalized.append(ln)

    buf = io.StringIO("\n".join(normalized))
    data = np.loadtxt(buf)

    # Ensure 2D even for single row
    if data.ndim == 1:
        data = data[None, :]

    if data.shape[1] < 2:
        raise ValueError(f"Expected at least 2 columns (q, I) in {path}, got {data.shape[1]}")

    return data


def plot_file(ax, filepath: Path):
    data = load_numeric_data(filepath)
    q = data[:, 0]
    I = data[:, 1]

    # Determine if we have dI (3rd column)
    dI = data[:, 2] if data.shape[1] >= 3 else None

    # Filter out non-positive values for log scales
    mask = (q > 0) & (I > 0)
    if dI is not None:
        # Ensure positive error bars and no zeros/negatives in I
        mask = mask & (dI >= 0)

    q, I = q[mask], I[mask]
    if dI is not None:
        dI = dI[mask]

    label = filepath.stem

    if dI is not None:
        ax.errorbar(q, I, yerr=dI, fmt='-', capsize=2, linewidth=1, label=label)
    else:
        ax.plot(q, I, '-', linewidth=1.2, label=label)


def main():
    parser = argparse.ArgumentParser(description="Plot I(q) from *.Iq.dat files.")
    parser.add_argument(
        "path",
        help="Path to a single file OR a folder. If folder, will plot all matching files.",
    )
    parser.add_argument(
        "--pattern",
        default="*Iq.dat",
        help="Glob pattern to search within a folder (default: *.Iq.dat).",
    )
    parser.add_argument(
        "--no-legend",
        action="store_true",
        help="Disable legend.",
    )
    parser.add_argument(
        "--save",
        metavar="PNG_PATH",
        help="If provided, save the figure to this path instead of showing.",
    )

    args = parser.parse_args()
    p = Path(args.path)

    files = []
    if p.is_file():
        files = [p]
    elif p.is_dir():
        files = sorted(p.glob(args.pattern))
    else:
        print(f"Error: {p} is not a file or directory.", file=sys.stderr)
        sys.exit(1)

    if not files:
        print(f"No files found using pattern '{args.pattern}' in {p}", file=sys.stderr)
        sys.exit(1)

    fig, ax = plt.subplots(figsize=(7, 5))

    for f in files:
        try:
            plot_file(ax, f)
        except Exception as e:
            print(f"Warning: skipping {f}: {e}", file=sys.stderr)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("q")
    ax.set_ylabel("intensity")
    ax.grid(True, which="both", linestyle=":", alpha=0.5)

    if not args.no_legend:
        ax.legend(frameon=True)

    # Title: directory or file name
    if p.is_dir():
        ax.set_title(str(p.resolve()))
    else:
        ax.set_title(p.stem)

    plt.tight_layout()

    if args.save:
        out = Path(args.save)
        out.parent.mkdir(parents=True, exist_ok=True)
        plt.savefig(out, dpi=200, bbox_inches="tight")
        print(f"Saved figure to {out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()

