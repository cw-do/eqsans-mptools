#!/usr/bin/env python3
"""
Overlay I(x) and I(y) from multiple processed EQ-SANS NeXus files,
save per-file 2D images, and show figures on demand.

Geometry: processed values -> reshape(192, 256).T -> data shape (ny=256, nx=192)
I(x): sum over selected y-pixels
I(y): sum over selected x-pixels
"""

import argparse
from pathlib import Path
import h5py
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm


# ---------- Data loader for processed NeXus ----------
def load_data(filename):
    with h5py.File(filename, "r") as f:
        title = f["/mantid_workspace_1/title"][0]
        try:
            if hasattr(title, "decode"):
                title = title.decode("utf-8", errors="ignore")
        except Exception:
            pass
        rawdata = np.array(f["/mantid_workspace_1/workspace/values"][:], dtype=np.float64)
    # processed geometry: (192,256) -> transpose -> (ny=256, nx=192)
    data = rawdata.reshape(192, 256).T
    return data, title


def parse_range(spec, max_inclusive, name):
    """Parse 'a:b' in 1-based inclusive -> return 0-based inclusive (start, end)."""
    if spec is None:
        return 0, max_inclusive - 1
    if ":" not in spec:
        raise ValueError(f"--{name} must be 'start:end' (e.g., 45:100)")
    a, b = spec.split(":")
    a, b = int(a), int(b)
    if a > b:
        a, b = b, a
    if not (1 <= a <= max_inclusive and 1 <= b <= max_inclusive):
        raise ValueError(f"--{name} must be within 1..{max_inclusive}")
    return a - 1, b - 1


def save_and_optionally_show_2d(data, title, x0, x1, y0, y1, out_png, show=False):
    """Save a 2D image with highlighted sum bands; show in its own window if requested."""
    ny, nx = data.shape
    fig, ax = plt.subplots(figsize=(6.6, 5.4))
    # Safe LogNorm bounds
    if np.any(data > 0):
        vmin = max(1, np.nanmin(data[data > 0]))
        vmax = np.nanmax(data)
        if vmax <= 0:
            vmax = 1
    else:
        vmin, vmax = 1, 1
    im = ax.imshow(
        data,
        norm=LogNorm(vmin=vmin, vmax=vmax),
        extent=(0.5, nx + 0.5, 0.5, ny + 0.5),
        origin="lower",
        aspect="auto",
    )
    ax.set_title(f"EQSANS – {title}")
    ax.set_xlabel("Tube (x)")
    ax.set_ylabel("Pixel (y)")
    cbar = plt.colorbar(im, ax=ax, label="Counts")

    # highlight summed regions (1-based coords on axes)
    ax.axhspan(y0 + 1, y1 + 1, alpha=0.35, lw=1.5, label=f"sum-y: {y0+1}:{y1+1}")
    ax.axvspan(x0 + 1, x1 + 1, alpha=0.35, lw=1.5, label=f"sum-x: {x0+1}:{x1+1}")
    ax.legend(loc="upper right", framealpha=0.85)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    if not show:
        plt.close(fig)  # keep memory low when not showing
    return out_png


def main():
    p = argparse.ArgumentParser(description="Overlay I(x)/I(y) across processed EQ-SANS NeXus files")
    p.add_argument("nexus", nargs="+", help="Paths to processed .nxs files")
    p.add_argument("--sum-y", help="Y-pixel range (1-based inclusive) for I(x), e.g. 45:100 (default: all)")
    p.add_argument("--sum-x", help="X-pixel (tube) range (1-based inclusive) for I(y), e.g. 10:50 (default: all)")
    p.add_argument("--logy", action="store_true", help="Use logarithmic y-scale for 1D plots (when not normalized)")
    p.add_argument("--normalize", choices=["none", "max", "area"], default="none",
                   help="Curve normalization: none | max (divide by max) | area (divide by sum)")
    p.add_argument("--label-mode", choices=["title", "stem"], default="title",
                   help="Legend labels from NeXus title or file stem")
    p.add_argument("--out", default="overlay", help="Output prefix for saved PNGs")
    p.add_argument("--show", action="store_true", help="Open figure windows (2D per-file + 1D combined)")
    args = p.parse_args()

    # Containers for overlay curves
    Ix_list, Iy_list, labels = [], [], []
    ny_expected, nx_expected = None, None

    # First pass: load, compute, and save 2D images per file
    for fn in args.nexus:
        data, title = load_data(fn)  # shape (ny=256, nx=192)
        ny, nx = data.shape
        if ny_expected is None:
            ny_expected, nx_expected = ny, nx
            # parse ranges after first file so we know sizes
            y0, y1 = parse_range(args.sum_y, ny, "sum-y")
            x0, x1 = parse_range(args.sum_x, nx, "sum-x")
        elif (ny, nx) != (ny_expected, nx_expected):
            raise ValueError(f"Shape mismatch: {fn} has {data.shape}, expected {(ny_expected, nx_expected)}")

        # Save per-file 2D image (and show later if requested)
        stem = Path(fn).stem
        out_png = f"{args.out}_{stem}_image.png"
        save_and_optionally_show_2d(data, title, x0, x1, y0, y1, out_png, show=args.show)
        print(f"Saved 2D image: {out_png}")

        # Cross-sections
        Ix = data[y0:y1+1, :].sum(axis=0)  # length nx
        Iy = data[:, x0:x1+1].sum(axis=1)  # length ny

        # Normalization (if chosen)
        if args.normalize == "max":
            Ix = Ix / (Ix.max() if Ix.max() > 0 else 1)
            Iy = Iy / (Iy.max() if Iy.max() > 0 else 1)
        elif args.normalize == "area":
            Ix = Ix / (Ix.sum() if Ix.sum() > 0 else 1)
            Iy = Iy / (Iy.sum() if Iy.sum() > 0 else 1)

        Ix_list.append(Ix)
        Iy_list.append(Iy)
        labels.append(title if args.label_mode == "title" else stem)

    # Axes for 1D overlay
    x_pixels = np.arange(1, nx_expected + 1)
    y_pixels = np.arange(1, ny_expected + 1)

    # ----- Combined 1D overlay figure (I(x) and I(y) stacked) -----
    fig1d, (ax_ix, ax_iy) = plt.subplots(nrows=2, ncols=1, figsize=(10, 8), sharex=False)
    for Ix, lbl in zip(Ix_list, labels):
        ax_ix.plot(x_pixels, Ix, linewidth=1.2, label=lbl)
    if args.logy and args.normalize == "none":
        ax_ix.set_yscale("log")
    ax_ix.set_xlabel("Tube (x-pixel)")
    ax_ix.set_ylabel("Intensity" + (" (normalized)" if args.normalize != "none" else " (counts)"))
    ax_ix.set_title(f"I(x) overlay | sum over y={ 'all' if args.sum_y is None else args.sum_y }")
    ax_ix.legend(framealpha=0.85)

    for Iy, lbl in zip(Iy_list, labels):
        ax_iy.plot(y_pixels, Iy, linewidth=1.2, label=lbl)
    if args.logy and args.normalize == "none":
        ax_iy.set_yscale("log")
    ax_iy.set_xlabel("Pixel (y)")
    ax_iy.set_ylabel("Intensity" + (" (normalized)" if args.normalize != "none" else " (counts)"))
    ax_iy.set_title(f"I(y) overlay | sum over x={ 'all' if args.sum_x is None else args.sum_x }")

    fig1d.tight_layout()
    out_overlay = f"{args.out}_IxIy_overlay.png"
    fig1d.savefig(out_overlay, dpi=150)
    print(f"Saved 1D overlay: {out_overlay}")

    # ----- Show figures if requested -----
    if args.show:
        # At this point, all per-file 2D figs are still open (each in its own window),
        # plus the combined 1D overlay figure. This single call shows them all.
        plt.show()
    else:
        # If not showing, close to free memory in batch runs
        plt.close(fig1d)


if __name__ == "__main__":
    main()

