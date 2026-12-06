#!/usr/bin/env python
"""Render initial_diag FITS products: OUTPUT_DIRECTORY ELOW_EV EHIGH_EV.

Requires Astropy, NumPy, and Matplotlib from the initialized environment.
FITS inputs are read only; preview.png is overwritten when rendered again.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from astropy.io import fits
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("directory", type=Path)
parser.add_argument("elow", type=int)
parser.add_argument("ehigh", type=int)
args = parser.parse_args()
suffix = f"-diag-det-unfilt-{args.elow}-{args.ehigh}.fits"
paths = sorted(args.directory.glob("*" + suffix),
               key=lambda p: (p.name[:-len(suffix)].replace("-oot", ""),
                              p.name[:-len(suffix)].endswith("-oot")))
if not paths:
    parser.error("No matching initial_diag FITS images found")

rows = (len(paths) + 1) // 2
fig, axes = plt.subplots(rows, 2, figsize=(12, 5.5 * rows),
                         constrained_layout=True, squeeze=False)
obsid = ""
for path, ax in zip(paths, axes.flat):
    with fits.open(path) as hdul:
        data = np.array(hdul[0].data, dtype=float)
        obsid = obsid or hdul[0].header.get("OBS_ID", "")
    ny, nx = data.shape
    sy, sx = ny // 4, nx // 4
    view = data[:sy * 4, :sx * 4].reshape(sy, 4, sx, 4).sum(axis=(1, 3))
    positive = view[view > 0]
    vmax = max(1., float(np.percentile(positive, 99.5))) if positive.size else 1.
    im = ax.imshow(view, origin="lower", cmap="inferno",
                   norm=PowerNorm(.5, vmin=0, vmax=vmax), interpolation="nearest")
    name = path.name[:-len(suffix)]
    ax.set_title(f"{name} | {int(data.sum()):,} counts")
    ax.set_xlabel("Detector X (display pixels)")
    ax.set_ylabel("Detector Y (display pixels)")
    fig.colorbar(im, ax=ax, label="Counts per 4×4 input pixels")
    print(f"{path.name}: {int(data.sum()):,} counts")
for ax in list(axes.flat)[len(paths):]:
    ax.set_visible(False)
fig.suptitle(f"{obsid} | {args.elow}–{args.ehigh} eV | Unfiltered detector images\n"
             "4×4 display binning; independent square-root scales, clipped at 99.5th percentile",
             fontsize=13)
output = args.directory / "preview.png"
fig.savefig(output, dpi=140)
plt.close(fig)
print(f"Saved {output}")
