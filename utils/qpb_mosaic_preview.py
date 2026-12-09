#!/usr/bin/env python3
"""Preview of the QPB-subtracted, exposure-corrected mosaic.

Usage: qpb_mosaic_preview.py MOSAIC.fits OUTPUT.png [--label TEXT]
Gaussian smoothing with sigma = 2 pixels (non-finite pixels excluded from the
smoothing, then masked in the display). Negative values are kept.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter

SIGMA = 2.  # Gaussian sigma in pixels

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("mosaic")
parser.add_argument("output")
parser.add_argument("--label", default="")
args = parser.parse_args()

data, header = fits.getdata(args.mosaic, header=True)
data = np.asarray(data, dtype=float)
good = np.isfinite(data)
weight = gaussian_filter(good.astype(float), sigma=SIGMA, mode="constant", cval=0.)
smoothed = gaussian_filter(np.where(good, data, 0.), sigma=SIGMA, mode="constant", cval=0.)
smoothed = np.divide(smoothed, weight, out=np.full(data.shape, np.nan), where=weight > 0)
smoothed = np.ma.masked_where(~good | ~np.isfinite(smoothed), smoothed)  # mask after smoothing
vmin, vmax = np.percentile(smoothed.compressed(), (1, 99.5)) if smoothed.count() else (0., 1.)

fig = plt.figure(figsize=(7, 6), constrained_layout=True)
ax = fig.add_subplot(1, 1, 1, projection=WCS(header).celestial)
cmap = plt.get_cmap("inferno").copy()
cmap.set_bad("black")
im = ax.imshow(smoothed, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
ax.set_xlabel("Longitude")
ax.set_ylabel("Latitude")
fig.colorbar(im, ax=ax, label=str(header.get("BUNIT", "native rate units")))
fig.suptitle("%s\nQPB-subtracted, exposure-corrected; Gaussian sigma=%g pixels" % (args.label, SIGMA))
fig.savefig(args.output, dpi=140)
