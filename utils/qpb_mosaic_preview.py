#!/usr/bin/env python3
"""Preview of the QPB-subtracted, exposure-corrected mosaic.

Usage: qpb_mosaic_preview.py MOSAIC.fits OUTPUT.png --exposure EXP.fits
       [--mask MASK.fits] [--binfactor N] [--label TEXT]
Gaussian smoothing with sigma = 2 pixels. The footprint is the finite pixels
with exposure > 0 (and mask > 0), block-reduced by --binfactor to the image
geometry; pixels outside it are left out of the smoothing and masked after it.
Zero or negative rate values inside the footprint are real and kept.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy.ndimage import gaussian_filter

SIGMA = 2.  # Gaussian sigma in pixels

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("mosaic")
parser.add_argument("output")
parser.add_argument("--exposure", required=True)
parser.add_argument("--mask")
parser.add_argument("--binfactor", type=int, default=1)
parser.add_argument("--label", default="")
args = parser.parse_args()


def footprint(path, shape, wcs):
    data, header = fits.getdata(path, header=True)
    data = np.asarray(data, dtype=float)
    valid = np.isfinite(data) & (data > 0)
    n = args.binfactor
    if n > 1:  # a binned pixel is valid if any of its input pixels is
        pad = [(0, -s % n) for s in valid.shape]
        valid = np.pad(valid, pad).reshape(
            (valid.shape[0] + pad[0][1]) // n, n, (valid.shape[1] + pad[1][1]) // n, n).any(axis=(1, 3))
    if valid.shape != shape:
        raise SystemExit("%s has shape %s after binning, image is %s" % (path, valid.shape, shape))
    # Centre and corner pixels vs the same blocks of input pixels: must agree within one image pixel.
    own = WCS(header).celestial
    tol = proj_plane_pixel_scales(wcs).max()
    for i in (0, (shape[1] - 1) / 2, shape[1] - 1):
        for j in (0, (shape[0] - 1) / 2, shape[0] - 1):
            ra, dec = wcs.all_pix2world(i, j, 0)
            ra2, dec2 = own.all_pix2world(n * i + (n - 1) / 2, n * j + (n - 1) / 2, 0)
            offset = np.hypot(((ra - ra2 + 180) % 360 - 180) * np.cos(np.radians(dec)), dec - dec2)
            if not offset <= tol:
                raise SystemExit("%s WCS does not match the image (offset %g deg at pixel %g,%g)" % (path, offset, i, j))
    return valid

data, header = fits.getdata(args.mosaic, header=True)
data = np.asarray(data, dtype=float)
if args.binfactor < 1:
    raise SystemExit("--binfactor must be >= 1")
image_wcs = WCS(header).celestial
good = np.isfinite(data) & footprint(args.exposure, data.shape, image_wcs)
if args.mask:
    good &= footprint(args.mask, data.shape, image_wcs)
weight = gaussian_filter(good.astype(float), sigma=SIGMA, mode="constant", cval=0.)
smoothed = gaussian_filter(np.where(good, data, 0.), sigma=SIGMA, mode="constant", cval=0.)
smoothed = np.divide(smoothed, weight, out=np.full(data.shape, np.nan), where=weight > 0)
smoothed = np.ma.masked_where(~good | ~np.isfinite(smoothed), smoothed)  # mask after smoothing
vmin, vmax = np.percentile(smoothed.compressed(), (1, 99.5)) if smoothed.count() else (0., 1.)

fig = plt.figure(figsize=(7, 6), constrained_layout=True)
ax = fig.add_subplot(1, 1, 1, projection=image_wcs)
cmap = plt.get_cmap("inferno").copy()
cmap.set_bad("black")
im = ax.imshow(smoothed, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax, interpolation="nearest")
ax.set_xlabel("Longitude")
ax.set_ylabel("Latitude")
fig.colorbar(im, ax=ax, label=str(header.get("BUNIT", "native rate units")))
fig.suptitle("%s\nQPB-subtracted, exposure-corrected; Gaussian sigma=%g pixels" % (args.label, SIGMA))
fig.savefig(args.output, dpi=140)
