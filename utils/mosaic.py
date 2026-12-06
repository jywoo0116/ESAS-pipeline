#!/usr/bin/env python3
"""Quick-look counts / exposure mosaics, one per instrument, from joint cheese maps.

Usage: mosaic.py OUTPUT_DIRECTORY JOINT-fovim<band>.fits ...
For each instrument writes <prefix>-mosaic-unmasked.fits, <prefix>-mosaic-masked.fits
(cheese mask applied) and <prefix>-mosaic-preview.png.
Quick look only: no background subtraction, and instruments are not combined
(that needs ESAS's filter/instrument exposure scaling; see combimage/mosaicmerge).
Needs the joint cheese run with keepinterfiles=yes, which keeps <prefix>-fovim<band>exp.fits.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter
import numpy as np

from mask_sources_preview import event_sky_wcs, region_outline


def mosaic(image, output_directory, sigma):
    prefix, band = image.stem.rsplit("-fovim", 1)
    counts, header = fits.getdata(image, header=True)
    counts = np.asarray(counts, dtype=float)
    exposure = np.asarray(fits.getdata(image.with_name(f"{prefix}-fovim{band}exp.fits")), dtype=float)
    keep = fits.getdata(image.with_name(f"{prefix}-cheese{band}.fits")) > 0
    wcs = WCS(header).celestial
    out_header = wcs.to_header()
    out_header["BUNIT"] = "count/s"
    out_header["HISTORY"] = "Quick look: counts / exposure, no background subtraction."

    # Smooth counts and exposure separately, then divide, for the preview.
    smoothed = [gaussian_filter(a, sigma, mode="constant", cval=0.) for a in (counts, exposure)]
    views = {}
    for mode, valid in (("unmasked", exposure > 0), ("masked", (exposure > 0) & keep)):
        rate = np.full(counts.shape, np.nan)
        np.divide(counts, exposure, out=rate, where=valid)
        fits.writeto(output_directory / f"{prefix}-mosaic-{mode}.fits", rate, out_header, overwrite=True)
        view = np.full(counts.shape, np.nan)
        np.divide(smoothed[0], smoothed[1], out=view, where=valid & (smoothed[1] > 0))
        views[mode] = view

    positive = views["unmasked"][views["unmasked"] > 0]
    vmax = float(np.percentile(positive, 99.5)) if positive.size else 1.
    norm = PowerNorm(.5, vmin=0, vmax=vmax)
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("black")
    fig = plt.figure(figsize=(12, 6), constrained_layout=True)
    sky_wcs = event_sky_wcs(image.with_name(f"{prefix}-allevc.fits"))
    with fits.open(image.with_name(f"{prefix}-bkgreg{band}sky.fits")) as hdus:
        rows = hdus["REGION"].data.copy()
    for index, (mode, view) in enumerate(views.items(), start=1):
        ax = fig.add_subplot(1, 2, index, projection=wcs)
        im = ax.imshow(view, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
        if mode == "unmasked":
            for row in rows:
                outline = region_outline(row, sky_wcs, wcs)
                if outline is not None:
                    ax.plot(*outline, color="white", linewidth=1.)
            ax.set_xlim(-.5, view.shape[1] - .5)
            ax.set_ylim(-.5, view.shape[0] - .5)
        ax.set_title(mode.capitalize())
        ax.set_xlabel("Right ascension")
        ax.set_ylabel("Declination")
        fig.colorbar(im, ax=ax, label="count/s per pixel")
    fig.suptitle(f"{prefix} | band {band} | counts / exposure, no background subtraction\n"
                 f"Gaussian σ={sigma:g} pixels applied to counts and exposure; shared square-root scale")
    output = output_directory / f"{prefix}-mosaic-preview.png"
    fig.savefig(output, dpi=140)
    plt.close(fig)
    print(f"Saved {prefix}-mosaic-unmasked.fits, {prefix}-mosaic-masked.fits and {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("images", type=Path, nargs="+")
    parser.add_argument("--sigma", type=float, default=2.,
                        help="Gaussian sigma in pixels for the preview (default: 2)")
    args = parser.parse_args()
    for image in args.images:
        mosaic(image, args.output_directory, args.sigma)


if __name__ == "__main__":
    main()
