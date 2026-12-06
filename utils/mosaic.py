#!/usr/bin/env python3
"""Preliminary (counts - background) / exposure mosaics from joint cheese maps.

Usage: mosaic.py OUTPUT_DIRECTORY JOINT-fovim<band>.fits ...
Sums the cheese counts, background and exposure maps over the instruments given,
unmasked and with each instrument's cheese mask applied, and writes
mosaic-unmasked.fits, mosaic-masked.fits and mosaic-preview.png.
Preliminary only: backgrounds are cheese's source-detection maps (not ESAS
QPB/SWCX models), and MOS and pn exposures are summed without
cross-normalization.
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


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("images", type=Path, nargs="+")
    parser.add_argument("--sigma", type=float, default=2.,
                        help="Gaussian sigma in pixels for the preview (default: 2)")
    args = parser.parse_args()

    # totals[mode] = summed (counts, background, exposure), shape (3, ny, nx)
    totals = {"unmasked": 0., "masked": 0.}
    regions = []
    reference = None
    for image in args.images:
        prefix, band = image.stem.rsplit("-fovim", 1)
        counts, header = fits.getdata(image, header=True)
        background = fits.getdata(image.with_name(f"{prefix}-fovim{band}bkg.fits"))
        exposure = fits.getdata(image.with_name(f"{prefix}-fovim{band}exp.fits"))
        keep = fits.getdata(image.with_name(f"{prefix}-cheese{band}.fits")) > 0
        maps = np.array([counts, background, exposure], dtype=float)
        wcs = WCS(header).celestial
        if reference is None:
            reference = wcs
        elif not reference.wcs.compare(wcs.wcs, tolerance=1e-9):
            raise ValueError(f"{image} is not on the same sky grid as {args.images[0]}")
        valid = maps[2] > 0
        totals["unmasked"] = totals["unmasked"] + np.where(valid, maps, 0.)
        totals["masked"] = totals["masked"] + np.where(valid & keep, maps, 0.)
        with fits.open(image.with_name(f"{prefix}-bkgreg{band}sky.fits")) as hdus:
            rows = hdus["REGION"].data.copy()
        regions.append((event_sky_wcs(image.with_name(f"{prefix}-allevc.fits")), rows))

    header = reference.to_header()
    header["BUNIT"] = "count/s"
    header["HISTORY"] = "Preliminary: cheese detection backgrounds; MOS+pn exposures summed."
    views = {}
    for mode, (counts, background, exposure) in totals.items():
        rate = np.full(exposure.shape, np.nan)
        np.divide(counts - background, exposure, out=rate, where=exposure > 0)
        fits.writeto(args.output_directory / f"mosaic-{mode}.fits", rate, header, overwrite=True)
        smoothed = [gaussian_filter(array, args.sigma, mode="constant", cval=0.)
                    for array in (counts, background, exposure)]
        view = np.full(exposure.shape, np.nan)
        np.divide(smoothed[0] - smoothed[1], smoothed[2], out=view,
                  where=(exposure > 0) & (smoothed[2] > 0))
        views[mode] = view

    positive = views["unmasked"][views["unmasked"] > 0]
    vmax = float(np.percentile(positive, 99.5)) if positive.size else 1.
    norm = PowerNorm(.5, vmin=0, vmax=vmax)
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("black")
    fig = plt.figure(figsize=(12, 6), constrained_layout=True)
    for index, (mode, view) in enumerate(views.items(), start=1):
        ax = fig.add_subplot(1, 2, index, projection=reference)
        im = ax.imshow(view, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
        if mode == "unmasked":
            for sky_wcs, rows in regions:
                for row in rows:
                    outline = region_outline(row, sky_wcs, reference)
                    if outline is not None:
                        ax.plot(*outline, color="white", linewidth=1.)
            ax.set_xlim(-.5, view.shape[1] - .5)
            ax.set_ylim(-.5, view.shape[0] - .5)
        ax.set_title(mode.capitalize())
        ax.set_xlabel("Right ascension")
        ax.set_ylabel("Declination")
        fig.colorbar(im, ax=ax, label="count/s per pixel")
    fig.suptitle("(counts − background) / exposure | Gaussian σ="
                 f"{args.sigma:g} pixels; negative rates kept in FITS, clipped here\n"
                 "Preliminary: cheese backgrounds, MOS+pn exposures summed")
    output = args.output_directory / "mosaic-preview.png"
    fig.savefig(output, dpi=140)
    plt.close(fig)
    print(f"Saved mosaic-unmasked.fits, mosaic-masked.fits and {output}")


if __name__ == "__main__":
    main()
