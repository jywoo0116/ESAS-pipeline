#!/usr/bin/env python3
"""Previews of cheese images with exclusion regions, and quick-look mosaics.

Usage: mask_sources_preview.py OUTPUT_DIRECTORY P-fovim<band>.fits ... [--label TEXT] [--mosaic]
Left panel: smoothed image with the white exclusion-region outlines; right panel:
the same after masking with P-cheese<band>.fits. Default image is counts
(P-<band>-preview.png). With --mosaic it is counts / exposure, using
P-fovim<band>exp.fits, and P-mosaic-{unmasked,masked}.fits are also written
(quick look: no background subtraction, one instrument per image).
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


def event_sky_wcs(event_path):
    """Read the WCS of the event X/Y coordinates used by the sky-region table."""
    header = fits.Header()
    with fits.open(event_path) as hdus:
        events = hdus["EVENTS"]
        for axis, name in enumerate(("X", "Y"), start=1):
            column = events.columns.names.index(name) + 1
            for source, target in (("TCTYP", "CTYPE"), ("TCRPX", "CRPIX"),
                                   ("TCRVL", "CRVAL"), ("TCDLT", "CDELT"),
                                   ("TCUNI", "CUNIT")):
                header[f"{target}{axis}"] = events.header[f"{source}{column}"]
    return WCS(header)


def region_outline(row, sky_wcs, image_wcs):
    """Project the tabulated circle/ellipse outline into zero-based image pixels."""
    shape = row["SHAPE"].strip().upper().lstrip("!+-")
    if shape == "FIELD":
        return None
    radii = np.atleast_1d(row["R"])
    if shape == "CIRCLE":
        a = b = radii[0]
        angle = 0.
    elif shape == "ELLIPSE":
        a, b = radii[:2]
        angle = np.deg2rad(np.atleast_1d(row["ROTANG"])[0])
    else:
        raise ValueError(f"Unsupported exclusion-region shape: {row['SHAPE']}")
    t = np.linspace(0, 2 * np.pi, 181)
    x = np.atleast_1d(row["X"])[0] + a * np.cos(t) * np.cos(angle) - b * np.sin(t) * np.sin(angle)
    y = np.atleast_1d(row["Y"])[0] + a * np.cos(t) * np.sin(angle) + b * np.sin(t) * np.cos(angle)
    ra, dec = sky_wcs.all_pix2world(x, y, 1)
    return image_wcs.all_world2pix(ra, dec, 0)


def preview(image_path, output_directory, sigma, label, mosaic):
    prefix, band = image_path.stem.rsplit("-fovim", 1)
    data, header = fits.getdata(image_path, header=True)
    data = np.nan_to_num(np.asarray(data, dtype=float))
    keep = fits.getdata(image_path.with_name(f"{prefix}-cheese{band}.fits")) > 0
    if data.shape != keep.shape:
        raise ValueError(f"Image and mask dimensions differ: {image_path}")
    wcs = WCS(header).celestial
    # Smooth at native resolution first, then mask for display.
    smoothed = gaussian_filter(data, sigma=sigma, mode="constant", cval=0.)
    valid = np.ones(data.shape, bool)
    if mosaic:
        exposure = np.asarray(fits.getdata(image_path.with_name(f"{prefix}-fovim{band}exp.fits")), dtype=float)
        smooth_exposure = gaussian_filter(exposure, sigma=sigma, mode="constant", cval=0.)
        out_header = wcs.to_header()
        out_header["BUNIT"] = "count/s"
        out_header["HISTORY"] = "Quick look: counts / exposure, no background subtraction."
        for mode, ok in (("unmasked", exposure > 0), ("masked", (exposure > 0) & keep)):
            rate = np.full(data.shape, np.nan)
            np.divide(data, exposure, out=rate, where=ok)
            fits.writeto(output_directory / f"{prefix}-mosaic-{mode}.fits", rate, out_header, overwrite=True)
        valid = (exposure > 0) & (smooth_exposure > 0)
        smoothed = np.divide(smoothed, smooth_exposure, out=np.full(data.shape, np.nan), where=valid)
    positive = smoothed[valid & (smoothed > 0)]
    vmax = float(np.percentile(positive, 99.5)) if positive.size else 1.
    norm = PowerNorm(.5, vmin=0, vmax=vmax)
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("black")
    fig = plt.figure(figsize=(12, 6), constrained_layout=True)
    axes = [fig.add_subplot(1, 2, index, projection=wcs) for index in (1, 2)]
    views = [np.ma.masked_where(~valid, smoothed), np.ma.masked_where(~(valid & keep), smoothed)]
    for ax, view, title in zip(axes, views, ["Smoothed + exclusion regions", "Smoothed after masking"]):
        im = ax.imshow(view, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
        ax.set_title(title)
        ax.set_xlabel("Right ascension")
        ax.set_ylabel("Declination")
        fig.colorbar(im, ax=ax, label="count/s per pixel" if mosaic else "Smoothed counts per pixel")
    sky_wcs = event_sky_wcs(image_path.with_name(f"{prefix}-allevc.fits"))
    region_count = 0
    with fits.open(image_path.with_name(f"{prefix}-bkgreg{band}sky.fits")) as hdus:
        for row in hdus["REGION"].data:
            outline = region_outline(row, sky_wcs, wcs)
            if outline is not None:
                axes[0].plot(*outline, color="white", linewidth=1.2)
                region_count += 1
    axes[0].set_xlim(-.5, data.shape[1] - .5)
    axes[0].set_ylim(-.5, data.shape[0] - .5)
    kind = "counts / exposure, no background subtraction" if mosaic else "counts, no exposure/background correction"
    fig.suptitle(f"{label or header.get('OBS_ID', '')} | {prefix} | band {band} | {kind}\n"
                 f"Gaussian σ={sigma:g} pixels; mask applied after smoothing; square-root scale")
    output = output_directory / (f"{prefix}-mosaic-preview.png" if mosaic else f"{prefix}-{band}-preview.png")
    fig.savefig(output, dpi=140)
    plt.close(fig)
    print(f"Saved {output}; exclusion regions overlaid: {region_count}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("images", type=Path, nargs="+")
    parser.add_argument("--sigma", type=float, default=2., help="Gaussian sigma in pixels (default: 2)")
    parser.add_argument("--label", help="Override the observation label for joint products")
    parser.add_argument("--mosaic", action="store_true",
                        help="Show counts / exposure and write the quick-look mosaic FITS files")
    args = parser.parse_args()
    if not np.isfinite(args.sigma) or args.sigma <= 0:
        parser.error("--sigma must be finite and greater than zero")
    for image_path in args.images:
        preview(image_path, args.output_directory, args.sigma, args.label, args.mosaic)


if __name__ == "__main__":
    main()
