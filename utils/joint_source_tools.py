#!/usr/bin/env python3
"""Pointing checks and preliminary mosaics from existing joint cheese products."""

import argparse
from pathlib import Path
import sys

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
import numpy as np


def inspect_observations(paths, maxsep):
    if not np.isfinite(maxsep) or maxsep <= 0:
        raise ValueError("maxsep must be a positive finite number of arcminutes")
    observations, points, configurations = [], [], {}
    resolved = [path.resolve(strict=True) for path in paths]
    if len(set(resolved)) != len(resolved):
        raise ValueError("An observation directory was supplied more than once")
    for directory in resolved:
        events = sorted((directory / "analysis").glob("*-allevc.fits"))
        events = [p for p in events if p.name.startswith(("mos1", "mos2", "pn"))]
        if not events:
            raise ValueError(f"No cleaned event lists in {directory / 'analysis'}")
        start = np.inf
        for path in events:
            if path.name.startswith("pn"):
                oot = path.with_name(path.name.replace("-allevc.fits", "-allevcoot.fits"))
                if not oot.is_file():
                    raise FileNotFoundError(f"Matching pn OOT events missing: {oot}")
            with fits.open(path) as hdus:
                header = hdus["EVENTS"].header
                instrument = header["INSTRUME"]
                configuration = (header.get("FILTER"), header.get("DATAMODE"))
                if instrument in configurations and configurations[instrument] != configuration:
                    raise ValueError(f"Different filter or mode for {instrument}: {path}")
                configurations[instrument] = configuration
                point = SkyCoord(header["RA_PNT"] * u.deg, header["DEC_PNT"] * u.deg)
                points.append((path, point))
                if header["TSTART"] < start:
                    start, reference = header["TSTART"], point
        observations.append((start, directory, reference))
    greatest = 0.
    for i, (_, first) in enumerate(points):
        for _, second in points[i + 1:]:
            greatest = max(greatest, first.separation(second).arcmin)
    print(f"Maximum pairwise pointing separation: {greatest * 60:.2f} arcsec; "
          f"pipeline limit: {maxsep:g} arcmin", file=sys.stderr)
    if greatest > maxsep:
        raise ValueError("Pointing separation exceeds maxsep; review before merging")
    observations.sort(key=lambda item: item[0])
    reference = observations[0][2]
    print(f"{reference.ra.deg:.12f} {reference.dec.deg:.12f}")
    for _, directory, _ in observations:
        print(directory)


def mosaic(output, images):
    from scipy.ndimage import gaussian_filter

    # No extraction or background fitting: use only the maps made by cheese.
    totals = {mode: [None, None, None] for mode in ("unmasked", "masked")}
    display_totals = {mode: [None, None, None] for mode in totals}
    reference = None
    for image in images:
        prefix, band = image.stem.rsplit("-fovim", 1)
        paths = [image,
                 image.with_name(f"{prefix}-fovim{band}bkg.fits"),
                 image.with_name(f"{prefix}-fovim{band}exp.fits"),
                 image.with_name(f"{prefix}-cheese{band}.fits")]
        maps = []
        for path in paths:
            data, header = fits.getdata(path, header=True)
            data = np.asarray(data, dtype=float)
            wcs = WCS(header).celestial
            if reference is None:
                reference, shape = wcs, data.shape
                output_header = reference.to_header()
            if data.shape != shape or not reference.wcs.compare(wcs.wcs, tolerance=1e-9):
                raise ValueError(f"Maps do not share a sky grid: {path}. No extra maps were generated.")
            if not np.isfinite(data).all():
                raise ValueError(f"Nonfinite input map values: {path}")
            maps.append(data)
        counts, background, exposure, mask = maps
        smoothed = [gaussian_filter(array, 2.) for array in (counts, background, exposure)]
        for mode in totals:
            valid = exposure > 0
            if mode == "masked":
                valid &= mask > 0
            for i, array in enumerate((counts, background, exposure)):
                contribution = np.where(valid, array, 0.)
                if totals[mode][i] is None:
                    totals[mode][i] = contribution
                else:
                    totals[mode][i] += contribution
                contribution = np.where(valid, smoothed[i], 0.)
                if display_totals[mode][i] is None:
                    display_totals[mode][i] = contribution
                else:
                    display_totals[mode][i] += contribution
    diagnostic_directory = output / "diagnostics"
    diagnostic_directory.mkdir(parents=True, exist_ok=True)
    output_header["HISTORY"] = "Preliminary mosaic using cheese source-detection backgrounds, not ESAS QPB."
    for mode, (counts, background, exposure) in totals.items():
        rate = np.full(shape, np.nan)
        np.divide(counts - background, exposure, out=rate, where=exposure > 0)
        header = output_header.copy()
        header["BUNIT"] = "count/s"
        fits.writeto(diagnostic_directory / f"mosaic-{mode}.fits", rate, header, overwrite=True)
    render_mosaic(output, display_totals, reference)


def render_mosaic(output, totals, wcs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm

    views = []
    for mode in ("unmasked", "masked"):
        counts, background, exposure = totals[mode]
        rate = np.zeros_like(exposure)
        np.divide(counts - background, exposure, out=rate, where=exposure > 0)
        views.append(np.ma.masked_where(exposure <= 0, rate))
    positive = views[0].compressed()
    positive = positive[positive > 0]
    vmax = float(np.percentile(positive, 99.5)) if positive.size else 1.
    norm = PowerNorm(.5, vmin=0, vmax=vmax)
    cmap = plt.get_cmap("inferno").copy()
    cmap.set_bad("black")
    fig = plt.figure(figsize=(12, 6), constrained_layout=True)
    titles = ["Unmasked", "Masked"]
    for index, (view, title) in enumerate(zip(views, titles), start=1):
        ax = fig.add_subplot(1, 2, index, projection=wcs)
        im = ax.imshow(view, origin="lower", cmap=cmap, norm=norm)
        ax.set_title(title)
        ax.set_xlabel("Right ascension")
        ax.set_ylabel("Declination")
        fig.colorbar(im, ax=ax, label="Smoothed count rate")
    fig.suptitle("Background-subtracted, exposure-corrected mosaic | Gaussian σ=2 pixels\n"
                 "cheese detection background; negative rates retained in FITS and clipped in PNG")
    diagnostic_directory = output / "diagnostics"
    diagnostic_directory.mkdir(exist_ok=True)
    fig.savefig(diagnostic_directory / "mosaic-preview.png", dpi=140)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    inspect = sub.add_parser("inspect")
    inspect.add_argument("maxsep", type=float)
    inspect.add_argument("observations", type=Path, nargs="+")
    combine = sub.add_parser("mosaic")
    combine.add_argument("output", type=Path)
    combine.add_argument("images", type=Path, nargs="+")
    folder = sub.add_parser("folder")
    folder.add_argument("elow", type=int)
    folder.add_argument("ehigh", type=int)
    args = parser.parse_args()
    if args.command == "inspect":
        inspect_observations(args.observations, args.maxsep)
    elif args.command == "mosaic":
        mosaic(args.output, args.images)
    else:
        print(f"mosaic_{args.elow / 1000:g}-{args.ehigh / 1000:g}keV")


if __name__ == "__main__":
    main()
