#!/usr/bin/env python3
"""Preflight for mask_sources: check observations, print them in time order.

Usage: check_observations.py MAXSEP_ARCMIN OBS_DIRECTORY [OBS_DIRECTORY ...]

Reads RA_PNT, DEC_PNT, TSTART and OBS_ID from the EVENTS header of one cleaned
event file per observation (analysis/{mos1,mos2,pn}[SU]###-allevc.fits). Exits
non-zero if a directory or ObsID is repeated or any pair of pointings is
farther apart than MAXSEP_ARCMIN (a pipeline default, not a SAS requirement).
Prints the directories ordered by TSTART, one per line, for the cookbook merge.
"""
import glob
import itertools
import math
import os
import sys

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u


def read_header(directory):
    for instrument in ("mos1", "mos2", "pn"):
        files = sorted(glob.glob(f"{directory}/analysis/{instrument}[SU][0-9][0-9][0-9]-allevc.fits"))
        if files:
            return fits.getheader(files[0], "EVENTS")
    sys.exit(f"No cleaned event file in {directory}/analysis")


def main(maxsep, directories):
    if not math.isfinite(maxsep) or maxsep <= 0:
        sys.exit("maxsep must be a finite positive number of arcminutes")
    paths = [os.path.realpath(d) for d in directories]
    for path in sorted(set(paths)):
        if paths.count(path) > 1:
            sys.exit(f"Duplicate observation directory: {path}")
    obs = []
    for path in paths:
        header = read_header(path)
        obs.append((header["TSTART"], str(header["OBS_ID"]), path,
                    SkyCoord(header["RA_PNT"] * u.deg, header["DEC_PNT"] * u.deg)))
    ids = [o[1] for o in obs]
    for obsid in sorted(set(ids)):
        if ids.count(obsid) > 1:
            sys.exit(f"Duplicate ObsID {obsid} in the supplied directories")
    for a, b in itertools.combinations(obs, 2):
        sep = a[3].separation(b[3]).arcmin
        if sep > maxsep:
            sys.exit(f"Pointing separation {sep:.2f} arcmin between {a[1]} and {b[1]} "
                     f"exceeds maxsep={maxsep:g} arcmin")
    for _, _, path, _ in sorted(obs, key=lambda o: o[0]):
        print(path)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(float(sys.argv[1]), sys.argv[2:])
