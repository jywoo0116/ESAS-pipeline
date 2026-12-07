#!/usr/bin/env python3
"""Usage: check_observations.py MAXSEP_ARCMIN OBS_DIRECTORY ...

Exits if two directories hold the same OBS_ID or two pointings are more than
MAXSEP_ARCMIN apart; otherwise prints the directories in TSTART order, since
merge needs the earlier observation first (cookbook 10.2).
"""
import glob
import itertools
import sys

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

maxsep, directories = float(sys.argv[1]), sys.argv[2:]
observations = {}
for directory in directories:
    event = sorted(glob.glob(f"{directory}/analysis/*[SU][0-9][0-9][0-9]-allevc.fits"))[0]
    header = fits.getheader(event, "EVENTS")
    if header["OBS_ID"] in observations:
        sys.exit(f"OBS_ID {header['OBS_ID']} appears twice: {directory}")
    observations[header["OBS_ID"]] = (header["TSTART"], directory,
                                      SkyCoord(header["RA_PNT"] * u.deg, header["DEC_PNT"] * u.deg))
for (id_a, a), (id_b, b) in itertools.combinations(observations.items(), 2):
    if a[2].separation(b[2]).arcmin > maxsep:
        sys.exit(f"{id_a} and {id_b} are more than {maxsep:g} arcmin apart")
for _, directory, _ in sorted(observations.values(), key=lambda o: o[0]):
    print(directory)
