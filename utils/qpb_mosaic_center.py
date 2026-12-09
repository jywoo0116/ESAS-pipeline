#!/usr/bin/env python3
"""Print the mean centre of sky images as CRVAL1 CRVAL2 (degrees) in a coordinate system.

Usage: qpb_mosaic_center.py equ|gal|ecl IMAGE.fits ...
"""
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

frames = {"equ": "icrs", "gal": "galactic", "ecl": "barycentrictrueecliptic"}
vectors = []
for path in sys.argv[2:]:
    header = fits.getheader(path)
    wcs = WCS(header).celestial
    ra, dec = wcs.all_pix2world((header["NAXIS1"] - 1) / 2, (header["NAXIS2"] - 1) / 2, 0)
    vectors.append(SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").cartesian.xyz.value)
mean = np.mean(vectors, axis=0)
mean /= np.linalg.norm(mean)
centre = SkyCoord(x=mean[0], y=mean[1], z=mean[2], representation_type="cartesian", frame="icrs")
centre = centre.transform_to(frames[sys.argv[1]]).spherical
print("%.6f %.6f" % (centre.lon.deg, centre.lat.deg))
