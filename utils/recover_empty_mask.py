#!/usr/bin/env python3
"""Recovery for native makemask '** makemask: error (NoREGIONrows)'.

usage: recover_empty_mask.py NERRORS PREFIX [PREFIX ...]

PREFIX is an event-file name without '-allevc.fits'. A zero-row REGION table means
no source is excluded, so the coverage mask is the original one: copy
PREFIX-fovimtmask.fits to PREFIX-cheeset.fits. Everything is verified first and
nothing is written unless exactly NERRORS prefixes have an empty region (the number
of NoREGIONrows errors seen); a nonempty or missing table, or a missing or
mismatched coverage image, fails. Prefixes with a nonempty region are left to the
native makemask. No source is invented and no catalog is edited.
"""
import shutil
import sys

import numpy as np
from astropy.io import fits


def image(path):
    with fits.open(path) as hdul:
        for hdu in hdul:
            if hdu.data is not None and hdu.data.ndim == 2:
                return hdu.data.shape, bool(np.isfinite(hdu.data).all())
    raise ValueError(f"{path}: no 2-D image")


def region_rows(path):
    with fits.open(path) as hdul:
        return len(hdul["REGION"].data)


def main(nerrors, prefixes):
    empty = []
    for prefix in prefixes:
        regions = [f"{prefix}-bkgregt{s}.fits" for s in ("sky", "det")]
        try:
            rows = [region_rows(r) for r in regions]
        except (OSError, KeyError, TypeError) as exc:
            raise SystemExit(f"Cannot verify the REGION tables of {prefix}: {exc}")
        if (rows[0] == 0) != (rows[1] == 0):
            raise SystemExit(f"{prefix}: sky and detector REGION row counts disagree {rows}")
        if any(rows):
            continue  # nonempty: native makemask handles it
        shape, _ = image(f"{prefix}-fovimt.fits")
        mshape, mvalid = image(f"{prefix}-fovimtmask.fits")
        if shape != mshape or not mvalid:
            raise SystemExit(f"{prefix}: coverage image and mask do not match")
        empty.append(prefix)
    if len(empty) != nerrors:
        raise SystemExit(f"{nerrors} NoREGIONrows errors but {len(empty)} verified empty regions")
    for prefix in empty:
        shutil.copyfile(f"{prefix}-fovimtmask.fits", f"{prefix}-cheeset.fits")
        print(f"Recovered {prefix}: zero-row REGION, no sources excluded; "
              "copied fovimtmask.fits to cheeset.fits")


if __name__ == "__main__":
    if len(sys.argv) < 3 or not sys.argv[1].isdigit():
        raise SystemExit(__doc__)
    main(int(sys.argv[1]), sys.argv[2:])
