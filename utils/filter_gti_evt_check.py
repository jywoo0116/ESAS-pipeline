#!/usr/bin/env python3
"""Check event counts and FLAG rejection before replacing a cleaned event list."""

import sys

import numpy as np
from astropy.io import fits


def main():
    if len(sys.argv) != 4:
        sys.exit("Usage: filter_gti_evt_check.py INPUT.fits FILTERED.fits MASK")
    source, filtered, mask_text = sys.argv[1:]
    mask = int(mask_text, 0)
    with fits.open(source) as before, fits.open(filtered) as after:
        flags_before = before["EVENTS"].data["FLAG"].astype(np.uint32)
        flags_after = after["EVENTS"].data["FLAG"].astype(np.uint32)
        expected = np.count_nonzero((flags_before & mask) == 0)
        rejected = np.count_nonzero(flags_after & mask)
        print(
            f"Events: {len(flags_before)} -> {len(flags_after)}; "
            f"removed: {len(flags_before) - len(flags_after)}"
        )
        print(
            f"Expected retained: {expected}; "
            f"remaining events failing FLAG mask {mask_text}: {rejected}"
        )
        if len(flags_after) != expected or rejected:
            sys.exit("FLAG verification failed; original event list retained.")


if __name__ == "__main__":
    main()
