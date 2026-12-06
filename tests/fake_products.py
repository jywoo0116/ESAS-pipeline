"""Stand-in for the files cheese/region leave behind: fake_products.py ROWS PREFIX."""
import sys

import numpy as np
from astropy.io import fits

rows, prefix = int(sys.argv[1]), sys.argv[2]
table = fits.BinTableHDU(np.zeros(rows, dtype=[("X", "f4")]), name="REGION")
for kind in ("sky", "det"):
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(f"{prefix}-bkgregt{kind}.fits", overwrite=True)
fits.PrimaryHDU(np.ones((4, 4), "f4")).writeto(f"{prefix}-fovimt.fits", overwrite=True)
mask = np.ones((4, 4), "f4")
mask[0] = 0   # coverage mask with an uncovered row
fits.PrimaryHDU(mask).writeto(f"{prefix}-fovimtmask.fits", overwrite=True)
