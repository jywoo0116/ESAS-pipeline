#!/usr/bin/env python3
"""Helper for point_spectra. Needs astropy and astropy-regions (pip: astropy regions numpy).

regions EVENTS SRC.reg BKG.reg WORKEVENTS
    Print: instrument (mos|pn), event file for evselect, source and background SAS
    expressions in event X/Y, source RA, Dec (deg). Regions are converted with the
    EVENTS X/Y table WCS. If the DSS CCDNR filter excludes CCDs present in the
    events (stale), write a copy without it to WORKEVENTS; the input is never changed.
    Rejects non-imaging SUBMODE, excluded (-) regions, and shapes other than one
    circle (source) and one rotated box (background); no other shapes are supported.
compat PHA1 RMF1 [PHA2 RMF2 ...]
    Fail unless CHANNEL, CHANTYPE, DETCHANS and RMF EBOUNDS (channels, E_MIN, E_MAX) agree.
check SRC.pi BKG.pi ARF RMF
    Print a summary; fail on non-positive BACKSCAL, zero-response ARF or RMF.
"""

import re
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from regions import CircleSkyRegion, RectangleSkyRegion, Regions

DSS = re.compile(r"^(DSTYP|DSUNI|DSVAL|DSFORM|DSREF)(\d+)$")


def event_wcs(hdr):
    n = {hdr[k]: k[5:] for k in hdr if k.startswith("TTYPE") and hdr[k] in ("X", "Y")}
    w = WCS(naxis=2)
    w.wcs.ctype = [hdr[f"TCTYP{n[c]}"] for c in "XY"]
    w.wcs.crval = [hdr[f"TCRVL{n[c]}"] for c in "XY"]
    w.wcs.crpix = [hdr[f"TCRPX{n[c]}"] for c in "XY"]
    w.wcs.cdelt = [hdr[f"TCDLT{n[c]}"] for c in "XY"]
    w.wcs.cunit = ["deg", "deg"]
    frame = hdr.get("RADESYS", hdr.get("RADECSYS"))
    if frame:
        w.wcs.radesys = str(frame).strip()
    if "EQUINOX" in hdr:
        w.wcs.equinox = hdr["EQUINOX"]
    return w


def read_region(path, kind, wcs):
    regs = Regions.read(path, format="ds9")
    if len(regs) != 1 or not isinstance(regs[0], kind):
        sys.exit(f"{path}: expected exactly one {kind.__name__} in sky coordinates")
    reg = regs[0]
    if not reg.meta.get("include", True):
        sys.exit(f"{path}: excluded (-) region; only an included region is supported")
    pix = reg.to_pixel(wcs)  # 0-based pixels; FITS/SAS physical X,Y are 1-based
    x, y = pix.center.x + 1, pix.center.y + 1
    if kind is CircleSkyRegion:
        return reg, f"((X,Y) IN circle({x:.6f},{y:.6f},{pix.radius:.6f}))"
    # DS9/regions box sizes are full widths; SAS selectlib box takes half widths.
    return reg, (f"((X,Y) IN box({x:.6f},{y:.6f},{pix.width / 2:.6f},{pix.height / 2:.6f},"
                 f"{pix.angle.to('deg').value:.6f}))")


def stale_ccdnr(hdr, ccds):
    nums = sorted({int(m.group(2)) for k in hdr if (m := DSS.match(k))})
    for i in nums:
        if str(hdr.get(f"DSTYP{i}", "")).strip() == "CCDNR":
            allowed = set()
            for part in str(hdr[f"DSVAL{i}"]).strip("{} ").split(","):
                lo, _, hi = part.partition(":")
                allowed.update(range(int(lo), int(hi or lo) + 1))
            if not ccds <= allowed:
                return i
    return None


def drop_dss(hdr, drop):
    cards = [(m.group(1), int(m.group(2)), hdr[k], hdr.comments[k])
             for k in list(hdr) if (m := DSS.match(k))]
    for k in [k for k in hdr if DSS.match(k)]:
        del hdr[k]
    new = {i: j for j, i in enumerate(sorted({c[1] for c in cards} - {drop}), 1)}
    for name, i, value, comment in cards:
        if i in new:
            hdr[f"{name}{new[i]}"] = (value, comment)
    if "NDSKEYS" in hdr:
        hdr["NDSKEYS"] = len(new)


def regions(events, src, bkg, work):
    with fits.open(events) as hdul:
        hdr = hdul["EVENTS"].header
        inst = {"EMOS1": "mos", "EMOS2": "mos", "EPN": "pn"}.get(hdr.get("INSTRUME"))
        if inst is None:
            sys.exit(f"{events}: INSTRUME={hdr.get('INSTRUME')} is not EMOS1/EMOS2/EPN")
        submode = str(hdr.get("SUBMODE", "")).upper()
        if "WINDOW" not in submode and "PARTIALW" not in submode:
            sys.exit(f"{events}: SUBMODE={hdr.get('SUBMODE')} is not an EPIC imaging "
                     "mode (full/large/small/partial window)")
        wcs = event_wcs(hdr)
        sreg, sexpr = read_region(src, CircleSkyRegion, wcs)
        _, bexpr = read_region(bkg, RectangleSkyRegion, wcs)
        used = events
        stale = stale_ccdnr(hdr, set(np.unique(hdul["EVENTS"].data["CCDNR"]).tolist()))
        if stale:
            print(f"{events}: stale DSS CCDNR filter (DSTYP{stale}, DSVAL{stale}="
                  f"{hdr[f'DSVAL{stale}']}) excludes CCDs present in the events; "
                  f"removed in {work}", file=sys.stderr)
            drop_dss(hdr, stale)
            hdul.writeto(work, overwrite=False)
            used = work
    c = sreg.center.transform_to("fk5")
    print(inst, used, sexpr, bexpr, f"{c.ra.deg:.9f}", f"{c.dec.deg:.9f}", sep="\n")


def compat(*files):
    """PHA1 RMF1 PHA2 RMF2 ...: all spectra must share channels, CHANTYPE and EBOUNDS."""
    ref = None
    for pha, rmf in zip(files[::2], files[1::2]):
        with fits.open(pha) as h:
            ch = np.asarray(h["SPECTRUM"].data["CHANNEL"])
            ctype = h["SPECTRUM"].header.get("CHANTYPE")
            nchan = h["SPECTRUM"].header.get("DETCHANS")
        with fits.open(rmf) as h:
            eb = h["EBOUNDS"].data
            cur = (ch, ctype, nchan, np.asarray(eb["CHANNEL"]),
                   np.asarray(eb["E_MIN"], float), np.asarray(eb["E_MAX"], float))
        if ref is None:
            ref, first = cur, pha
            continue
        same = (np.array_equal(cur[0], ref[0]) and cur[1] == ref[1] and cur[2] == ref[2]
                and np.array_equal(cur[3], ref[3])
                and np.allclose(cur[4], ref[4], rtol=1e-6, atol=0)
                and np.allclose(cur[5], ref[5], rtol=1e-6, atol=0))
        if not same:
            sys.exit(f"{pha}: CHANNEL/CHANTYPE/DETCHANS or RMF EBOUNDS differ from {first}")


def check(src, bkg, arf, rmf):
    for name, path in (("source", src), ("background", bkg)):
        with fits.open(path) as h:
            hdr = h["SPECTRUM"].header
            counts = h["SPECTRUM"].data["COUNTS"].sum()
            print(f"{name}: counts={counts:g} BACKSCAL={hdr['BACKSCAL']:.6g} "
                  f"EXPOSURE={hdr['EXPOSURE']:.6g}")
            if not hdr["BACKSCAL"] > 0:
                sys.exit(f"{path}: BACKSCAL is not positive")
    with fits.open(arf) as h:
        peak = np.max(h["SPECRESP"].data["SPECRESP"])
    with fits.open(rmf) as h:
        mat = next(x for x in h if "MATRIX" in x.name).data["MATRIX"]
        total = sum(float(np.sum(r)) for r in mat)
    print(f"ARF peak={peak:g} cm2; RMF matrix sum={total:g}")
    if not (peak > 0 and total > 0):
        sys.exit("Zero-area ARF or empty RMF")


if __name__ == "__main__":
    modes = {"regions": regions, "check": check, "compat": compat}
    if len(sys.argv) < 2 or sys.argv[1] not in modes or (
            sys.argv[1] != "compat" and len(sys.argv) != 6):
        sys.exit(__doc__)
    modes[sys.argv[1]](*sys.argv[2:])
