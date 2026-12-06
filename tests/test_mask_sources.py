"""Control-flow tests for mask_sources with stand-in SAS commands.

No SAS and no real observation data: synthetic FITS files carry only the EVENTS
header keys the preflight reads, and cheese/merge/region/makemask/python are
shell stand-ins that log their calls to $CALLS.  Run: python3 -m pytest tests
"""
import os
import stat
import subprocess
from pathlib import Path

import pytest
from astropy.io import fits

ROOT = Path(__file__).resolve().parent.parent
FAKE = """#!/usr/bin/env bash
echo "$(basename "$0") $*" >> "$CALLS"
case "$(basename "$0")" in
    cheese)
        if [[ -n ${FAIL_CHEESE:-} ]]; then echo "** edetect_chain: error (TEST), simulated child failure"; fi
        echo "** cheese: warning (TEST), harmless"
        if [[ " $* " == *" keepinterfiles=yes "* ]]; then touch emllist.fits; fi
        if [[ -n ${EMPTY_ROWS:-} ]]; then
            for a in "$@"; do
                if [[ $a == *file=*-allevc.fits ]]; then
                    prefix=${a#*=}; prefix=${prefix%-allevc.fits}
                    python3 "$PRODUCTS" "$EMPTY_ROWS" "$prefix"
                    echo "** makemask: error (NoREGIONrows), Region file extension has 0 rows"
                fi
            done
            if [[ -n ${EXTRA_ERROR:-} ]]; then echo "** makemask: error (NoInfile), missing"; fi
        fi ;;
    makemask)
        if [[ -n ${EMPTY_ROWS:-} ]]; then
            for a in "$@"; do
                if [[ $a == imagefile=* ]]; then
                    prefix=${a#*=}; prefix=${prefix%-fovimt.fits}
                    python3 "$PRODUCTS" "$EMPTY_ROWS" "$prefix"
                    echo "** makemask: error (NoREGIONrows), Region file extension has 0 rows"
                fi
            done
        fi
        exit "${MAKEMASK_STATUS:-0}" ;;
    region) exit "${REGION_STATUS:-0}" ;;
    merge)
        for a in "$@"; do if [[ $a == outset=* ]]; then touch "${a#outset=}"; fi; done ;;
esac
exit 0
"""


def make_obs(base, obsid, tstart, ra=10.0, dec=-5.0):
    analysis = base / obsid / "analysis"
    analysis.mkdir(parents=True)
    header = fits.Header({"OBS_ID": obsid, "TSTART": tstart, "RA_PNT": ra, "DEC_PNT": dec})
    for name in ("mos1S001-allevc.fits", "pnS003-allevc.fits"):
        fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(name="EVENTS", header=header)]).writeto(analysis / name)
    (analysis / "pnS003-allevcoot.fits").touch()
    (analysis / "atthk.fits").touch()
    return base / obsid


@pytest.fixture
def env(tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name in ("cheese", "merge", "region", "makemask", "python"):
        (bindir / name).write_text(FAKE)
        (bindir / name).chmod(0o755)
    calls = tmp_path / "calls.log"
    calls.touch()
    environ = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}", CALLS=str(calls),
                   PRODUCTS=str(ROOT / "tests" / "fake_products.py"))
    obs = tmp_path / "obs"
    obs.mkdir()

    def run(*args, **extra):
        return subprocess.run(["bash", str(ROOT / "mask_sources"), "2000", "7000", *map(str, args)],
                              env={**environ, **extra}, capture_output=True, text=True, cwd=tmp_path)

    return obs, calls, run


def names(calls):
    return [line.split()[0] for line in calls.read_text().splitlines()]


@pytest.mark.parametrize("n", [1, 2, 3])
def test_one_two_three_observations(env, n):
    obs, calls, run = env
    dirs = [make_obs(obs, f"000{i}", 1000.0 + i) for i in range(n)]
    result = run(*dirs)
    assert result.returncode == 0, result.stderr
    assert "Completed" in result.stdout
    # per-obs cheese, one joint cheese, merges (attitude + 2 event + pnoot chains)
    assert names(calls).count("cheese") == n + 1
    assert names(calls).count("merge") == (n - 1) * 4
    assert names(calls).count("region") > 0 and names(calls).count("makemask") > 0
    assert (obs / "mosaic_2-7keV" / "diagnostics").is_dir()


def test_merge_in_time_order_not_obsid_order(env):
    obs, calls, run = env
    late = make_obs(obs, "0001", 5000.0)   # lowest ObsID but observed last
    early = make_obs(obs, "0002", 1000.0)
    assert run(late, early).returncode == 0
    first_merge = next(l for l in calls.read_text().splitlines() if l.startswith("merge"))
    assert f"set1={early}/" in first_merge and f"set2={late}/" in first_merge


def test_child_error_with_exit_zero_stops_before_regions(env):
    obs, calls, run = env
    dirs = [make_obs(obs, "0001", 1.0), make_obs(obs, "0002", 2.0)]
    out = obs / "mosaic_2-7keV"
    out.mkdir()
    for stale in ("emllist.fits", "emllist_fixd_filt.fits", "pnS003-fovimt.fits"):
        (out / stale).touch()   # stale products from an earlier run must not rescue it
    result = run(*dirs, FAIL_CHEESE="1")
    assert result.returncode != 0
    assert "edetect_chain: error (TEST)" in result.stderr
    assert "Completed" not in result.stdout
    assert set(names(calls)) == {"cheese"} and names(calls).count("cheese") == 1
    assert (out / "emllist_fixd_filt.fits").exists()   # unrelated files preserved


def test_warnings_are_not_fatal_and_old_output_is_not_rescanned(env):
    obs, calls, run = env
    assert run(make_obs(obs, "0001", 1.0)).returncode == 0
    # Second run: the log is reset, and "error" text from an old run cannot linger.
    log = obs / "mosaic_2-7keV" / "diagnostics" / "mask_sources.log"
    log.write_text("** cheese: error (OLD), from an earlier run\n")
    assert run(obs / "0001").returncode == 0


def test_stale_curated_list_is_ignored(env):
    obs, calls, run = env
    out = obs / "mosaic_2-7keV"
    out.mkdir()
    (out / "emllist_fixd_filt.fits").touch()
    assert run(make_obs(obs, "0001", 1.0)).returncode == 0
    regions = [l for l in calls.read_text().splitlines() if l.startswith("region")]
    assert regions and all("emllist.fits:SRCLIST" in l for l in regions)
    assert not any("fixd_filt" in l for l in regions)


def test_missing_native_list_stops(env):
    obs, calls, run = env
    out = obs / "mosaic_2-7keV"
    out.mkdir()
    (out / "emllist_fixd_filt.fits").touch()
    # a cheese that writes nothing: the stale curated list must not be used instead
    (obs.parent / "bin" / "cheese").write_text("#!/usr/bin/env bash\necho \"cheese $*\" >> \"$CALLS\"\n")
    result = run(make_obs(obs, "0001", 1.0))
    assert result.returncode != 0 and "emllist.fits" in result.stderr
    assert "region" not in names(calls)


def test_pointing_separation_checked_before_processing(env):
    obs, calls, run = env
    a = make_obs(obs, "0001", 1.0, ra=10.0, dec=0.0)
    b = make_obs(obs, "0002", 2.0, ra=10.0, dec=0.05)   # 3 arcmin apart
    result = run(a, b)
    assert result.returncode != 0 and "maxsep" in result.stderr
    assert names(calls) == [] and not (obs / "mosaic_2-7keV").exists()
    assert run(a, b, "maxsep=5").returncode == 0   # limit is configurable


def test_duplicates_rejected_before_processing(env):
    obs, calls, run = env
    a = make_obs(obs, "0001", 1.0)
    alias = obs / "alias"
    alias.symlink_to(a)
    result = run(a, alias)
    assert result.returncode != 0 and "Duplicate observation directory" in result.stderr
    b = make_obs(obs, "0002", 2.0)
    for name in ("mos1S001-allevc.fits", "pnS003-allevc.fits"):
        with fits.open(b / "analysis" / name, mode="update") as hdul:
            hdul["EVENTS"].header["OBS_ID"] = "0001"
    result = run(a, b)
    assert result.returncode != 0 and "Duplicate ObsID" in result.stderr
    assert names(calls) == [] and not (obs / "mosaic_2-7keV").exists()


@pytest.mark.parametrize("limit", ["nan", "inf", "0", "-1"])
def test_invalid_pointing_limit_rejected(env, limit):
    obs, calls, run = env
    result = run(make_obs(obs, "0001", 1.0), f"maxsep={limit}")
    assert result.returncode != 0 and "finite positive" in result.stderr
    assert names(calls) == [] and not (obs / "mosaic_2-7keV").exists()


def cheeset_files(obs):
    return list(obs.rglob("*-cheeset.fits"))


@pytest.mark.parametrize("n", [1, 2])
def test_verified_empty_regions_recover_with_original_mask(env, n):
    obs, calls, run = env
    result = run(*[make_obs(obs, f"000{i}", 1.0 + i) for i in range(n)], EMPTY_ROWS="0")
    assert result.returncode == 0, result.stderr
    assert "Recovered" in result.stdout and "Completed" in result.stdout
    recovered = cheeset_files(obs)
    assert recovered
    for path in recovered:   # no exclusions: the coverage mask, unchanged
        mask = fits.getdata(str(path).replace("-cheeset", "-fovimtmask"))
        assert (fits.getdata(path) == mask).all()


def test_other_error_with_noregionrows_stays_fatal(env):
    obs, calls, run = env
    result = run(make_obs(obs, "0001", 1.0), EMPTY_ROWS="0", EXTRA_ERROR="1")
    assert result.returncode != 0 and "NoInfile" in result.stderr
    assert "Completed" not in result.stdout and cheeset_files(obs) == []
    assert "merge" not in names(calls)


def test_nonempty_region_is_not_recovered(env):
    obs, calls, run = env
    result = run(make_obs(obs, "0001", 1.0), EMPTY_ROWS="2")
    assert result.returncode != 0 and "NoREGIONrows" in result.stderr
    assert cheeset_files(obs) == [] and "merge" not in names(calls)


def test_helper_copies_mask_and_rejects_bad_inputs(tmp_path):
    import subprocess, sys
    helper = ROOT / "utils" / "recover_empty_mask.py"
    prefix = str(tmp_path / "pnS003")
    products = ROOT / "tests" / "fake_products.py"

    def call(nerr, rows="0"):
        subprocess.run([sys.executable, str(products), rows, prefix], check=True)
        return subprocess.run([sys.executable, str(helper), nerr, prefix], capture_output=True, text=True)

    assert call("1").returncode == 0
    out = fits.getdata(f"{prefix}-cheeset.fits")
    assert out[0].sum() == 0 and out[1:].min() == 1   # original coverage values kept
    (tmp_path / "pnS003-cheeset.fits").unlink()
    assert call("2").returncode != 0 and not (tmp_path / "pnS003-cheeset.fits").exists()
    assert call("1", rows="3").returncode != 0 and not (tmp_path / "pnS003-cheeset.fits").exists()
    (tmp_path / "pnS003-fovimt.fits").unlink()
    assert subprocess.run([sys.executable, str(helper), "1", prefix], capture_output=True).returncode != 0


def test_joint_cheese_is_noclobber_individual_is_not(env):
    obs, calls, run = env
    assert run(make_obs(obs, "0001", 1.0), make_obs(obs, "0002", 2.0)).returncode == 0
    cheeses = [l for l in calls.read_text().splitlines() if l.startswith("cheese")]
    assert len(cheeses) == 3
    assert [("--noclobber" in l.split()) for l in cheeses] == [False, False, True]


def test_nonzero_makemask_after_noregionrows_recovers(env):
    obs, calls, run = env
    result = run(make_obs(obs, "0001", 1.0), EMPTY_ROWS="0", MAKEMASK_STATUS="1")
    assert result.returncode == 0, result.stderr
    assert "Recovered" in result.stdout and cheeset_files(obs)


def test_nonzero_makemask_with_nonempty_region_stays_fatal(env):
    obs, calls, run = env
    result = run(make_obs(obs, "0001", 1.0), EMPTY_ROWS="2", MAKEMASK_STATUS="1")
    assert result.returncode == 1 and cheeset_files(obs) == []


def test_nonzero_status_without_sas_error_is_preserved(env):
    obs, calls, run = env
    result = run(make_obs(obs, "0001", 1.0), REGION_STATUS="3")
    assert result.returncode == 3 and "Completed" not in result.stdout
    assert "makemask" not in names(calls)
    result = run(make_obs(obs, "0001", 1.0).parent / "0001", MAKEMASK_STATUS="4")
    assert result.returncode == 4 and "Completed" not in result.stdout


def test_helper_rejects_partial_nan_mask_and_inconsistent_rows(tmp_path):
    import subprocess, sys
    import numpy as np
    helper = ROOT / "utils" / "recover_empty_mask.py"
    prefix = str(tmp_path / "pnS003")
    products = ROOT / "tests" / "fake_products.py"

    def call():
        return subprocess.run([sys.executable, str(helper), "1", prefix], capture_output=True, text=True)

    subprocess.run([sys.executable, str(products), "0", prefix], check=True)
    mask = fits.getdata(f"{prefix}-fovimtmask.fits").copy()
    mask[1, 1] = np.nan   # some, not all, pixels non-finite
    fits.PrimaryHDU(mask).writeto(f"{prefix}-fovimtmask.fits", overwrite=True)
    assert call().returncode != 0 and not Path(f"{prefix}-cheeset.fits").exists()
    subprocess.run([sys.executable, str(products), "0", prefix], check=True)
    table = fits.BinTableHDU(np.zeros(2, dtype=[("X", "f4")]), name="REGION")
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(f"{prefix}-bkgregtdet.fits", overwrite=True)
    result = call()
    assert result.returncode != 0 and "disagree" in result.stderr
    assert not Path(f"{prefix}-cheeset.fits").exists()
