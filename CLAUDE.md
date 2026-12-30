# ESAS pipeline

## Goal

A reusable Bash pipeline for XMM-Newton EPIC analysis with ESAS (SAS), run on
Palmetto. Stages: initialization, CIF/ODF setup, emproc/epproc, initial
diagnostics, soft-proton and event-quality filtering, cheese source detection
and masking, then combined products. Python helpers live in utils/.
Write the simplest code that fully serves its purpose: nothing more, nothing
less. Do not add options, checks, outputs, files or tests the owner did not ask
for; anything beyond the purpose needs the owner's approval first.

## Conventions

- Energy band: 2–7 keV.
- Combined products go under mosaic_2-7keV/. Its only subdirectory is
  diagnostics/, which holds the mosaic FITS files and previews.
- Previews: Gaussian smoothing with sigma = 2 pixels; region outlines in white.
- Quick-look mosaics (current stage): counts / exposure per instrument from the
  joint cheese maps, masked and unmasked, no background subtraction. A proper
  background-subtracted, instrument-combined image would follow the ESAS chain
  (mos/pnspectra, mos/pnback, rotdet2sky, mosaicmerge, binadaptmerge).
- Known SAS bug (confirmed by the XMM helpdesk): our SAS version uses MOS2's
  instrument ID for pn masks. Workaround: rerun `region` for pn with
  ID_INST == 1, then `makemask`. Keep this until SAS is upgraded and verified.
- Observation data and generated products never go in Git.

## Current work: mask_sources

1. Run cheese per observation, producing individual maps and attitude files.
2. Merge cleaned events and attitudes for closely aligned observations.
3. Run joint cheese for deeper point-source detection.
4. Regenerate each observation's masks from the joint source list.
5. Make quick-look masked/unmasked mosaics (see Conventions).

`mask_sources [ELOW_EV EHIGH_EV] [OBS_DIRECTORY ...] [PARAM=VALUE ...]` (energy
defaults to 2000 7000 eV; omitted cheese settings use cookbook values; any
cheese key=value is passed through, see `--help`) accepts
one cleaned exposure per instrument per observation. With no directories, use
the observation selected by `ESAS_init`. A Bash preflight (HEASoft ftkeypar/pget, awk haversine) rejects duplicate ObsIDs,
limits pairwise pointing separation (`maxsep=1` arcmin by default, a pipeline
choice), and orders observations by time. Joint cheese uses `--noclobber` to
preserve the merged attitude. All cheese runs keep interim files (step 4 needs
the coverage masks, step 5 the exposure maps). Native child errors are fatal,
except cheese's own makemask NoREGIONrows, since step 4 rebuilds every mask;
there an empty region keeps the coverage mask. There is no CI or synthetic test
suite; validate pipeline behavior with native runs on Palmetto.

## Next: spectra_back

`spectra_back [ELOW_EV EHIGH_EV] [mos1_exclude=none] [mos2_exclude=none]
[pn_exclude_quads=none] [mos1_regionfile=PATH] [mos2_regionfile=PATH]
[pn_regionfile=PATH]` runs mos/pnspectra then mos/pnback (cookbook 5.13.1-2)
for the ESAS_init observation, minus the mask_sources point-source tables.
Full field by default; a camera's regionfile (SAS DETX/DETY selection
expression, not DS9) restricts it and its basename sans extension labels that
camera's renamed products (P-fovt-LABEL.pi, P-LABEL.rmf, ...). MOS1 always excludes its failed CCDs by each exposure's DATE-OBS (CCD6
after 2005-03-09T01:30, CCD3 after 2012-12-11T06:51 UTC; UHB EPIC page);
`mos1_exclude` only adds to that. MOS2 CCDs and pn quadrants (1-4) are
user-chosen. Selections are passed identically to spectra and back. MOS and pn use the native default corner
files. Each exposure runs spectra, back, diagnostics and renaming in its own
subshell; a failure skips only that exposure, failures are listed at the end
and the exit status is nonzero.

## Next: qpb_mosaic

`qpb_mosaic [ELOW_EV EHIGH_EV] [OBS_DIRECTORY ...] [PARAM=VALUE ...]` makes a
preliminary QPB-subtracted, exposure-corrected mosaic from spectra_back
products (cookbook 7.1, 8.1). `stage=all` (default) runs rotdet2sky,
mosaicmerge (types 1/2/3, plus 6 with withcheese=yes) and binadaptmerge with QPB
on and SP/SWCX off; `stage=binadaptmerge mosaicdir=PATH` reruns only the final
task on existing mosaic-{fovim,expim,bkgim} files. Cookbook imaging
options are passed through (see `--help`), including binadaptmerge binning and
smoothing. The mosaic centre defaults to CRVAL1/2 of the input counts image
with the largest EXPOSURE (ftkeypar/pget); crval1/crval2 override, and a
non-equ coordsys requires them. pn OOT is applied by mosaicmerge. Components and
mosaic.list and the final science FITS (merged-rate, merged-sigma, and
merged-adapt when smoothing) go in mosaic_2-7keV; the log, commands, QDP and
merged-size map go in diagnostics/. Old products are never deleted. No proton, SWCX, fitting or previews.

An earlier draft is preserved on tag archive/mask-sources-review; it became
too long, and the aim is a simpler version.

## Next: point_spectra

`point_spectra EVENTS SOURCE.reg BACKGROUND.reg OUTPUT_PREFIX` makes a native
ungrouped point-source spectrum, background, RMF and ARF for one EPIC imaging
exposure (SAS user guide: evselect, backscale, rmfgen, arfgen), for XSPEC. SAS is
already initialised; no ESAS_init. DS9 FK5 regions (circle source, rotated box
background) are converted with the EVENTS X/Y table WCS by utils/point_spectra.py
(astropy, astropy-regions). The input events are passed unchanged to SAS.
Both commands use `.venv/bin/python` at the repository root when it exists, else
python3; they never create it. Optional setup where the SAS python lacks regions:
`python3 -m venv --system-site-packages .venv && .venv/bin/pip install regions`.
Validation is by native runs on Palmetto.

`combine_point_spectra OUTPUT_PREFIX SOURCE.pi ...` runs native epicspeccombine
on point_spectra products of one camera (MOS1, MOS2, pn separately; mixed INSTRUME
rejected). Background, RMF and ARF come from each spectrum's BACKFILE/RESPFILE/
ANCRFILE keywords. Writes combined source, background and RSP; no grouping, fitting
or variability analysis; individual products are kept.

## Reference

Follow the ESAS cookbook (v22.0, heasarc.gsfc.nasa.gov/docs/xmm/esas/) rather
than assumptions; cite the section when a choice rests on it.

## Working practice

- Claude writes code through GitHub; Codex reviews, runs and validates it on
  Palmetto; Claude assesses Codex's findings and revises where warranted;
  Codex rechecks only what the revision affects. The owner gives only the
  initial task and reviews at the PR; Claude and Codex go back and forth on
  the PR until it is final, without pausing for intermediate approval. The
  owner may merge at any stage.
- The task reaches Claude either (a) from the owner in a claude.ai chat:
  Claude pushes a feature branch and opens a PR with a "For Codex" section
  saying what to run; or (b) from Codex through the GitHub Action (@claude).
- Claude has no access to Palmetto and does not decide anything about the
  cluster (job submission, Slurm settings, site rules). Claude does not run
  SAS/ESAS; Codex runs everything and reports what it ran and its limits.
  Never claim a script was run or validated when it was not.
- Preserve working code. Make only task-relevant changes and concrete bug
  fixes; avoid stylistic churn and unrelated refactoring. No empty scaffolding.
- Use feature branches and PRs; never push to main, approve or merge PRs.
  Update the same PR for related revisions.
- From a claude.ai chat, Claude acts through the owner's GitHub account: begin
  each PR body and comment with a line saying it was written by Claude from the
  chat session, author commits as Claude, and never write the Action's trigger
  mention there (it would start a run as if the owner asked).
- This repository is public. Keep credentials, private paths beyond those
  already in the code, and unpublished data out of commits and logs. The
  Action authenticates with the owner's subscription via
  CLAUDE_CODE_OAUTH_TOKEN; do not add an API-credit fallback.
