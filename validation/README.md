# Validation against measurements

The other checks in this repository compare SWAN with itself: the CTest
references with an earlier run of the fork, the delta gate with upstream
41.51, and `examples/official_cases` with analytical solutions. None of them
tells whether SWAN comes close to what the sea did. This suite does: it runs
SWAN over cases with field measurements and scores the result against them.

It is not part of the normal test run. A case needs a download or local data
that only some machines have, and a real case can take minutes to hours. The
suite is run on purpose: before a release, and for a change that is meant to
change the physics or the numerics, to see whether that change brings SWAN
closer to the measurements or further from them.

## What a verdict means

For every case the runner computes, per quantity (Hm0, Tm01, Tm-1,0), the
bias, the root-mean-square error and the scatter index (rmse divided by the
mean observation) over the scored stations. The build under test fails when:

- a run does not complete (no `norm_end`, an error in PRINT, or no output);
- a score misses the coarse limits `rmse_max` or `bias_max` of the case,
  which say "broken", not "different";
- its rmse is worse than the recorded baseline by more than
  `regression_tol`. This is the real guard.

Reference builds (upstream 41.51, the operational RWS 41.31A.1) can be run in
the same call. They are reported side by side but do not decide the verdict:
they show what a given score means. A change that makes the fork better than
its baseline does not fail; record the new baseline in the same commit, with
the measurement in the commit message.

Model and observation are compared over the same frequency band: both
spectra are integrated over the band of the case, so a different frequency
range of the buoy does not show up as a model error. A wet output point
without any wave energy in the band (SWAN writes the exception value in
every frequency) has Hm0 = 0 and no defined periods; a dry point, a point
outside the grid, or a spectrum with no frequency inside the band has no
data and is not scored.

A score against measurements mixes model error with errors in the input
(wind, boundary, bathymetry) and in the measurement itself. A small change of
a score is therefore no proof that the physics got better or worse; it says
that the change is worth a closer look. The baseline compares like with like:
the same input, so a change of score comes from the build.

## Running it

```sh
python3 scripts/validate.py \
    --swan fork=build/bin/swan.exe \
    --swan upstream=.upstream/build_O3_gfortran16.2.0/bin/swan.exe \
    --swan rws4131=so-rp_swan/swan41.31A.1/swan_4131A_1_del_l64_i18_omp.exe
```

The first `--swan` is the build under test; every label must be different,
because a build runs in a directory of its own name. `--jobs N` runs up to N
SWAN runs of a case side by side, each on one thread. The report is written to
`build-validation-runs/report.md` (per case also `result.json`, with every
station and run). Downloads are kept in `~/.cache/swan-validation` or in
`$SWAN_VALIDATION_DATA`, and are checked against their SHA-256 each time.
`--case NAME` runs one case; `--require-all` turns a skipped case into a
failure, for a release check that must not pass by skipping. The same run
from pytest: `SWAN_VALIDATION=1 python3 -m pytest tests/test_validation.py`.
`--check-only`, which pytest runs at every commit, checks the manifests and
baselines without running anything.

After a deliberate change of the scores, record them with
`--update-baseline`, with the same builds as the baseline used. The baseline
keeps the date, the commit, the command and a hash and the compiler of each
binary, so that the numbers can be repeated.

## Cases

| case | what | data | cost |
|---|---|---|---|
| [haringvliet](cases/haringvliet.json) | estuary behind a shoal, 14 October 1982, four stationary cases, seven scored buoys | TU Delft test case, downloaded | a few seconds |
| [f32harin](cases/f32harin.json) | the same four cases on the triangular mesh of the TU Delft test case f32harin | TU Delft test cases, downloaded | a few seconds |
| [globex_a1](cases/globex_a1.json) | irregular waves breaking on a 1:80 laboratory beach (GLOBEX A1, Scheldt flume), 36 scored gauges, default triads (DCTA) and LTA | Zenodo 4009405, 498 MB, downloaded | a few seconds |
| [columbia_river](cases/columbia_river.json) | the Pacific coast of Washington and Oregon in the storm of 9-12 December 2015, 21 stationary hours on four nested grids, four scored buoys | USGS, NDBC, CDIP extract, 154 MB downloaded | about 1 minute per hour on one core |

Measured on 23 November 2026, the fork at commit `14c4d25`, upstream
`43e9bbb` and the operational RWS 41.31A.1, gfortran 16.2 at `-O3` for
the first two (see the files in [baselines](baselines/)). Bias / rmse; Hm0
in m, periods in s:

| case (pairs) | build | Hm0 | Tm01 | Tm-1,0 |
|---|---|---|---|---|
| haringvliet (22) | fork | +0.14 / 0.21 | +0.05 / 0.41 | +0.12 / 0.47 |
| | upstream 41.51 | +0.14 / 0.21 | +0.05 / 0.41 | +0.12 / 0.47 |
| | RWS 41.31A.1 | +0.16 / 0.23 | −0.31 / 0.68 | −0.55 / 0.84 |
| f32harin (22) | fork | +0.15 / 0.20 | +0.13 / 0.42 | +0.26 / 0.55 |
| | upstream 41.51 | +0.15 / 0.21 | +0.13 / 0.42 | +0.26 / 0.55 |
| | RWS 41.31A.1 | +0.13 / 0.19 | −0.08 / 0.50 | −0.16 / 0.56 |
| globex_a1 (72) | fork | +0.005 / 0.006 | +0.01 / 0.04 | +0.01 / 0.03 |
| | upstream 41.51 | +0.005 / 0.006 | +0.01 / 0.04 | +0.00 / 0.03 |
| | RWS 41.31A.1 | +0.005 / 0.007 | −0.03 / 0.05 | −0.04 / 0.06 |
| columbia_river (83) | fork | −0.41 / 1.01 | +0.68 / 0.90 | +0.35 / 0.74 |
| | upstream 41.51 | −0.41 / 1.01 | +0.68 / 0.90 | +0.35 / 0.74 |
| | RWS 41.31A.1 | −0.45 / 0.99 | +0.73 / 0.93 | +0.38 / 0.75 |

Haringvliet decks 02 to 04 leave the physics to the defaults, so each version
runs its own (41.31: Komen et al.; 41.51: Van der Westhuysen et al.). The
periods show the change of defaults of release 41.45 more than the wave
heights do. On Columbia River all three versions miss the storm in the same
way: the waves are too low near the shore (at Clatsop Spit by 0.7 m on
average) and the periods too long, so the input (ERA5 boundary, HRRR wind,
the 40.72 settings of the USGS model) matters there more than the version.
On GLOBEX's deck with the default triads (DCTA) the fork completes only
since BF-72; before it, it stopped with "water depth is NaN". Upstream
still writes NaN there, at points near the waterline beyond the scored
gauges, so its scores are not affected.

## Adding a case

A case is a JSON file in `cases/` and a baseline in `baselines/`; the runner
needs no change as long as the case fits what it can read. The manifest says:

- where the input comes from: a download (`url` and `sha256`), or local
  data under the directory that an environment variable names. Data that
  may not be redistributed are never committed; local-only data make the
  case SKIPPED on a machine that does not have them;
- which decks to run, and which output point is which station
  (`points_file`, `stations`, with role `score` or `boundary`);
- which observation belongs to which station in which run, and in what
  format (`observation_format`);
- the frequency band, the acceptance limits, and, per build label, how a
  deck must be translated for an older version (`deck_translation`).

Four more options cover cases whose data do not come as ready decks:

- `source` may be a list. The sources are unpacked into one directory in
  order, so a later one can add to an earlier one (the f32harin mesh next to
  the Haringvliet buoys). Besides `download` and `local` a source can be a
  small file committed in `validation/data/` (`repository`), for an extract
  of a large archive; the script that made it sits next to the case.
- `prepare` names a script that turns the raw sources into decks and
  observation files (`python3 -I script RAW OUT`). Its output is kept in the
  data directory under a name made from the contents of the sources (for a
  local file its name and checksum, for a local directory the name, size and
  time of each file, following symbolic links as the copy does), the way
  each is unpacked, the script and the manifest, so a change in any of them
  makes a new one.
- `requires` lists the Python modules that the preparation needs. The
  preparation runs with the same Python as the runner, in isolated mode
  (`-I`), which leaves out packages installed with `pip --user`. The runner
  checks the modules that way before it downloads anything, and skips the
  case with advice to use a virtual environment. GLOBEX needs numpy, pandas
  and scipy; the other cases need only the standard library:

  ```sh
  python3 -m venv ~/.venv-swan-validation
  ~/.venv-swan-validation/bin/python -m pip install numpy pandas scipy
  ~/.venv-swan-validation/bin/python scripts/validate.py --swan fork=build/bin/swan.exe
  ```
- `deck_edits` are pattern replacements applied to every deck for every
  build, for example to put a structured deck on an unstructured mesh.
- A run's `deck` may be a list: nested grids from coarse to fine, run in
  that order in one directory. Each output point keeps the spectrum of the
  finest grid that contains it.

Write down in the manifest how each choice was made (the `..._note` fields):
how the stations were matched, which records were taken, where the limits
come from. A reader must be able to check the case without the person who
made it.

## Candidates

Cases that fit this suite, with the state of their data on 23 November 2026:

- **so-rp, Sinterklaas storm of December 2013 and the storm closures
  1990-2023.** The operational deck of the Eastern Scheldt barrier, with
  wind and water level from the WTZ database and the boundary from the BG2
  regression (`so-rp_swan/bin/Hindcast_so-rp_swan.sh`); measurements at
  OS4, MRG and KEET in the same database, and the RWS 41.31A.1 hindcast
  stored next to them. Local data only, and about 85 s per half hour of
  storm. Needs an observation reader for the WTZ database and a deck
  generator for the half-hourly decks.
- **IJsselmeer, storms of January 2012 and December 2013.** Non-stationary
  SWAN 40.72 runs with WRF wind at five resolutions (van Laerhoven 2016,
  4TU, doi 10.4121/uuid:b2f40b99-f913-4d3d-a048-5ea41ee85f57, 13.7 GB).
  The measurements of those storms must come from Rijkswaterstaat; the
  open data set of Bottema (4TU, doi 10.4121/uuid:2933cb88-9018-45b4-8791-dc31929827c8)
  covers 1997-2006.
- **Amelander Zeegat.** Twelve SBW buoys (AZB11 to AZB62, 2003 to mid
  2019) and Ameland Westgat, with 10-minute Hm0, Tm-1,0, Tm02, Fp, mean
  direction and spreading, from the public RWS data distribution layer.
  A model for it is in SWIVT (cases f100 to f105) or in the RWS
  schematisation SWAN-Kuststrook.
- **SWIVT** (Deltares): about forty analytical, laboratory and field cases
  with measurements, the testbed the generic BOI method names for the
  validation of a new SWAN version. The case server is open only within
  the Deltares network.
- **La Parguera, Puerto Rico, 13 May to 11 July 2025** (Rivera Ramos et al.,
  Zenodo record 24170355, CC BY). A nonstationary run on a curvilinear grid
  of 6 m over a coral reef, with wind, water level, a friction field and
  TPAR boundaries: the only open case found that exercises the nonstationary
  path. The input is complete; the pressure-sensor observations are to be
  published as USGS data release 10.5066/P1C5QTMF, which did not resolve
  yet on 23 November 2026.
- **BOI 2023 schematisations** (Rijkswaterstaat, through the request form
  for model schematisations on iplo.nl). They are made for 41.31A.1 and
  use options that 41.51 refuses (`WIND ... DRAG WU`, `BREA WESTH`, the
  parameters of `WCAP WESTH`), so they need a deck translation.
