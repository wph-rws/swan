# The so-rp deck, and the defaults that changed between SWAN 41.31 and 41.51

These notes were part of AGENTS.md until 25 November 2026, when that file was cut
down to the working rules. The text is as it was there, under new headings;
every measurement keeps the commit it was made on.

## Changed defaults (41.31 → 41.51)

**Symptom:** a deck that does not choose its source terms itself gives a
different Hsig in 41.51 than in RWS 41.31, with identical input.

**Cause:** in **release 41.45** TU Delft changed a number of defaults (SWAN
release notes; the only trace in the upstream code is the version tag `42.00`
at `INKEYW ('STA','WESTH')` in `src/swanpre1.ftn`, upstream commit `2980d1a`;
in the fork that line has no tag, in [src/swanpre1.f90](../src/swanpre1.f90)):

1. Without a `GEN` command: **Van der Westhuysen et al. (2007)** instead of Komen et al. (1984): wind IWIND 3→5 (Yan), whitecapping IWCAP 1→7 (Alves-Banner, saturation-based).
2. Wind drag: **Wu (1982)** instead of the second-order polynomial fit (Zijlema et al., 2012), also when the deck chooses `GEN3 KOMEN`.
3. Triads: after a bare `TRIAD` command **DCTA** instead of LTA (ITRIAD 11→5); for every triad formulation the defaults `[urcrit]` 0.2 → 0.63 and `[urslim]` 0.01 → 0.1, unless the deck sets them; and the LTA of `ITRIAD=1` itself works differently. Since 41.45 it integrates the spectrum over a window of 60° around each direction instead of over all directions (`[dint]`); since 41.51 it also uses the coupling coefficient of Akrish et al. (2024) instead of that of Madsen and Sørensen (1993) (`IC`), adds an interaction with the third harmonic, and applies the group velocity once to the net transfer instead of to each term.

## Approaching 41.31 in 41.51

**Approaching 41.31 in 41.51:** choose the source terms explicitly and set what
the deck leaves open: `GEN3 KOMEN DRAG FIT`, and on the `TRIAD` line
`URCRIT=0.2 URSLIM=0.01` (with a bare `TRIAD` also `ITRIAD=11`; with
`ITRIAD=1` also `DINT=-1` and, after `URSLIM`, `IC=2`). `GEN3 KOMEN` alone is
not enough: the wind drag still changes. The third harmonic and the
group-velocity weighting of the `ITRIAD=1` LTA cannot be switched off from a
deck, so such a deck never matches 41.31 exactly; on the so-rp deck about 3 cm
remains (below).

## The operational so-rp deck

**The operational so-rp deck** (template from the Rijkswaterstaat production environment in
`so-rp_swan/par/operational/`, provenance in `PROVENANCE.md` there) chooses
`GEN3 KOMEN`, `WCAP KOMEN DELTA=1`, `TRIAD ITRIAD=1 TRFAC=0.8 CUTFR=2.5`,
`STOPC` with `MXITST=40` and `CDCAP=0.00275` itself. Of the list above, the
wind drag and the triad changes remain. Measured on 10 November 2026 with
the corrected deck, the fork at commit `aea2500` and upstream `43e9bbb`, both
built with gfortran 16.2 at `-O3` with OpenMP, 20 m/s from 310°, NAP +3.00 m,
barrier open; mean Hsig over the 130 output points that are wet in every run
(RWS 41.31 and upstream do not find five of the 135; see BF-56). Every run
stopped on its own stopping criterion after 36–38 iterations:

| Run | mean Hsig | against 41.31 per point |
|---|---|---|
| RWS 41.31A.1 | 1.602 m | |
| upstream 41.51 | 1.653 m (+3.2%) | up to 12.8 cm, rms 5.7 cm |
| fork | 1.651 m (+3.0%) | up to 12.5 cm, rms 5.6 cm |
| fork with `GEN3 KOMEN DRAG FIT` (without URCRIT/URSLIM) | 1.600 m (−0.1%) | up to 8.4 cm, rms 3.6 cm |
| fork `legacy-4131`: `DRAG FIT`, `DINT=-1`, `URCRIT=0.2`, `URSLIM=0.01`, `IC=2` | 1.575 m (−1.7%) | up to 9.7 cm, rms 4.2 cm |

The fork differs from upstream on this deck only through BF-63: it makes the
third-harmonic term of the `ITRIAD=1` LTA energy-conserving by default, and
with `TRIAD ... UPSTREAM` it gives exactly the values of upstream at all 130
points. BF-63 lowers mean Hsig by 0.2 cm, at single points by up to 2.5 cm
(rms 0.4 cm).

With `DRAG FIT` alone the mean agrees only because the triad changes happen to
cancel on average; point by point the fork still differs from 41.31 by up to
8 cm. The `legacy-4131` variant of `so-rp_swan/matrix/deck.py` sets
everything a deck can set. What remains is the third harmonic and the
group-velocity weighting of the `ITRIAD=1` LTA, which a deck cannot switch
off. On 11 November 2026 a test build of commit `20bfacb` with those two
parts written as in 41.31 reproduced RWS 41.31A.1 to within 0.06 mm at the
130 common wet points (rms 0.01 mm), so on this deck the whole difference
between the versions lies in the wind drag and the triads. Step by step from
`legacy-4131` without `DINT` and `IC` (then 1.535 m): integrating over all
directions lowered the mean to 1.510 m, the Madsen and Sørensen coefficient
raised it to 1.575 m, and the last two parts brought it to 1.602 m. With
`TRIAD ... UPSTREAM` the first three are 1.542, 1.515 and 1.583 m; the test
build has no third harmonic, so `UPSTREAM` does not change its last step.
(Patch and scripts: `doc/measurements/lta4131.patch`, `sorp_lta_chain.py`
and `sorp_compare_points.py`.)

## Grid and boundary of the operational deck

**Grid and boundary of the operational deck are wrong.** `CGRID CURVILINEAR
249 578` asks for one row and column more than `so-rp.rgf` has (249 × 578
points). RWS 41.31 and upstream report this at level 2 only and carry on
because `MAXERR = 2`; since BF-67 the fork treats it as a severe error
(level 3), so that the run only computes with `MAXERR = 3`. In 41.31 98%
of the wet grid points lie on average 49 m, and up to 248 m, away from their
position. The deck's boundary segments lie on that incorrectly read grid,
40–140 m inside the wet sea boundary of the correct one. The template this
repository uses, `so-rp_swan/par/so-rp_osk_org.swn`, is the operational deck
with exactly two corrections: `CGRID CURVILINEAR 248 577` and the boundary on
the wet sea boundary, `BOUND SEGMENT IJ 218 65 29 65` and `28 66 28 71`. SWAN
counts these grid indices from 0, and a segment must lie exactly on the edge:
one cell further inside, SWAN accepts it without a message but overwrites the
boundary spectrum in the first sweep, so that no waves enter at all
(`so-rp_swan/matrix/test_deck.py` checks the position against the bottom). At
the reference condition the two corrections change mean Hsig by less than 1 cm
(RWS 41.31: 1.608 m in production, 1.602 m corrected, over the same 130
points), but single points by up to 9 cm. This has been put to the maintainer of the operational deck. Compare
versions with the corrected template. Because production still runs the deck
as it is, the matrix also has two targets with the production deck itself
(`rws_4131_production` and `current_4151_production`, only run when named
with `--target`); `deck.py` accepts that deck only byte for byte, and changes
only `MAXERR = 2` into `MAXERR = 3`, so that the fork computes on the
incomplete grid as production does (for RWS 41.31 that changes nothing). With
it, the fork (commit `aea2500`) gives 1.656 m at the reference condition over
the same 130 points, against 1.608 m for RWS 41.31A.1 (measured 10 November
2026): the same +5 cm as on the corrected deck, up to 13 cm at single
points. On the production deck RWS 41.31 also finds the five other points
(1.619 m against 1.666 m over all 135). The deck "works" because the grid is
fine and smooth, so points shifted by some 50 m still lie in a plausible
place; the same shortage in another file can leave points at (0,0). The operational deck also only
runs with the RWS/DZL `swaninit`, which sets `#` as the comment character.

## Comparing versions

The corrected point search of the fork (BF-56) also locates five points that
upstream and RWS 41.31 miss on the corrected deck (135 output points in
total). When comparing versions, use their common wet points and report that
count; do not compare a mean over 130 points with a mean over 135.

> Always average over the wet points: dry points have Hsig = −9 (SWAN
> exception value `EXCV`), and a domain average that includes the −9 gives
> artificially low values.
