# Convergence: "converged" is not the same as "stopped changing"

These notes were part of AGENTS.md until 25 November 2026, when that file was cut
down to the working rules. The text is as it was there, under new headings;
every measurement keeps the commit it was made on.


SWAN's stationary stopping criteria judge how the iterations progress: `ACCUR`
measures changes in Hs and Tm; the default criterion `STOPC` also takes the
curvature into account. Both exist upstream. Under-relaxation (the `[alfa]` of
false time stepping) makes that change smaller, and that is exactly what it is
for. The test cannot tell those two causes apart. The extra curvature check of
`STOPC` does not prove that the balance closes either; the criterion is not
applied on the first iteration.

This is not an edge case here: most decks in this repository set `ALFA`.
Measured on `examples/nonlinear_interactions/quad/quad_dia1` with
`scripts/stop_check.py` (10 November 2026, commit `aea2500`), with the
upstream semi-implicit DIA (`QUADRUPLET 1 UPSTREAM`): with `ALFA=0.10` the run
stops after two iterations and with `ALFA=0.05` after ten, with the message
"accuracy OK in 100.00 %", while Hs at 25 km is then 1.278 m. `ALFA=0.01`
also stops too early: after 40 iterations it reports 100% at 1.403 m, while
the same run carried on for 1500 iterations ends at 1.923 m, 37% higher (and
after 3000 at the same value). With the fork's DIA (BF-62, the default) the
deck stops after 40 iterations at 1.410 m with `ALFA=0.01`, while its
balance lies at 1.933 m (residual 1e-8 when it is made to run 100 iterations
without `ALFA`; its own criterion stops it there after 28 iterations at
1.919 m): the false stop comes from the under-relaxation, not from the DIA.

The fork has an optional balance residual
(`balance residual energy rms ...` in PRINT; see
[doc/balance-residual-design.md](balance-residual-design.md)). The
computation is off by default. `NUMERIC ... RESIDUAL 0` only switches the
measurement on; a positive threshold also requires a small energy residual
before stopping. This is an extension of the fork, not upstream input. A small
mean residual does not guarantee convergence of all points or of the whole
spectrum. Operational decks get no general residual threshold.

The operational so-rp deck (`STOPC` with `CURVAT=0.001`, `NPNTS=98`,
`MXITST=40`, `ALFA=0.01`) stops too early. Measured on 10 November 2026
(commit `aea2500`) with `convergence_check.py` on the corrected deck, with
references of 80 and 160 forced iterations, over the wet output points (135;
122 at low water, 131 at 2 m/s): at four of the five conditions the deck
stops after 25 to 38 iterations, and the check gives `premature` there. At low water (NAP −2 m,
20 m/s) the reference hardly changes between 80 and 160 iterations (at most
6 mm), and the deck is 2.2 cm low on mean Hs, up to 8 cm at single points.
At 40 m/s it is 4.7 cm low on mean Hs, up to 24 cm, with 113 of the 135
points more than 1 cm off. At the reference condition, open or closed, the
mean is within 0.7 cm, but 44 points are more than 1 cm off (up to 16 cm).
At the reference condition and at 40 m/s some points are still moving
between 80 and 160 iterations (6 and 10 points by more than 1 cm, up to 10
and 23 cm), most of them in a cluster 12–26 m deep at x ≈ 36,000–37,000,
y ≈ 402,500–404,600, while the energy residual stays flat; a flat residual
does not tell whether that drift settles later, so the verdict rests on the
other points. At 2 m/s wind the deck does not reach
its criterion within 40 iterations (88%), and the check gives no verdict,
because the longer reference drifts away from its own equilibrium; wherever
the boundary waves do not arrive, which is at most output points, the peak
lies at the highest frequency: the upper limit of 1 Hz is too low there.
The manual (`swanuse.pdf` p. 23) asks for an
upper limit of at least 2.5 to 3 times the highest peak frequency.

The fork option `NUMERIC ... EXTRAP [nstep]` attacks the false stop itself
(see `src/swan_stop_extrapolation.f90`). Every [nstep] iterations it stores Hs
per point; from three checkpoints it takes the ratio r of the last two block
changes and estimates the change still to come as |D| r/(1 − r). A steady or
growing change (r ≥ 1), or a swing that does not get smaller, counts as going
on for 100 more blocks, so a drift below 1/100 of the tolerance per block
still passes. The iteration
stops only when that estimate is within the deck's own [dabs]/[drel] in
[npnts] percent of the wet points as well (under `NUMERIC ACCUR`, which has
no [dabs], the default [dabs] of `STOPC`). One iteration is too short for the
ratio: near convergence it jumps between −1 and 5 from noise. Measured on
10 November 2026 (commit `aea2500`) with `scripts/stop_check.py` and the
stopping numerics of so-rp (`STOPC DREL=0.01 CURVAT=0.001 NPNTS=98
ALFA=0.01`, with the default [dabs]), against references of 600 iterations
on the test models of `examples/testmodels`: on `sphys` (so-rp physics)
STOPC stops after 18 iterations up to 18 cm off and `EXTRAP 10` after 100
iterations within 1 mm; on `sq` after 7 (16 cm) against 50 (1 mm); on
`quad_dia1`, with the fork's DIA, after 40 (0.52 m) against 340 (4 mm).
With `DABS=0.00`, as in the so-rp deck, `quad_dia1` does not stop within 600
iterations: on its 41 wet points 98% means all of them, and one keeps an
estimate above 1% of its small Hs. Where the iteration never settles (`isl`,
the RESCALE floor behind an island) it runs to `MXITST` and says how many
points still move (50 with a steady or growing change), instead of
reporting convergence. The estimate is not a bound: an iteration
that slows down by itself, or a slow mode under a fast one, can still stop it
too early. Output is the
same at 1, 2, 4 and 8 threads and under MPI. On so-rp itself (`EXTRAP 10`,
`MXITST=200`, three conditions; 10 November 2026, commit `aea2500`) the test
is not met within 200 iterations: 89–96% of the wet points pass, against 98%
required. Against the 160-iteration reference the result then differs by at
most 0.5–6 cm (rms 0.1–0.6 cm), against 8–24 cm for the operational stop.
Since none of the runs met the test, the price of an honest stop on this deck
is not measured; it is more than the five times as many iterations (200
against 40) these runs took. Making the iteration itself
converge faster is the real remedy, not a stricter stop.

The residual does not replace the comparison everywhere: its floor depends on
the deck, so only a second run tells how much Hs still shifts. Note that the
reference of the convergence check must then itself keep iterating (an
unreachable `NPNTS` or a `RESIDUAL` threshold), or it stops just as early.
`so-rp_swan/matrix/convergence_check.py` checks this per condition with two
references from the same initial state: forced N and 2N iterations through
`NPNTS=101`, by default with `ALFA=0.01`. How much Hs still shifts between
those references counts per point as uncertainty; a verdict follows only if
the deviation of the operational run lies clearly above or below the 10 mm
limit even with that uncertainty (a choice of this fork, not an upstream
value). The check covers the wet output points, not the whole field or
spectrum; periods and direction are reported separately. Run it when a
change to numerics or source terms is meant to change how this deck
converges, or when the deck's settings change; check any other code change on
small models first (see Verification in [AGENTS.md](../AGENTS.md)).
`inconclusive`, like `premature` and
`not-converged`, gives a non-zero exit code.
