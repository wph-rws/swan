# A slope with a shoal in spherical coordinates

`spherical.swn` is a grid of 20 x 12 cells of 0.005 degrees at 52 degrees
north (about 7 km by 7 km), with a bottom that slopes from 18 m to 4 m and a
shoal in the middle. Wind (12 m/s) and boundary waves (Hs 2 m, Tp 9 s) come
from the west-south-west, at an angle to the grid, so that the waves turn
over the slope and the shoal. It runs 15 iterations in less than a second and
writes Hs, mean direction and Tm01 on the computational grid and the 2D
spectrum in the middle.

The deck is here for the comparison with upstream
(`scripts/upstream_delta.py`). It is the only example deck with `COORDINATES
SPHERICAL`. In spherical coordinates the direction of a wave also turns
along a great circle; `DSPHER` adds that turning to the refraction, and it
reads the propagation velocities of all directions and frequencies at the
grid point for it, not only those of the sweep. A program that fills those
velocities for the sweep alone gives other output on this deck, and output
that changes with the number of threads, while every other example deck
stays the same. On this deck the fork gives the output of upstream `43e9bbb`
byte for byte (gfortran 16.2 at `-O3`, 21 November 2026, at the commit that
added the deck).
