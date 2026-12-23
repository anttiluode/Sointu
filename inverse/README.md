# Inverse hunt

**Turn the question around. Instead of building a medium and asking whether it rings at the zeta zeros, take the zeros and solve backwards for the medium that must ring at them. Then look at its shape for the primes.**

![The media and their spectra](figure.png)

## Method

The medium is a 1D vibrating line, −ψ″ + V(x)ψ = Eψ, with V symmetric. For a symmetric medium the list of notes alone fixes V.

1. **The smooth medium** comes from the zeros' average density only, ρ(E) = log(E/2π)/2π, by Abel inversion: x(V) = ∫ ρ(E)/√(V − E) dE. It already rings at the evenly spaced "average zeros" to within 0.03.
2. **The exact medium** is the one closest to the smooth medium that rings exactly at the targets. It is found by Newton steps on the 200 constraints, taking the minimum-norm change in |a|² + 30|a″|² at each step (400 hat functions). The 4th-order finite-difference eigen solver reproduces the harmonic oscillator to 5 decimals.
3. **Targets:** the first 200 zeta zeros (14.13 to 396.38, from mpmath), 200 random-matrix (GUE) eigenvalues, 200 Poisson notes, and the evenly spaced fence, all mapped onto the zeros' average density.

| target | fitted? | worst note | departure from the smooth medium (rms) |
|---|---|---:|---:|
| zeta zeros | yes, 23 steps | 2.4e-6 | 7.7 |
| random matrix | yes, 48 steps | 1.3e-5 | 9.0 |
| Poisson | **no**: close pairs cannot ring in 1D | 72 | — |
| fence | yes, 3 steps | 1.1e-5 | 0.1 |

The broad shape of the zeros' medium (+14 at the centre, −9 to −12 at x = 3 and 6, −11 at 12) does not change when the grid goes from 300 to 600 hat functions or the smoothing changes tenfold. The fine detail does change.

## The hunt

Semiclassically, the width of the region a vibration of height V can fill is the Abel transform of the level density. Riemann's explicit formula writes the zeros' density as a sum of waves at lengths r log p, so a medium that "knew" the primes should have those lines in its width.

- **The notes carry the primes.** The staircase of these 200 zeros has lines at log 2, 3, 5 and 7 (heights 1.00, 0.66, 0.40 and 0.30), and nothing at the composites 6, 10 and 12. The random-matrix staircase has none.
- **The exact medium does not.** Its width wobbles 18 times less than the semiclassical width predicted from the same notes (0.15 vs 2.7). The two are uncorrelated (−0.005), and its spectrum shows no more prime lines than the random-matrix medium's.

## What it means

A medium that produces the zeros is easy to find. It's an ordinary, slightly rough string, and the random-matrix notes give one that looks about the same. The primes sit in the **notes**, not in any readable feature of the economical medium. The semiclassical medium that would show them is a different solution, with large square-root spikes at each level. That medium is fractal: Wu and Sprung (1993) found its dimension is about 1.5, and random-matrix notes give the same roughness.

For a TADS/Clockfield search, the inverse direction rules out one idea: no simple frozen field shape can be the place the primes live. The medium's depth runs from 10 to 400, while a TADS field's small-vibration stiffness V″(f) = 3f² − 1 never goes below −1, and the exact medium dips to −9. If the primes come from a medium, they must come from its periodic orbits (loops of length log p, as in [../network.py](../network.py)), not from the shape of a single line.

## Run

    python targets.py    # zeros and controls, about 20 s
    python inverse.py    # four fits, about 2 min on four processes
    python robust.py     # the zeros' medium on four grids
    python hunt.py       # line heights in the media's widths
    python check.py      # the same lines in the notes and in the semiclassical width
    python figure.py
