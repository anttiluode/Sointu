# Two clocks

**Two PhiWorld cores pull or push according to their timing, but the timing does not hold. As they meet they trade energy, their beats change, the relative phase slips through opposite, and they bounce apart. No pair stayed bound.**

![Distance and relative phase of five pairs](figure.png)

The cores are the oscillons of [../atom](../atom/README.md), with the same equation, y_tt = ∇²y/(1 + 0.1y²) − y(1 + y)(2 + y), in 3D with axial symmetry (grid 0.4, step 0.1, sponge on the outer 8 units). A core's beat barely depends on its seed size: seeds of width 2.4–3.4 all settle at 1.24–1.25. It rises with age as the core radiates (1.216 at t = 100, 1.250 at 300, 1.283 at 780). So mismatched clocks are made by growing each core alone to a different age, then placing both 12 or 10 units apart on the axis.

This follows SointuAstra's two-clock runs, which first showed the pull depending on the phase offset.

## Results

| pair (ages) | beats | start offset | start distance | outcome |
|---|---|---:|---:|---|
| 300 / 300 | equal | 0 | 12 | merge at t ≈ 120 |
| 300 / 300 | equal | ½ turn | 12 | steady repulsion, phase stays at ½ |
| 300 / 300 | equal | 0.1 turn | 12 | approach to 9.6, phase slips, escape at 0.051 per unit time |
| 300 / 300 | equal | ¼ turn | 12 | phase drifts to ~1, escape at 0.027 |
| 300 / 400 | differ by 0.013 | 0 | 12 | approach to 9.2, escape at 0.057 |
| 300 / 500 | differ by 0.019 | 0 | 12 | approach to 10.5, escape at 0.036 |
| 300 / 500 | differ by 0.019 | ½ turn | 12 | repulsion throughout, escape at 0.029 |
| 300 / 700 | differ by 0.025 | 0 | 12 | approach to 11.0, escape at 0.024 |
| 150 / 700 | differ by 0.056 | 0 | 12 | phase turns 1.6 times while distance stays 11.2–12.6 for 250 units; then approach to 9.6 and escape at 0.052 |
| 300 / 400, 300 / 500 | 0.013, 0.019 | 0 | 10 | merge (t ≈ 54, 117) |
| 150 / 700 | 0.056 | 0 | 10 | escape |

Escape speeds are the slope of distance over the last 120 time units of the 600-unit runs.

- **The pull follows the timing.** In step pulls, opposite pushes. A re-analysis of SointuAstra's eleven pair runs gives the same sign in 73% of the strongest moments, and a range κ = 0.68 when left free. That matches the tail of the beat, κ = √(2 − ω²) = 0.44–0.70, rather than the floor √2.
- **Large mismatch averages the pull away.** With beats 0.056 apart the phase turned 1.6 times while the distance barely moved, as expected when cos(Δφ) keeps changing sign.
- **Close approach makes the timing slip.** In every run that approached, the clocks traded energy as they met. Because a core's beat depends on its energy, the faster clock became the slower one (the beat difference changed sign in each case), and the relative phase moved through opposite. The repulsion then won and the pair left at a constant speed.
- **Merging needs exact symmetry or a close start.** Equal clocks merged only when exactly in step; 0.1 turn apart was enough to bounce. Mismatched clocks merged only when started at 10, not 12.
- An early reading at t = 300 suggested mismatched clocks lock at opposite phase. The 600-unit runs show that was a slow passage, not a lock.

## What it means

A pair of these clocks has no resting distance. Generic pairs scatter, and the scattering is decided by timing, not by any force written into the equation. That is a clean example of motion caused by the relation between two clocks. It is also why no shells or bound pairs appear: the slip at close range always ends in repulsion.

The analogy to an exclusion rule (two identical clocks cannot share a place unless exactly in step) is suggestive and nothing more.

## Run

    python beat.py        # beat against seed width
    python pair.py        # 10 pairs, 300 time units each, runs/*.npz
    python pair.py long   # 7 pairs, 600 time units
    python analyse.py     # tables and results.json
    python figure.py

Each step takes under a minute on four processes.
