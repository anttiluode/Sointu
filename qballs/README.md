# Two Q-balls

**Make the clock complex and its beat becomes a conserved charge. Then the clocks behave like particles: they trade charge, fuse, pass through their antiparticles, and evaporate only when pushed past a sharp energy line.**

![Charge of each ball in six pairs](figure.png)

## The medium

This is the potential of the "Q-ball" preset in `complexphiworld2.py` (PhiWorld 2 Complex), in 3D with axial symmetry, on the same grid as [../clocks](../clocks/README.md):

    phi_tt = lap(phi) - (1 - 1.2|phi|^2 + 0.35|phi|^4) phi

A Q-ball is φ = f(r)e^{iωt}. Its charge Q = ∫ Im(φ* φ_t) is conserved by the U(1) symmetry; in the box it stayed constant to five digits whenever nothing reached the sponge. `profile.py` finds the exact profiles by shooting:

| ω | f(0) | radius | Q | E | E/Q |
|---:|---:|---:|---:|---:|---:|
| 0.60 | 1.66 | 7.45 | 2342 | 1552 | 0.66 |
| 0.70 | 1.70 | 4.00 | 411 | 333 | 0.81 |
| 0.80 | 1.68 | 2.70 | 147 | 138 | 0.94 |
| 0.85 | 1.60 | 2.35 | 103 | 101 | 0.99 |
| 0.90 | 1.45 | 2.20 | 80 | 81 | **1.02** |

Free quanta of the field have mass 1, so E/Q < 1 means a ball cannot break up into radiation. That is the lock: below ω ≈ 0.87 the ball is absolutely stable, above it only metastable. Bigger balls beat slower. A ball's charge sets its clock.

## Results (12 pairs, 300 time units each)

| pair | what happened |
|---|---|
| same ω = 0.8, opposite phase | steady repulsion; phase stays at ½ turn; not one unit of charge moves |
| same ω, quarter turn apart | charge flows 147/147 → 170/125, then they part. Their beats are now 0.78 and 0.82: the exchange reset both clocks |
| same ω, eighth of a turn | one takes most: 149/149 → 214/84. The small one, excited and near the line, evaporates at t ≈ 200 (84 → 8) |
| same ω, in phase, 10 or 14 apart | fuse into one ball (t = 28 and 136), shedding 17% of the charge as radiation; the new ball beats at 0.74 |
| ball and antiball (ω = ±0.8) | pass through each other at t ≈ 70, each losing 38%, and fly apart at 0.28; total charge stays exactly 0 |
| 0.75 / 0.80, 10 apart | the bigger, slower ball takes charge (236 → 290), then they fuse and lock to one beat, 0.72 |
| 0.75 / 0.80, 14 apart | phase rotates 2.3 turns, distance 14.0 → 14.6, charges flutter by ±1: the pull averages away |
| 0.80 / 0.85, 0.80 / 0.90, 0.75 / 0.85, 10 apart | a brief flow to the bigger ball (e.g. 152 → 158), then slow repulsion; the calm ball at ω = 0.91 kept Q = 76 for all 300 units |

Rules that came out:

- **Charge flows toward the slower clock**, the bigger ball, in every mismatched pair. Moving charge into the bigger ball lowers E/Q, so the flow releases energy (as in Ostwald ripening).
- **Between equal clocks, the phase sets the direction.** At an offset of ¼ or ⅛ turn, charge runs from the ball that leads to the one that lags. At 0 they fuse; at ½ they repel and exchange nothing.
- **No two-ball bound state formed at a distance.** Pairs either fuse into one ball or separate, as the real-field clocks did. But now separation leaves two permanent particles with new, fixed charges and beats, instead of two slowly ageing cores.

## Compared with the real-field clocks

| | real field (oscillons) | complex field (Q-balls) |
|---|---|---|
| what is conserved | nothing (energy only) | charge Q |
| single particle | ages: beat drifts 1.216 → 1.283 | permanent if E/Q < 1 |
| in phase | merge | fuse, shedding a fixed share |
| opposite phase | repel | repel, no exchange at all |
| mismatched, close | slip, bounce apart | charge flows to the slower clock, then fuse or part |
| antiparticle | none | pass through, partial annihilation |

## Run

    python profile.py    # exact Q-balls
    python pair.py       # 12 pairs, about 9 min on four processes
    python analyse.py    # tables and results.json
    python figure.py

Limits: axial symmetry only, so balls meet head-on; one grid (cell 0.4, about 2% error in a ball's charge); 300 time units.
