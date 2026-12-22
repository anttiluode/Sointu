# Can the PhiWorld core hold a second note?

**No. Within angular channels l = 0 to 4 it has one note, its own beat at ω ≈ 1.26, and no bound vibration below the vacuum floor √2.**

The core is SointuAstra's (the `core.py` and `volume.py` equation, T = 0.1, seed y = −2 exp(−(r/2.8)²)). The field lives in a double well with vacua at f = ±1; the seed is a bubble of the other vacuum, and it settles into an **oscillon** that beats below the floor, so it cannot radiate its main note away. Here it was grown to t = 400 and reproduces Astra's frequency: 1.258 (Astra 1.2566), swinging between −1.60 and +0.94.

## Method

An atom with a spectrum needs vibrations of the core that are also below √2, otherwise they leak out. The core is periodic, so small vibrations obey Floquet theory: after one period P a vibration is multiplied by a fixed matrix M. Eigenvalues of M with |λ| ≈ 1 and an eigenvector held in the core are bound vibrations. Waves in the box run into a sponge and come back weaker.

    v_tt = g(y)(v'' − l(l+1)v/r²) + (g'(y)∇²y − V''(y)) v,    g = 1/(1 + T y²),   δ = (v/r) Y_lm

- The linearisation agrees with a direct nonlinear difference to 1.4 × 10⁻⁵.
- Each case was run with grid spacing 0.1 and 0.05, box radius 40 and 60, and core age 250 and 400.
- For each case the 40 largest multipliers were sorted into **grid** (frequency near the grid's limit, about 2/h), **box** (|λ| < 0.95 or mostly outside r = 8), **zero** (the core shifted in time or space) and **bound** (anything else held in the core below √2).

## Results

| channel | bound vibrations | what is held in the core |
|---|---:|---|
| l = 0 | 0 | the core's own family: a real pair λ = 1.77 / 0.57 (see below) |
| l = 1 | 0 | the sideways shift of the core, λ = 0.9999 at ν = ±0.04 (expected; it would be 0 for an exactly periodic core) |
| l = 2, 3, 4 | 0 | nothing |

The same counts hold on both grids, in both boxes and at both ages.

**The l = 0 pair is the core ageing, not an instability.** Pushing the core along that Floquet vector and running the full nonlinear equation for 8 periods gives a difference that grows 1.0, 1.8, 2.9, 4.4, 6.2, 8.1, 9.9, 11.7, 13.7. Exponential growth at 1.77 would give 95. The steps settle to about 1.8 per period: linear growth, the same for pushes of ±10⁻⁶ and 10⁻⁵. The push only moved the core to a neighbouring oscillon with a slightly different frequency, whose clock drifts apart from the original. The core is slowly changing as it radiates (1.241 at t = 250, 1.258 at t = 400), which is why this pair is not exactly 1.

**The quick estimate is misleading.** Averaging the vibrating core over a period and solving the resulting static problem finds an l = 0 breathing mode at ω² = 1.71 (ω = 1.31), held in the core. But 1.31 is only 0.05 from the core's own beat, and the exact calculation shows no separate vibration there. The breathing of this core is the core changing its own amplitude and frequency, not an excited state on top of it. No other channel has anything below the floor even in the averaged estimate.

## What it means

This is why SointuAstra's drive, release and ruler tests found nothing: the core has no second level to excite. A single note is not yet an atom's spectrum. Getting a ladder needs a deeper or wider well than this bubble makes.

## Run

    python core_modes.py     # about 2 minutes, -> results.json
    python breathing.py      # about half a minute, -> breathing.json

Uses `numpy`. The core equation and seed come from SointuAstra.
