# Torus: do spinning rings pick their own size?

Companion: Astra's TorusAstra viewer, https://anttiluode.github.io/TorusAstra-site/ (the same question, run independently).

Antti's question: a torus in the field, with no wall around it. What stops it growing, and what stops it
shrinking? The idea that came out of the talk was a ring under tension (which pulls it smaller) carrying a
circulation (which pushes it bigger), so that it settles at a radius it chooses for itself. In physics the
nearest known objects are spinning Q-balls and vortons.

The field is the complex PhiWorld one from `qballs/` (Gemini's Q-ball preset, mass 1):

    phi_tt = lap(phi) - (1 - 1.2|phi|^2 + 0.35|phi|^4) phi

A **wound ring** is `phi = f(rho, z) e^{i(w t + n theta)}`, where theta is the angle round the z axis. For
n >= 1 the field has to vanish on the axis, so the lump becomes a ring with a vortex line through its hole.
Its spin is exactly **J = n Q**, so angular momentum comes in units of the charge.

## What was done

| file | what it does |
|---|---|
| `profile.py` | For a given charge Q and winding n, finds the ring of lowest energy. At fixed Q, `w = Q / int f^2`, so the energy `E[f] = Q^2/2N + 1/2 int(|grad f|^2 + n^2 f^2/rho^2 + U)` is minimised with no constraint (L-BFGS with the exact gradient). Check: n = 0, Q = 147.1 gives w = 0.7996 and E/Q = 0.936, matching the shooting values in `qballs/` (0.800 and 0.937). |
| `scan.py` | Maps the rings for n = 0..3 and Q from 6000 down until the ring stops being bound. Output: `rings.json`. |
| `evolve.py` | Real time with axial symmetry. The same charge and winding are started as crude Gaussian rings at very different radii. Nothing is damped except a sponge at the edge. |
| `ring3d.py` | Full 3D Cartesian, no symmetry imposed. The exact ring plus 1% noise; tracks how lopsided the charge gets round the ring (`c_m` for m = 1..6). |
| `shells.py` | Full 3D, two concentric rings: a winding-1 ring inside a winding-3 ring, and as a control a winding-1 ring inside another winding-1 ring. |
| `analyse.py`, `figure.py` | Writes `results.json` and `figure.png`. |

![figure](figure.png)

## Results

**1. Each (winding, charge) has exactly one ring, and its radius is chosen, not imposed.** Starting the
search from R0 = 3, 6 or 10 gives the same answer every time. The ring is a thick tube of Q-matter
(|phi| ≈ 1.65 inside). The radius grows with charge and winding:

| n | Q | radius | thickness | w | E/Q |
|---|---|---|---|---|---|
| 1 | 450 | 3.8 | 1.4 | 0.79 | 0.956 |
| 1 | 1200 | 4.8 | 1.6 | 0.69 | 0.813 |
| 1 | 6000 | 7.6 | 2.4 | 0.59 | 0.660 |
| 2 | 1200 | 6.6 | 1.4 | 0.74 | 0.897 |
| 2 | 6000 | 9.9 | 2.3 | 0.62 | 0.705 |
| 3 | 1600 | 9.2 | 1.5 | 0.76 | 0.913 |
| 3 | 6000 | 12.5 | 2.1 | 0.64 | 0.741 |

There is a **minimum charge for each winding**: about 270 for n = 1, 550 for n = 2 and 900 for n = 3. Below
it the ring dissolves into waves. Rings with E/Q < 1 cannot fall apart into free quanta (filled dots in
panel C). A wound ring always costs more energy than a plain Q-ball of the same charge, and the difference
is the price of the spin.

**2. In real time, every winding-1 ring finds that radius by itself (panel A).** Six starts of charge 1200,
at radius 2, 3, 4.35, 6, 9 and 13, all ring down to 4.4–4.7. Each matches the stationary ring of the charge
it kept, to within 0.1. Starting far off just means more charge is shed as radiation (up to 31%) on the way
in. With charge 500 it is the same story: 3.87, 3.90, 3.94. This is the self-selected length scale with no
wall that the talk asked about. The "wall" is the balance in E(R): the tube's surface and Q-matter cost
pull it in, while the winding n²/ρ² and the charge push it out.

Rings with winding 2 and 3 average to their stationary radius too, but after 800 time units they are still
breathing by ±1.5–2.5 (panel B). The breathing mode radiates only slowly.

**3. In full 3D, every ring breaks (panels E, F).** With axial symmetry the rings are fine. Without it,
1% noise grows exponentially round the ring:

| n | first mode to grow | e-folding time | 10% lopsided at | then |
|---|---|---|---|---|
| 1 | m = 2 | ≈ 40 | t ≈ 250 | pinches into two Q-balls, which fly apart along the tangent and carry the spin away |
| 2 | m = 2 | ≈ 25 | t ≈ 180 | breaks into a lumpy main ball and a small one |
| 3 | m = 3 | ≈ 30 | t ≈ 160 | breaks into three balls, then chaos |

One rotation of the field takes about 9 time units, so a ring lives about 25 turns. Windings 2 and 3 break sooner
than winding 1. Winding 1 splits in two, winding 3 in three. Charge
and angular momentum are both conserved, so the ring cannot become one still ball: the spin J = nQ has to go
somewhere, and it leaves as orbital motion of the pieces. That is the outcome energy favours, since the
pieces are plain Q-balls, which are cheaper per unit of charge.

**4. Concentric rings do not form shells.** A winding-1 ring inside a winding-3 ring breaks at once (by
t ≈ 75). Where their tails overlap, e^{iθ} and e^{3iθ} interfere as cos 2θ, so the pair is born lopsided.
It ends as two Q-balls of about 500 each, still circling each other slowly at t = 600. Two rings of the same
winding instead **merge into one fat ring** of charge about 4500. That ring keeps breathing, passing charge
inward and outward, and is still nearly round at t = 600 (lopsided 8% and growing slowly). Fatter rings
break more slowly.

**5. Self-lensing holds the ring together** (`lens.py`, `lens.png`). TorusAstra (Astra, on the same question) kept
winding-1 rings to t = 1600 using a field whose waves slow where the field is large: gradient energy
`1/2 g(s)|grad q|^2` with `g = 1/(1 + T s)`. That is best.py's lensing written from an energy, so nothing is
pumped in. TorusAstra's own run without the lens split by t = 120. To find out why, `lens.py` uses TorusAstra's
grid and seed (96³, h = 0.5, Q = 1200, R = 6) and changes only T. It seeds 0.1% white noise, so every mode starts
equal, and follows the two-lobed mode |c_2| on the GPU:

| T | m = 2 | ring |
|---|---|---|
| 0 | grows, e-fold ≈ 32 | splits at t ≈ 330 |
| 0.025 | grows | splits at t ≈ 600 |
| 0.05 | grows, e-fold ≈ 67 | splits at t ≈ 670 (finer grid: ≈ 1000) |
| 0.075 | grows briefly, stops at ~2·10⁻³ | whole at 1600 |
| 0.1 | grows briefly, stops at ~5·10⁻⁴ | whole at 1600 (also on the finer grid, h = 0.4) |
| 0.2 | does not grow (~5·10⁻⁵) | whole at 1600 |

The lens switches the pinching instability off between T = 0.05 and 0.075. It is not a slower version of the
same breakup: above the switch the mode stops growing. With T = 0.1 and TorusAstra's cos 2θ kick, the ring
rides out kicks of 0.015, 0.02 and 0.025 (|c_2| stays near 0.08 to t = 1600) and breaks at 0.03. So the ring
is **metastable**: linearly stable, but a big enough dent still tears it. The slow growth of |c_1| (up to 0.02)
is the whole ring drifting off centre, not a deformation.

![lens](lens.png)

**6. The exact eigenvalues: a real crossing near T ≈ 0.037** (`eigen.py`, `eigen.png`). Astra then repeated the
lens test with *prepared* rings: the stationary ring of the lensed equation rather than a rough Gaussian. That
moved the switch-off lower and made it sharp, with growth slowing steadily and stopping between T = 0.035 and
0.04. My T = 0.05 breakup in point 5 came from the rough seed, not from the ring itself. Astra asked whether
this is a genuine eigenvalue crossing or just very slow growth, so `eigen.py` computes it exactly.
The lensed energy is written once on a (rho, z, theta) grid, with g on the links and spectral theta. The ring is
its fixed-charge minimum (Q = 1200, n = 1). The linear operator is the derivative of the same discrete force, so
the derivative of g is kept in both. Each angular mode m gives a quadratic eigenproblem in the rotating frame
(dense at h = 0.4, sparse shift-invert at h = 0.3 and 0.2 in the box rho < 16, |z| < 10).

| m = 2 growth rate | T = 0 | 0.03 | 0.035 | 0.0375 to 0.1 | crossing T_c |
|---|---|---|---|---|---|
| h = 0.4 | 0.0229 | 0.0053 | 0 | 0 | ≈ 0.032 |
| h = 0.3 | 0.0236 | 0.0081 | 0 | 0 | ≈ 0.034 |
| h = 0.2 | 0.0241 | 0.0096 | 0.0043 | 0 | ≈ 0.036 |
| TorusAstra, 3D Cartesian runs | 0.0244 | 0.0103 | 0.0057 | 0 at 0.04 | 0.035 to 0.04 |

- On every grid, (rate)² falls roughly linearly in T to zero, while the oscillation part stays near 0.073. That
  is the signature of a Hamiltonian–Hopf (Krein) collision: the unstable quartet lands on the imaginary axis and
  becomes two stable oscillations. So the lens gives a true stability boundary, not a growth time that becomes
  too long to see.
- **Where** the boundary sits depends on the grid: 0.032, 0.034, 0.036 as h goes 0.4, 0.3, 0.2. The T = 0 rate
  converges toward about 0.0246, and Astra's independent Cartesian rate (0.0243–0.0244 at h = 0.5 to 1/3) and
  independent cylindrical solver agree with these numbers to all digits. The h = 0.2 line in panel B lies on
  Astra's 3D measurements. The continuum crossing is therefore around **T_c ≈ 0.037**, uncertain in the third
  digit.
- An earlier version of this section said T_c ≈ 0.032 with the T = 0 rate "grid-converged". That was wrong. The
  h = 0.3 check had been run in a truncated box (rho < 13.5, |z| < 7.5), which happened to cancel the grid
  error. Astra caught it.
- Above the crossing (checked at T = 0.04 and 0.1 on the h = 0.4 grid, m = 0 to 4, both z-parities), no mode
  grows: the lensed ring is linearly stable. Point 5's kick threshold shows it can still be broken by a large
  enough dent.

![eigen](eigen.png)

## What it means, and what it does not

- **Yes:** a field with only a conserved charge and a winding does select its own particle size, and the
  dynamics finds it from any start. The tension and circulation picture is right, quantitatively, in this
  model.
- **No, without the lens:** the circulation that sets the size also tears the ring apart (about 25 turns).
- **Yes, with the lens:** when waves slow inside the dense field (T above about 0.037 for a prepared ring), the pinching mode stops growing
  and the ring survives every test up to t = 1600, which is about 170 turns. Kicks above a threshold still
  break it. This is the one place where self-lensing does something here that plain Q-balls cannot. This matches the general lore on spinning
  Q-balls as far as I know: the non-spinning ball is the ground state of each charge, and spinning ones
  decay into it.
- **No shells:** nested rings either merge (same winding) or shatter (different windings). Nothing here
  behaves like "the inner place is taken, so the next one opens". That needs exclusion, which classical
  bosonic fields do not have (spin ½, the 720° objects).
- **What could hold a ring together** is the next experiment, and there are two known candidates. (a) Gauge
  the phase (U(1) links). The spinning charge is then a current loop with its own magnetic field, and the
  flux threading the hole is quantised and topological, so the ring cannot pinch without cutting it. That is
  the vorton idea. (b) Add a second field for the ring's core: a real vorton, a loop of string that carries
  current.

## Run it

    python profile.py      # quick checks and a small table
    python scan.py         # the map (2 min) -> rings.json
    python evolve.py       # axisymmetric real time (1 min) -> runs/ax_*
    python ring3d.py       # full 3D (about 20 min) -> runs/r3_*
    python shells.py       # concentric rings, full 3D (about 20 min) -> runs/sh_*
    python lens.py         # lensing sweep, needs CuPy for speed (about 10 min on an RTX 3060) -> runs/lens_*
    python lens_figure.py
    python eigen_sweep.py  # exact stability, every T and mode (about an hour on a CPU) -> eigen.json
    python eigen_edge.py; python eigen_figure.py
    python analyse.py; python figure.py
