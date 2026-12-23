# Sointu

*Finnish: a chord, notes sounding together.*

Gallery: https://anttiluode.github.io/Sointu/

**One TADS atom rings like a random list of notes. A crowd of them, each with a twist, spaces its notes like the zeros of the Riemann zeta function.**

![Eight frozen atoms, and how strongly the levels of each system keep apart](figure.png)

## The question

A TADS atom, from PhiWorld (April 2025), is a place where a field stands high and waves therefore run slowly: c² = 1/(1 + 5φ²).
The zeros of the zeta function, which encode the primes, are spaced like the energy levels of a chaotic quantum system in which time has a direction.
Can atoms made of slowed time produce that spacing?

## What was done

Round bumps of φ are frozen in a box and the frequencies of waves ringing among them are computed. The twist is a turn of phase around each atom, spread over its core. It acts like a magnetic field: running the wave backwards is no longer the same.

The score **r** compares each gap between levels with the next. It is 0.386 for random levels, 0.531 for chaos, and 0.600 for chaos with a time arrow.

## Results

| system | spectra | r (± standard error) | gaps under 0.3 of the local mean |
|---|---:|---:|---:|
| random numbers | 20 | 0.385 ± 0.005 | 25.2% |
| **one round atom** | 12 | 0.389 ± 0.007 | 23.4% |
| **one round atom, twist ¼** | 12 | 0.378 ± 0.007 | 23.9% |
| random matrices, no arrow (GOE) | 20 | 0.531 ± 0.004 | 6.6% |
| **eight atoms** | 20 | 0.530 ± 0.006 | 7.8% |
| **eight atoms, twist 1/50** | 20 | 0.554 ± 0.005 | 5.3% |
| **eight atoms, twist 1/10** | 20 | 0.603 ± 0.004 | 2.9% |
| **eight atoms, twist ¼** | 20 | 0.603 ± 0.003 | 2.7% |
| **eight atoms, twist ½** | 20 | 0.593 ± 0.005 | 2.9% |
| **eight atoms, twist 1** | 20 | 0.598 ± 0.004 | 3.2% |
| random matrices with an arrow (GUE) | 20 | 0.603 ± 0.004 | 3.2% |
| **zeta zeros 1000–1499** | 1 | 0.617 ± 0.010 | 1.3% |

- **It takes both.** A twist does nothing for a single round atom. A crowd without a twist stops at the middle value.
- **A small twist is enough.** A tenth of a turn per atom completes the change, and a fiftieth is part way.
- **The grid is not the cause.** With 1.5 times finer spacing and 8 boxes: 0.528 ± 0.007 untwisted, 0.597 ± 0.008 at twist ¼.
- The zeros have fewer very small gaps than the atoms do. At this height they are known to keep apart a little more than the theory's limit.

## Long range: where the resemblance breaks

Neighbouring gaps look alike in every chaotic system with a time arrow. The long range does not. Count the levels in a window that holds L of them on average, and measure how much that count wobbles.

![Number variance and the length spectrum of the zeta zeros](figure_long.png)

4,458 zeta zeros between heights 5,000 and 9,000 (numbers 4,521 to 8,978) were computed with the Riemann–Siegel formula. The count is exact at both ends, and 12 sampled positions agree with mpmath to within 2 × 10⁻⁵.

| L | random matrices with an arrow | zeta zeros | sum over primes | TADS crowd (twist ¼) |
|---:|---:|---:|---:|---:|
| 1 | 0.344 | 0.320 | 0.218 | 0.352 |
| 3 | 0.457 | 0.388 | 0.282 | 0.528 |
| 10 | 0.579 | 0.324 | 0.220 | 1.004 |
| 20 | 0.650 | 0.282 | 0.186 | 1.537 |
| 28 | 0.684 | 0.371 | 0.302 | 1.909 |

- **Both leave the random-matrix curve near L ≈ 3, in opposite directions.**
- **The zeros stop growing and ripple.** The ripples follow a sum over primes (Berry's diagonal formula, prime powers below T/2π): correlation 0.978 for L ≥ 3. That sum sits 0.10 lower throughout; the diagonal approximation alone is known to miss part of the level.
- **The ripples spell out the primes.** Read as loop lengths, the 14 tallest peaks are log 2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19 and 23, every prime power up to 23. The one extra peak, at 2.456, has height 0.000. This is Riemann's explicit formula seen in data. It is known; it is shown here as the target.
- **The atoms grow looser.** Their wobble keeps rising, to about twice the random-matrix value by L = 10. This holds for unfolding polynomials of degree 3 to 8 (0.92 to 1.03 at L = 10) and in each half of the levels. The likely cause is waves bouncing between the box's straight walls, but this was not tested.
- **The atoms' loops could not be read.** At these frequencies the box is only 3 to 6 wavelengths across, too few for sharp loop peaks. Their length spectrum shows nothing at the box's bounce lengths (102, 128, 164). Higher frequencies on a finer grid would be needed.

So the resemblance ends where arithmetic begins: the zeros are stiffer than any generic chaotic system because of the primes, and the TADS crowd here is looser because of its box.

Run, after the other parts: `python zeros.py` (about a minute), `python long.py`, `python figure_long.py`.

## A flower of prime loops

The next step was to put the primes in. Nine TADS wires, one for each prime p ≤ 23, each frozen at the height φ_p that makes a trip along it take exactly log p, all meeting at one node. Each loop carries a fixed twist (the arrow). The levels solve det(1 − S D(k)) = 0, where D holds the phase along each wire and S says what the node does with an arriving wave.

![The prime-loop network against the zeta zeros](figure_network.png)

Three kinds of node were tried. **Separate rings**: every wave stays on its own loop. **Full junction**: an ordinary meeting of wires (Kirchhoff), mixed in gradually. **Even junction**: every arriving wave goes to every outgoing wire with the same strength (a Fourier matrix). Every node is unitary to 10⁻¹⁵, and each spectrum has about 3,665 levels, within one level of the expected count.

| network | r | number variance at L = 3 / 10 / 30 | loops it spells |
|---|---:|---|---|
| separate rings | 0.374 | 2.28 / 2.67 / 2.41 | (independent ladders) |
| full junction | 0.547 | 1.14 / 1.15 / 0.88 | mostly there-and-back trips: 4, 9, 16, 25 |
| even junction | 0.524 | 0.52 / 0.56 / 0.51 | primes, with uneven heights; composites weak (15: 0.07, 22: 0.05) |
| zeta zeros | 0.617 | 0.39 / 0.32 / 0.28 | primes, smooth heights; prime powers weaker; composites exactly 0 |

- **Coupling makes the levels repel, but not as far as the zeros.** With nine loops the best is 0.547, between plain chaos and chaos with an arrow. Small graphs are known to fall short of random-matrix statistics, and star-shaped ones especially (Berkolaiko, Bogomolny and Keating 2001).
- **Every coupled version stops growing at long range**, like the zeros and unlike the box of atoms. The even junction comes closest: 0.5 against the zeros' 0.3–0.4.
- **The full junction mostly reflects.** A wave arriving at a node of 18 wire ends is sent straight back with amplitude 1 − 2/18, so the strongest loops are there-and-back trips of length 2 log p, and the network spells squares of primes.
- **The even junction spells the primes, but unevenly.** Each loop can be travelled in two directions, and the twist makes them interfere, so prime heights come out scattered (13 tallest, 2 and 11 nearly absent) instead of the zeros' smooth curve.

### What this says about the zeros

**The separate rings are exactly the Euler product.** With no coupling the node is the identity, and det(1 − S D(k)) factorises into one term per prime, Π_p (1 − e^{i(k log p + θ_p)})(1 − e^{i(k log p − θ_p)}), the same shape as ζ(s) = Π_p (1 − p^{−s})^{−1}. Its levels are independent ladders and do not repel.

**The zeros keep that independence and still repel.** Their loop spectrum has no composite loops: log 6, log 10 and log 15 are exactly 0, so no loop ever joins two different primes. A network can only get repulsion by mixing its loops, and mixing creates composite loops. In the zeta function the repulsion comes instead from how the primes are spaced relative to each other, which Bogomolny and Keating (1995–96) derived from the Hardy–Littlewood prime-pair conjecture.

**The zeros' loop heights need loss.** In the explicit formula each prime loop carries weight log p / √p, so a wave would have to lose a factor 1/√p each time it goes round. A closed, unitary network cannot do that. With loss the levels become resonances that leak, which is the setting of Connes' picture of the zeros as an absorption spectrum. The minus sign in the explicit formula points the same way.

**A one-by-one comparison is not possible with a fixed network.** The network has 6.12 levels per unit k at every height. The zeros' density grows like log(t/2π)/2π (1.12 per unit near t = 7,000), so no fixed set of loop lengths lines up with them zero by zero.

Run, after the other parts: `python network.py` (about half a minute), `python network_check.py`, `python figure_network.py`.

## Can the core hold a second note?

SointuAstra grew a PhiWorld core, a bubble of the other vacuum that beats below the vacuum floor √2 and so cannot radiate its main note. The folder [atom](atom/README.md) asks whether that core has a ladder of states. An exact Floquet search over angular channels l = 0 to 4 finds **no bound vibration below the floor**: only the core's own beat (ω ≈ 1.26), its sideways shift and its slow ageing along its own family. The core has one note.

## Two clocks

The folder [clocks](clocks/README.md) places two of these cores side by side, with equal and with different beats. The pull follows their timing (in step attracts, opposite repels, with a range set by the beat), but the timing slips as they meet, and every pair except an exactly synchronised one bounces apart. No pair stayed bound.

## Inverse hunt

The folder [inverse](inverse/README.md) solves backwards from the first 200 zeros for the 1D medium that rings exactly at them. Such a medium exists and is easy to find, but it looks like the one made from random-matrix notes. The primes, clear in the zeros' staircase (lines at log 2, 3, 5, 7), do not show in its shape.

## Two Q-balls

The folder [qballs](qballs/README.md) makes the clock complex, so its beat becomes a conserved charge. The clocks then behave as particles. Charge flows toward the slower clock. Equal clocks fuse in phase, repel at opposite phase, and trade charge in between. A ball and an antiball pass through each other, and a ball evaporates only when pushed past E/Q = 1.

## Spinning rings

The folder [torus](torus/README.md) winds the complex clock round an axis, so a Q-ball becomes a ring with a vortex through its hole and spin J = nQ. Each winding and charge has one ring, and in real time every start (radius 2 to 13) settles to that radius, with no wall: the tension pulls in and the spin pushes out. In full 3D a plain ring pinches into balls within about 25 turns. With self-lensing (waves slower where the field is large, as in TorusAstra), the exact eigenvalues show the pinching instability switching off near T ≈ 0.037 through a Krein collision (cross-checked against Astra's independent solvers). Above that the ring is linearly stable, though a hard kick still breaks it. Concentric rings merge or shatter instead of forming shells.

## What it means, and what it does not

This matches the **family** of the zeta zeros, not the zeros themselves. Many chaotic systems with a time arrow land in the same family, whatever they are made of.
Nothing here knows about primes, and nothing here bears on the Riemann hypothesis.

The flower of prime loops shows what is still missing: repulsion without composite loops, and a loss of 1/√p per turn.

## Limits

- The atoms are frozen round bumps placed at random by the program. The original PhiWorld moved and was nonlinear.
- The twist is put in by hand. PhiWorld's field is real and does not make one.
- Two dimensions, a hard-walled box, levels 31 to 280 of each box, and only short-range spacing. Long-range statistics were not tested.
- The single atom sits at the centre of a round box, so its symmetry is perfect. An off-centre atom in a rectangle was not tested.
- It says nothing about whether real atoms are like this.

## Prior work

The physics is known; the TADS medium is what is new here, as far as we know. No literature search was done for this repository.

- Riemann (1859): the explicit formula linking zeros and primes. Berry (1985, 1988): the number variance of the zeros saturates, set by the primes.
- Kottos and Smilansky (1997): quantum graphs and their trace formula. Berkolaiko, Bogomolny and Keating (2001): star graphs fall short of random-matrix statistics.
- Bogomolny and Keating (1995–96): the zeros' pair correlation from the Hardy–Littlewood prime-pair conjecture. Connes (1999): the zeros as an absorption spectrum.
- Bohigas, Giannoni and Schmit (1984): chaotic systems have random-matrix spacing.
- Berry and Robnik (1986): magnetic flux moves a chaotic billiard from GOE to GUE.
- Montgomery (1973), Dyson, Odlyzko: the zeta zeros and GUE. Berry and Keating (1999): the zeros as a chaotic system with loops of length log p.
- Our own earlier `nuoli.py` (July 2026) asked whether an arrow moves an abstract delay network from GOE toward GUE.

## Run

```
pip install -r requirements.txt
python sointu.py controls
python sointu.py atoms
python sointu.py zeta
python sointu.py fine
python figure.py
python zeros.py
python long.py
python figure_long.py
python network.py
python network_check.py
python figure_network.py
```

The first takes seconds. The others take about a minute each.

## Licence

[MIT](LICENSE), © 2026 Antti Luode.

*Antti Luode, with Claude (Anthropic), 22 December 2026. The code and this text were written with Claude.*
