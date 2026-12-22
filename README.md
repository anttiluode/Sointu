# Sointu

*Finnish: a chord, notes sounding together.*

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

## What it means, and what it does not

This matches the **family** of the zeta zeros, not the zeros themselves. Many chaotic systems with a time arrow land in the same family, whatever they are made of.
Nothing here knows about primes, and nothing here bears on the Riemann hypothesis.

The long-range section shows what would be needed: loops of length log 2, log 3, log 5, one per prime.
A network of these atoms with such loop lengths, compared with the actual zeros, is the natural next experiment. It has not been done here.

## Limits

- The atoms are frozen round bumps placed at random by the program. The original PhiWorld moved and was nonlinear.
- The twist is put in by hand. PhiWorld's field is real and does not make one.
- Two dimensions, a hard-walled box, levels 31 to 280 of each box, and only short-range spacing. Long-range statistics were not tested.
- The single atom sits at the centre of a round box, so its symmetry is perfect. An off-centre atom in a rectangle was not tested.
- It says nothing about whether real atoms are like this.

## Prior work

The physics is known; the TADS medium is what is new here, as far as we know. No literature search was done for this repository.

- Riemann (1859): the explicit formula linking zeros and primes. Berry (1985, 1988): the number variance of the zeros saturates, set by the primes.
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
```

The first takes seconds. The others take about a minute each.

## Licence

[MIT](LICENSE), © 2026 Antti Luode.

*Antti Luode, with Claude (Anthropic), 22 December 2026. The code and this text were written with Claude.*
