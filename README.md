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

## What it means, and what it does not

This matches the **family** of the zeta zeros, not the zeros themselves. Many chaotic systems with a time arrow land in the same family, whatever they are made of.
Nothing here knows about primes, and nothing here bears on the Riemann hypothesis.

A sharper test exists. In a chaotic system the levels are tied to the lengths of its closed loops. For the zeros, those lengths would have to be log 2, log 3, log 5, one basic loop per prime.
A network of these atoms with such loop lengths, compared with the actual zeros, is the natural next experiment. It has not been done here.

## Limits

- The atoms are frozen round bumps placed at random by the program. The original PhiWorld moved and was nonlinear.
- The twist is put in by hand. PhiWorld's field is real and does not make one.
- Two dimensions, a hard-walled box, levels 31 to 280 of each box, and only short-range spacing. Long-range statistics were not tested.
- The single atom sits at the centre of a round box, so its symmetry is perfect. An off-centre atom in a rectangle was not tested.
- It says nothing about whether real atoms are like this.

## Prior work

The physics is known; the TADS medium is what is new here, as far as we know. No literature search was done for this repository.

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
```

The first takes seconds. The others take about a minute each.

## Licence

[MIT](LICENSE), © 2026 Antti Luode.

*Antti Luode, with Claude (Anthropic), 22 December 2026. The code and this text were written with Claude.*
