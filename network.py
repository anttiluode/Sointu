"""A flower of TADS wires: one loop per prime p <= 23, each with travel time log p, all meeting at one node.

Each loop is the same wire, half a unit long, frozen at height phi_p so that PhiWorld's slowing,
c = 1/sqrt(1 + 5 phi^2), makes the trip take exactly log p.  At the node a wave either continues
round its own loop or is passed to another loop.  `mix` sets how much is passed on:
0 = separate rings, 1 = an ordinary junction of wires (Kirchhoff).  Each loop carries a fixed twist (the arrow).

Levels k solve det(1 - S D(k)) = 0, with D the phase gained along each directed wire.

    python network.py      -> results/network.json
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
from multiprocessing import Pool
import numpy as np
from scipy.linalg import expm, logm

PR = np.array([2, 3, 5, 7, 11, 13, 17, 19, 23]); n = len(PR); ELL = np.log(PR)
PHI = np.sqrt(((ELL / 0.5) ** 2 - 1) / 5)          # height that makes a half-unit wire take log p
LB = np.repeat(ELL, 2); TOTAL = ELL.sum()           # directed wires: (p, forward), (p, backward)
TWIST = np.random.default_rng(7).uniform(0, 2 * np.pi, n)
K = 600.0


def node(mix):
    """mix = "dft": every in-wire goes to every out-wire with the same strength (discrete Fourier matrix).
    otherwise: scattering at the node. in-wire (p,+) arrives at end b of loop p, (p,-) at end a; out (p,+) leaves end a, (p,-) end b"""
    if mix == "dft": return np.fft.fft(np.eye(2 * n)) / np.sqrt(2 * n)
    ins = [2 * i + 1 for i in range(n) for _ in (0,)]; end_in = np.ravel([[2 * i + 1, 2 * i] for i in range(n)])
    end_out = np.ravel([[2 * i, 2 * i + 1] for i in range(n)])
    kir = np.array([[1 / n - (end_out[o] == end_in[i]) for i in range(2 * n)] for o in range(2 * n)])
    stay = np.eye(2 * n)                              # continue round the same loop in the same direction
    return stay @ expm(mix * logm(stay.T @ kir)) if mix else stay


def f(k, S):
    """det(1 - S D(k)) made real: divided by the square root of det(-S D(k)) on a continuous branch"""
    ph = np.exp(1j * (np.outer(k, LB) + np.r_[[[t, -t] for t in TWIST]].ravel()))
    M = np.eye(2 * n) - S[None] * ph[:, None, :]
    return (np.linalg.det(M) * np.exp(-1j * (np.angle(np.linalg.det(-S)) / 2 + k * TOTAL))).real


def levels(mix, step=4e-4):
    S = node(mix); out = []
    for a in np.arange(0, K, 20.0):
        g = np.arange(a, a + 20, step); v = f(g, S); i = np.flatnonzero(np.sign(v[:-1]) != np.sign(v[1:]))
        lo, hi, flo = g[i], g[i + 1], v[i]
        for _ in range(25):
            m = (lo + hi) / 2; fm = f(m, S); L = np.sign(fm) == np.sign(flo); lo, flo, hi = np.where(L, m, lo), np.where(L, fm, flo), np.where(L, hi, m)
        out.append((lo + hi) / 2)
    e = np.concatenate(out); e = e[e > 1]
    imag = float(np.abs(np.imag(np.linalg.det(np.eye(2 * n) - S * np.exp(1j * 3.3 * LB)) * np.exp(-1j * (np.angle(np.linalg.det(-S)) / 2 + 3.3 * TOTAL)))))
    return mix, e, float(np.abs(S.conj().T @ S - np.eye(2 * n)).max()), imag


if __name__ == "__main__":
    print("heights phi_p:", np.round(PHI, 3), "| total length", round(TOTAL, 3), "| expected levels below", K, "~", round(K * TOTAL / np.pi))
    with Pool(4) as p: R = p.map(levels, [0, .1, .25, .5, .75, 1.0, "dft"])
    for mix, e, u, im in R: print(f"mix {mix!s:>4}: {len(e)} levels, unitarity error {u:.0e}, imaginary part {im:.0e}, count minus smooth count {len(e) - (K - 1) * TOTAL / np.pi:+.1f}")
    json.dump({str(m): e.tolist() for m, e, _, _ in R}, open("results/network_levels.json", "w"))
