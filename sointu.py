"""Do waves ringing among TADS atoms space their notes like the zeros of the Riemann zeta function?

Medium: PhiWorld's slowing law, c^2 = 1/(1 + 5 phi^2), with phi FROZEN as round bumps ("atoms") of height 2.
Waves:  w^2 psi = -c^2 (grad - iA)^2 psi in a hard-walled box. A is each atom's twist: `twist` turns of phase in total, spread over its core.
Score:  r = mean of min/max of neighbouring gaps. Needs no unfolding.  random 0.386, GOE 0.531, GUE 0.600.

    python sointu.py controls | zeta | atoms | fine        (each part writes results/<part>.json)
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import json, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.linalg import eigh_tridiagonal, eigvals_banded

SKIP = 30                       # lowest levels feel only the box, not the atoms


def place(seed, n=8, Lx=64, Ly=51):
    """n atoms at random places: centre and width"""
    r = np.random.default_rng(seed); P = []
    while len(P) < n:
        p = r.uniform([6, 6], [Lx - 6, Ly - 6])
        if all(np.hypot(*(p - q)) > 10 for q, _ in P): P.append((p, r.uniform(3, 4.5)))
    return P


def field(P, x, y): return sum(2 * np.exp(-((x - p[0]) ** 2 + (y - p[1]) ** 2) / (2 * w * w)) for p, w in P)


def crowd(job):
    """lowest frequencies of eight atoms in a 64 x 51 box; `fine` grid points per unit length"""
    seed, twist, fine = job; P = place(seed); h = 1 / fine; nx, ny = round(64 * fine), round(51 * fine)
    x, y = np.meshgrid((np.arange(nx) + .5) * h, (np.arange(ny) + .5) * h, indexing="ij")
    c = 1 / np.sqrt(1 + 5 * field(P, x, y) ** 2)

    def A(x, y):
        ax = ay = 0
        for p, w in P:
            dx, dy = x - p[0], y - p[1]; R = dx * dx + dy * dy + 1e-9
            g = twist * (1 - np.exp(-R / (2 * w * w))) / R; ax = ax - g * dy; ay = ay + g * dx
        return ax, ay
    ux = np.exp(-1j * h * A(x + h / 2, y)[0]) if twist else np.ones((nx, ny))   # hop (i,j) -> (i+1,j)
    uy = np.exp(-1j * h * A(x, y + h / 2)[1]) if twist else np.ones((nx, ny))
    ux, uy = ux.copy(), uy.copy(); ux[-1] = 0; uy[:, -1] = 0
    v = c.ravel(); B = np.zeros((ny + 1, nx * ny), ux.dtype)                    # lower banded storage
    B[0] = 4 * v * v; B[1, :-1] = -uy.ravel()[:-1] * v[:-1] * v[1:]; B[ny, :-ny] = -ux.ravel()[:-ny] * v[:-ny] * v[ny:]
    return np.sqrt(eigvals_banded(B, lower=True, select="i", select_range=(0, 279), check_finite=False)) / h


def lone(job):
    """one round atom in a round box, solved exactly in angle (mirror twins +-m counted once when there is no twist)"""
    w, twist = job; n, R = 700, 40.; h = R / n; x = (np.arange(n) + .5) * h
    c2 = 1 / (1 + 5 * (2 * np.exp(-x * x / (2 * w * w))) ** 2); g = twist * (1 - np.exp(-x * x / (2 * w * w))); out = []
    for m in range(-59 if twist else 0, 60):
        d = 2 / h ** 2 + (m - g) ** 2 / x ** 2; o = -(x[:-1] + h / 2) / np.sqrt(x[:-1] * x[1:]) / h ** 2
        out.append(eigh_tridiagonal(d * c2, o * np.sqrt(c2[:-1] * c2[1:]), select="v", select_range=(0, .85 ** 2), eigvals_only=True))
    return np.sort(np.sqrt(np.concatenate(out)))


def matrix(job):
    beta, seed = job; r = np.random.default_rng(seed); n = 400
    a = r.normal(size=(n, n)) + (1j * r.normal(size=(n, n)) if beta == 2 else 0); return np.linalg.eigvalsh(a + a.conj().T)[100:300]


def zero(n):
    import mpmath; return float(mpmath.zetazero(n).imag)


def ratios(e): s = np.diff(e); return np.minimum(s[1:], s[:-1]) / np.maximum(s[1:], s[:-1])


def gaps(e, k=10):
    """gaps divided by the local mean of 21 neighbours"""
    s = np.diff(e); return (s / np.convolve(s, np.ones(2 * k + 1) / (2 * k + 1), "same"))[k:-k]


def score(name, E):
    m = [ratios(e).mean() for e in E]; r = np.concatenate([ratios(e) for e in E]); s = np.concatenate([gaps(e) for e in E])
    se = np.std(m, ddof=1) / len(m) ** .5 if len(m) > 1 else r.std() / len(r) ** .5
    print(f"{name:38s} spectra {len(E):2d}  r = {r.mean():.3f} +- {se:.3f}   gaps under 0.3: {100 * (s < .3).mean():4.1f}%", flush=True)
    return dict(name=name, spectra=len(E), r=float(r.mean()), se=float(se), small=float((s < .3).mean()), gaps=[round(float(q), 4) for q in s])


if __name__ == "__main__":
    part, t = sys.argv[1], time.time(); out = []
    with Pool(4) as p:
        if part == "controls":
            out.append(score("random numbers", [np.sort(np.random.default_rng(i).uniform(size=300)) for i in range(20)]))
            out.append(score("GOE random matrices", p.map(matrix, [(1, s) for s in range(20)])))
            out.append(score("GUE random matrices", p.map(matrix, [(2, s) for s in range(20)])))
            for tw in (0, .25):
                out.append(score(f"one round atom, twist {tw}", [e[SKIP:] for e in p.map(lone, [(w, tw) for w in np.linspace(3, 6, 12)])]))
        elif part == "zeta":
            out.append(score("zeta zeros 1000-1499", [np.array(p.map(zero, range(1000, 1500), chunksize=10))]))
        else:
            fine, seeds, twists = (1.5, 8, (0, .25)) if part == "fine" else (1, 20, (0, .02, .1, .25, .5, 1))
            for tw in twists:
                out.append(score(f"eight atoms, twist {tw}" + (" (finer grid)" if part == "fine" else ""),
                                 [e[SKIP:] for e in p.map(crowd, [(s, tw, fine) for s in range(seeds)], chunksize=1)]))
    json.dump(out, open(f"results/{part}.json", "w")); print(f"{part}: {time.time() - t:.0f} s")
