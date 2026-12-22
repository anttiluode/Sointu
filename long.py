"""Long range: where do the zeta zeros and the TADS crowd stop looking like random matrices, and what do their ripples spell?

Number variance: how much the count of levels in a window holding L levels on average wobbles.
Length spectrum: |sum_n w_n exp(i tau x_n)|^2 for the raw levels x_n; peaks sit at the lengths of the closed loops.

    python long.py        (needs results/zeros.npy from zeros.py)  -> results/long.json
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import json
from multiprocessing import Pool
import numpy as np
from scipy.integrate import quad
from sointu import crowd, SKIP
from zeros import theta

LS = np.r_[np.arange(.25, 3, .25), np.arange(3, 30.1, 1)]


def variance(x, L, k=20000, seed=0):
    """number variance of unfolded levels x (mean spacing 1) for each window length in L"""
    r = np.random.default_rng(seed); out = []
    for l in L:
        a = r.uniform(x[0], x[-1] - l, k); n = np.searchsorted(x, a + l) - np.searchsorted(x, a); out.append(n.var())
    return np.array(out)


def gue(L):
    """random-matrix (GUE) number variance from its pair correlation"""
    y = lambda s: (np.sin(np.pi * s) / (np.pi * s)) ** 2 if s else 1.0
    return np.array([l - 2 * quad(lambda s: (l - s) * y(s), 0, l, limit=400)[0] for l in L])


def primes(n): s = np.ones(n + 1, bool); s[:2] = 0; [s.__setitem__(slice(i * i, None, i), 0) for i in range(2, int(n ** .5) + 1) if s[i]]; return np.flatnonzero(s)


def berry(L, T):
    """diagonal sum over prime powers p^r < T/2pi (Berry's semiclassical approximation)"""
    X = T / (2 * np.pi); d = 2 * np.pi / np.log(X); out = np.zeros(len(L))
    for p in primes(int(X)):
        r = 1
        while p ** r < X:
            out += 2 / (np.pi ** 2 * r * r * p ** r) * np.sin(r * np.log(p) * d * np.asarray(L) / 2) ** 2; r += 1
    return out


def lengths(levels, taus, deg=4):
    """length spectrum averaged over spectra: sum over levels of w e^(i tau x), minus the same integral over the smooth density"""
    S = 0
    for x in levels:
        a, b = x[0], x[-1]; win = lambda u: np.sin(np.pi * (u - a) / (b - a)) ** 2
        c = np.polyfit(x, np.arange(len(x)), deg); g = np.linspace(a, b, 20001); rho = np.polyval(np.polyder(c), g)
        F = np.exp(1j * np.outer(taus, x)) @ win(x) - np.trapezoid(win(g) * rho * np.exp(1j * np.outer(taus, g)), g, axis=1)
        S = S + np.abs(F) ** 2 / (win(x) ** 2).sum()
    return S / len(levels)


def unfold(e, deg=4):
    n = np.arange(len(e)); c = np.polyfit(e, n, deg); return np.polyval(c, e)


if __name__ == "__main__":
    z = np.load("results/zeros.npy"); T = z.mean(); out = {"L": LS.tolist(), "T": T}
    out["zeta"] = variance(theta(z) / np.pi + 1, LS).tolist(); out["gue"] = gue(LS).tolist(); out["berry"] = berry(LS, T).tolist()
    if not os.path.exists("results/atom_levels.npy"):
        with Pool(4) as p: np.save("results/atom_levels.npy", np.array(p.map(crowd, [(s, 0.25, 1) for s in range(20)], chunksize=1)))
    E = {0.25: [e[SKIP:] for e in np.load("results/atom_levels.npy")]}
    out["atoms"] = np.mean([variance(unfold(e), LS[LS <= 30], 4000, s) for s, e in enumerate(E[0.25])], 0).tolist()
    tz = np.linspace(.3, 3.2, 2901); out["tau_zeta"] = tz.tolist(); out["len_zeta"] = lengths([z], tz).tolist()
    ta = np.linspace(20, 400, 1901); out["tau_atoms"] = ta.tolist(); out["len_atoms"] = lengths(E[0.25], ta).tolist()
    out["omega_range"] = [float(min(e[0] for e in E[0.25])), float(max(e[-1] for e in E[0.25]))]
    sm = lambda s, k: np.convolve(s, np.ones(k) / k, "same")
    def peaks(t, s, k, n):
        s = sm(np.array(s), k); i = [j for j in range(1, len(s) - 1) if s[j] > s[j - 1] and s[j] >= s[j + 1]]
        i = sorted(i, key=lambda j: -s[j]); keep = []
        for j in i:
            if all(abs(t[j] - t[q]) > 0.02 * (t[-1] - t[0]) for q in keep): keep.append(j)
        return sorted((round(float(t[j]), 3), round(float(s[j] / s.max()), 3)) for j in keep[:n])
    print("height", round(T), "| saturation scale log(T/2pi)/log 2 =", round(np.log(T / 2 / np.pi) / np.log(2), 1))
    for k in (0, 3, 7, 11, 14, 18, 23, 28, 36):
        print(f"L={LS[k]:5.2f}  zeta {out['zeta'][k]:.3f}  GUE {out['gue'][k]:.3f}  primes {out['berry'][k]:.3f}  atoms {out['atoms'][k]:.3f}")
    zz, bb = np.array(out["zeta"]), np.array(out["berry"]); m = LS >= 3
    print("ripple correlation (L >= 3) zeta vs prime sum:", round(float(np.corrcoef(zz[m], bb[m])[0, 1]), 3), "| mean offset", round(float((zz - bb)[m].mean()), 3))
    out["zeta_peaks"] = peaks(tz, out["len_zeta"], 15, 14); print("zeta: 14 tallest smoothed peaks (tau, height / median):", out["zeta_peaks"])
    print("height at prime powers 4, 8, 9 vs median:", [round(float(sm(np.array(out["len_zeta"]), 15)[np.argmin(abs(tz - np.log(q)))] / np.median(out["len_zeta"])), 1) for q in (4, 8, 9)]); print("log p^r:", [(q, round(float(np.log(q)), 3)) for q in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23)])
    out["atom_peaks"] = peaks(ta, out["len_atoms"], 5, 10); print("atoms: 10 tallest peaks:", out["atom_peaks"], "| box loops 2x51=102, 2x64=128, 2x81.8=163.6")
    json.dump(out, open("results/long.json", "w"))
