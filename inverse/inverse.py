"""Inverse spectral hunt: the symmetric 1D medium whose vibrations ring exactly at a given list of notes.

    -psi'' + V(x) psi = E psi  on the whole line, V even.  For an even potential the spectrum alone fixes V.

1. Smooth part by Abel inversion of the average count (WKB):  x(V) = integral_{V0}^{V} rho(E) / sqrt(V - E) dE,
   rho = dNbar/dE = log(E / 2 pi) / 2 pi,  Nbar(V0) = 0.
2. Exact part by Gauss-Newton: dE_n = integral psi_n^2 dV, V = V_smooth + sum a_k hat_k(x), smoothness penalty.
Eigenvalues by 4th-order finite differences on a half-line grid with even/odd mirror conditions.

    python inverse.py      -> fits.npz
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.linalg import eig_banded, solve_banded
from scipy.integrate import quad
from scipy.optimize import brentq
from multiprocessing import Pool
from targets import Nbar

H, X = .01, 34.0
x = (np.arange(round(X / H)) + .5) * H
rho = lambda E: np.log(E / (2 * np.pi)) / (2 * np.pi)
V0 = brentq(Nbar, 9.0, 12.0)


def smooth_x(V):
    """turning point x(V) of the smooth medium"""
    if V <= V0: return 0.0
    return quad(lambda s: rho(V - s * s) * 2, 0, np.sqrt(V - V0))[0]        # E = V - s^2 removes the 1/sqrt singularity


def smooth_V():
    Vs = np.r_[V0, np.geomspace(1e-6, 4000, 900) + V0]; xs = np.array([smooth_x(v) for v in Vs])
    return np.interp(x, xs, Vs, right=Vs[-1])


def band(V, s):
    """lower-banded 4th-order -d2/dx2 + V on the half line, mirror parity s at x = 0"""
    c = 1 / (12 * H * H); B = np.zeros((3, len(x))); B[0] = 30 * c + V; B[1, :-1] = -16 * c; B[2, :-2] = c
    B[0, 0] += -16 * c * s; B[1, 0] += c * s            # u_{-1} = s u_0, u_{-2} = s u_1
    return B


def levels(V, n, vectors=False):
    """lowest n levels from even and odd states; eigenvectors by inverse iteration"""
    ws, ps = [], []
    for s in (1, -1):
        B = band(V, s); w = eig_banded(B, lower=True, select="i", select_range=(0, n // 2 + 5), eigvals_only=True, check_finite=False)
        ws.append(w); ps.append(np.full(len(w), s))
    w = np.concatenate(ws); par = np.concatenate(ps); order = np.argsort(w)[:n]; w, par = w[order], par[order]
    if not vectors: return w
    full = {s: band(V, s) for s in (1, -1)}; vec = np.empty((len(x), n)); rng = np.random.default_rng(0)
    for j, (lam, s) in enumerate(zip(w, par)):
        B = full[s]; ab = np.zeros((5, len(x)))                         # upper+lower banded storage for solve_banded
        ab[2] = B[0] - lam - 1e-9 * (1 + abs(lam)); ab[3, :-1] = B[1, :-1]; ab[4, :-2] = B[2, :-2]; ab[1, 1:] = B[1, :-1]; ab[0, 2:] = B[2, :-2]
        y = rng.normal(size=len(x))
        for _ in range(3): y = solve_banded((2, 2), ab, y, check_finite=False); y /= np.abs(y).max()
        vec[:, j] = y / np.sqrt((y * y).sum() * H)
    return w, vec


def fit(target, K=400, iters=60, c=30.0):
    """The medium closest to the smooth one (in the norm |a|^2 + c |a''|^2) that rings exactly at the target.
    Newton on the constraint E(a) = target with minimum-norm steps, halved until the miss falls."""
    n = len(target); Vs = smooth_V(); xmax = float(np.interp(target[-1] + 60, Vs, x))
    knots = np.linspace(0, xmax, K); Bk = np.clip(1 - abs(x[:, None] - knots) / (knots[1] - knots[0]), 0, 1)
    D = np.diff(np.eye(K), 2, axis=0); Mi = np.linalg.inv(np.eye(K) + c * D.T @ D); a = np.zeros(K)
    E, psi = levels(Vs, n, True); r = target - E; hist = [float(np.sqrt(np.mean(r * r)))]
    for it in range(iters):
        J = (psi * psi).T @ Bk * H
        G = J @ Mi @ J.T; goal = Mi @ J.T @ np.linalg.solve(G + 1e-10 * np.trace(G) / n * np.eye(n), r + J @ a)           # min-norm a with J a = r + J a_old
        t = 1.0
        while t > 1e-3:
            a2 = a + t * (goal - a); E2, psi2 = levels(Vs + Bk @ a2, n, True); r2 = target - E2
            if np.sqrt(np.mean(r2 * r2)) < hist[-1] or (t < 1 and np.sqrt(np.mean(r2 * r2)) < 1.0 * hist[-1]): break
            t /= 2
        a, r, psi = a2, r2, psi2; hist.append(float(np.sqrt(np.mean(r * r))))
        if hist[-1] < 1e-6: break
    return Vs + Bk @ a, Vs, target - r, hist


def job(name):
    T = np.load("targets.npz")[name]; V, Vs, E, hist = fit(T)
    return name, V, Vs, E, T, hist


if __name__ == "__main__":
    Vs = smooth_V(); E = levels(Vs, 200); T = np.load("targets.npz")
    print(f"V0 = {V0:.3f}; smooth medium alone: rms miss vs evenly spaced notes {np.sqrt(np.mean((E - T['fence']) ** 2)):.3f}, vs zeros {np.sqrt(np.mean((E - T['zeros']) ** 2)):.3f}")
    with Pool(4) as p: R = p.map(job, ["zeros", "gue", "poisson", "fence"])
    out = {"x": x, "Vs": R[0][2]}
    for name, V, Vs, E, Tt, hist in R:
        print(f"{name:8s} rms miss per iteration: {hist[0]:.3g} -> {hist[min(3, len(hist) - 1)]:.3g} -> {hist[-1]:.3g}  ({len(hist)} steps); worst level {np.abs(E - Tt).max():.2e}")
        out[name] = V; inside = x < 23
        print(f"          departure from the smooth medium inside the ringing region: rms {np.std((V - out['Vs'])[inside]):.3f}, min V {V.min():.2f}")
    np.savez("fits.npz", **out)
