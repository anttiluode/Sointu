"""Target spectra: the first 200 zeta zeros, plus controls with the same average density."""
import numpy as np, mpmath
from multiprocessing import Pool
from scipy.optimize import brentq

N = 200
Nbar = lambda E: E / (2 * np.pi) * np.log(E / (2 * np.pi * np.e)) + 7 / 8          # smooth count of zeros below E


def inv(u): return brentq(lambda E: Nbar(E) - u, 9.0, 5000.0)


def zero(n): return float(mpmath.zetazero(n).imag)


def controls(seed=0):
    """random-matrix (GUE) and random (Poisson) notes, unfolded and mapped onto the zeros' average density"""
    r = np.random.default_rng(seed); M = 1000
    a = r.normal(size=(M, M)) + 1j * r.normal(size=(M, M)); e = np.linalg.eigvalsh((a + a.conj().T) / 2) / np.sqrt(M)
    cdf = lambda x: M * (0.5 + (x * np.sqrt(4 - x * x) / 4 + np.arcsin(x / 2)) / np.pi)       # semicircle count, radius 2
    u = cdf(np.clip(e, -2, 2)); u = u[M // 2 - 100: M // 2 + 100]; u = u - u[0] + 0.5
    p = np.cumsum(r.exponential(size=N)); p = p - p[0] + 0.5
    return np.array([inv(x) for x in u]), np.array([inv(x) for x in p]), np.array([inv(n - 0.5) for n in range(1, N + 1)])


if __name__ == "__main__":
    with Pool(4) as p: z = np.array(p.map(zero, range(1, N + 1), chunksize=10))
    g, q, fence = controls()
    np.savez("targets.npz", zeros=z, gue=g, poisson=q, fence=fence)
    print("zeros", z[:3].round(4), "...", z[-1].round(4)); print("GUE", g[:3].round(2), g[-1].round(2)); print("Poisson", q[:3].round(2), q[-1].round(2))
    print("smooth count at the zeros minus (n - 1/2): mean", np.mean(Nbar(z) - np.arange(.5, N)).round(3), "sd", np.std(Nbar(z) - np.arange(.5, N)).round(3))
