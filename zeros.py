"""Zeros of the zeta function between heights 5,000 and 9,000, by the Riemann-Siegel formula.

Z(t) = 2 sum_{n <= sqrt(t/2pi)} cos(theta(t) - t log n)/sqrt(n) + first correction term.
Its sign changes are found on a grid of step 0.005 and refined by bisection. The count is checked against
mpmath.zetazero at both ends (exact), and a sample of positions against mpmath.zetazero.

    python zeros.py        -> results/zeros.npy
"""
import numpy as np, mpmath

A, B = 5000.0, 9000.0


def theta(t): return t / 2 * np.log(t / (2 * np.pi)) - t / 2 - np.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)


def Z(t):
    t = np.asarray(t, float); a = np.sqrt(t / (2 * np.pi)); N = np.floor(a).astype(int); p = a - N
    n = np.arange(1, N.max() + 1)[:, None]; th = theta(t)
    s = np.where(n <= N, np.cos(th - t * np.log(n)) / np.sqrt(n), 0).sum(0)
    c0 = np.cos(2 * np.pi * (p * p - p - 1 / 16)) / np.cos(2 * np.pi * p)
    return 2 * s + (-1.0) ** (N - 1) * a ** -0.5 * c0


if __name__ == "__main__":
    grid = np.arange(A, B, 0.005); z = np.concatenate([Z(c) for c in np.array_split(grid, 400)])
    i = np.flatnonzero(np.sign(z[:-1]) != np.sign(z[1:])); lo, hi = grid[i], grid[i + 1]; flo = z[i]
    for _ in range(30):
        mid = (lo + hi) / 2; fm = Z(mid); left = np.sign(fm) == np.sign(flo); lo = np.where(left, mid, lo); flo = np.where(left, fm, flo); hi = np.where(left, hi, mid)
    zs = (lo + hi) / 2
    first = int(np.floor(theta(A) / np.pi + 1)) - 3
    while float(mpmath.zetazero(first).imag) < A: first += 1
    last = first + len(zs) - 1
    ok_ends = float(mpmath.zetazero(first - 1).imag) < A <= float(mpmath.zetazero(first).imag) and \
        float(mpmath.zetazero(last).imag) < B <= float(mpmath.zetazero(last + 1).imag)
    sample = np.linspace(0, len(zs) - 1, 12).astype(int)
    err = max(abs(zs[k] - float(mpmath.zetazero(first + k).imag)) for k in sample)
    print(f"{len(zs)} zeros, numbers {first} to {last}; count exact at both ends: {ok_ends}; largest error in 12 samples: {err:.1e}")
    assert ok_ends and err < 1e-3
    np.save("results/zeros.npy", zs)
