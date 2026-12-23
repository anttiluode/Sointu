"""Beat of a lone core against its seed width (radial, same equation as atom/core_modes.py)."""
import numpy as np
from multiprocessing import Pool
T = 0.1


def grow(w, age, h=.2, R=60., keep_snaps=False):
    dt = h / 4; r = np.arange(1, round(R / h)) * h; keep = 1 - dt * 2 * np.maximum(0, (r - R + 15) / 15) ** 2
    u = -2 * r * np.exp(-(r / w) ** 2); p = u.copy(); n = round(age / dt); c = np.empty(n); snaps = []
    for i in range(n):
        y = u / r; lap = (np.r_[u[1:], 0] + np.r_[0, u[:-1]] - 2 * u) / h ** 2
        p, u = u, u + keep * (u - p) + dt * dt * (lap / (1 + T * y * y) - r * y * (1 + y) * (2 + y)); c[i] = y[0]
        if keep_snaps and i * dt > age - 12: snaps.append(y.copy())
    return r, c, dt, (np.array(snaps) if keep_snaps else None)


def beat(c, dt, t0, t1):
    x = c[round(t0 / dt):round(t1 / dt)]; x = x - x.mean(); i = np.flatnonzero((x[:-1] < 0) & (x[1:] >= 0))
    z = i - x[i] / (x[i + 1] - x[i]); return 2 * np.pi * (len(z) - 1) / ((z[-1] - z[0]) * dt), float(np.ptp(x))


def job(w):
    r, c, dt, _ = grow(w, 200); return w, beat(c, dt, 60, 100), beat(c, dt, 160, 200)


if __name__ == "__main__":
    with Pool(4) as p:
        for w, a, b in p.map(job, [1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 4.0]):
            print(f"width {w:.1f}: beat {a[0]:.4f} (swing {a[1]:.2f}) at t 60-100,  {b[0]:.4f} (swing {b[1]:.2f}) at t 160-200")
