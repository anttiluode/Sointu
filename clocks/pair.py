"""Two clocks with matched or mismatched beats, 3D with axial symmetry.

Each core is grown alone (radial code, seed width 2.8) to its own age, so they beat at different rates;
then both are placed d0 apart on the axis with a chosen phase offset. Equation as in atom/core_modes.py:
    y_tt = lap(y) / (1 + 0.1 y^2) - y (1 + y)(2 + y)
Writes runs/<name>.npz with the axis line every 0.2 time units.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, numpy as np
from multiprocessing import Pool
from beat import grow

H, DT = .4, .1                         # pair grid and step; radial seeds use h=.2, dt=.05


def seed(age, turn):
    """radial profile at a chosen phase: `turn` of a period after the centre's deepest point, plus the step before"""
    r, c, dt, S = grow(2.8, age, keep_snaps=True); y0 = S[:, 0]
    lo = np.flatnonzero((y0[1:-1] < y0[:-2]) & (y0[1:-1] <= y0[2:])) + 1; per = np.diff(lo).mean()
    k = int(lo[0] + round(turn * per)); return np.r_[0, r], np.r_[S[k][0], S[k]], np.r_[S[k - 2][0], S[k - 2]], 2 * np.pi / (per * dt)


def run(job):
    ageL, ageR, turn, d0, end = job; name = f"{ageL}_{ageR}_{turn}_{d0}" + ("" if end == 300 else f"_t{end}")
    z = np.arange(-round(40 / H), round(40 / H) + 1) * H; r = (np.arange(round(28 / H)) + .5) * H
    keep = 1 - DT * 2 * np.clip((np.maximum(abs(z) - 32, r[:, None] - 20)) / 8, 0, 1) ** 2
    xs, a1, a0, wL = seed(ageL, 0); _, b1, b0, wR = seed(ageR, turn)
    put = lambda x, v, pos: np.interp(np.hypot(z - pos, r[:, None]), x, v, right=0)
    u = put(xs, a1, -d0 / 2) + put(xs, b1, d0 / 2); p = put(xs, a0, -d0 / 2) + put(xs, b0, d0 / 2)
    cr = H / (2 * r[:, None]); line = []
    for i in range(round(end / DT)):
        if i % 2 == 0: line.append(u[0].astype("f4"))
        L = -4 * u; L[:, 1:] += u[:, :-1]; L[:, :-1] += u[:, 1:]
        L[:-1] += (1 + cr[:-1]) * u[1:]; L[1:] += (1 - cr[1:]) * u[:-1]; L[0] += (1 - cr[0]) * u[0]   # mirror at r = 0
        p, u = u, u + keep * (u - p) + DT * DT * (L / H ** 2 / (1 + .1 * u * u) - u * (1 + u) * (2 + u))
    assert np.isfinite(u).all()
    os.makedirs("runs", exist_ok=True); np.savez_compressed(f"runs/{name}.npz", z=z, dt=2 * DT, line=np.array(line), wL=wL, wR=wR, d0=d0)
    return name, wL, wR


JOBS = [(300, 300, 0, 12, 300), (300, 300, .5, 12, 300), (300, 400, 0, 12, 300), (300, 500, 0, 12, 300), (300, 700, 0, 12, 300),
        (150, 700, 0, 12, 300), (300, 500, .5, 12, 300), (300, 400, 0, 10, 300), (300, 500, 0, 10, 300), (150, 700, 0, 10, 300)]
LONG = [(300, 500, 0, 12, 600), (300, 500, .5, 12, 600), (300, 700, 0, 12, 600), (300, 400, 0, 12, 600), (150, 700, 0, 12, 600),
        (300, 300, .25, 12, 600), (300, 300, .1, 12, 600)]
if __name__ == "__main__":
    with Pool(4) as p:
        for n, a, b in p.map(run, LONG if "long" in sys.argv else JOBS, chunksize=1): print(f"{n:16s} beats {a:.4f} / {b:.4f}  mismatch {b - a:+.4f}", flush=True)
