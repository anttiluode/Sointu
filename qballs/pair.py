"""Two Q-balls (complex clocks with a conserved charge), 3D with axial symmetry, same grid as clocks/pair.py.

    phi_tt = lap(phi) - (1 - 1.2|phi|^2 + 0.35|phi|^4) phi
Each ball is the exact profile from profile.py, rotating as e^{i(w t + theta)}; w < 0 is an anti-Q-ball.
Saved every 0.2: the complex field on the axis, and the charge in each half (z < 0, z > 0) and in the sponge-free box.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, numpy as np
from multiprocessing import Pool
from profile import qball

H, DT = .4, .1


def run(job):
    wL, wR, th, d0, end = job; name = f"{wL}_{wR}_{th}_{d0}"
    z = np.arange(-round(40 / H), round(40 / H) + 1) * H; r = (np.arange(round(28 / H)) + .5) * H
    keep = 1 - DT * 2 * np.clip((np.maximum(abs(z) - 32, r[:, None] - 20)) / 8, 0, 1) ** 2
    inner = (abs(z) < 30) & (r[:, None] < 18)
    put = lambda w, pos, ph: np.interp(np.hypot(z - pos, r[:, None]), *qball(abs(w))[:2], right=0) * np.exp(1j * ph)
    u = put(wL, -d0 / 2, 0) + put(wR, d0 / 2, th * np.pi)
    p = put(wL, -d0 / 2, -wL * DT) + put(wR, d0 / 2, th * np.pi - wR * DT)
    cr = H / (2 * r[:, None]); vol = 2 * np.pi * r[:, None] * H * H; line, QL, QR, QI = [], [], [], []
    for i in range(round(end / DT)):
        if i % 2 == 0:
            q = np.imag(np.conj(p) * u) / DT * vol; line.append(u[0].astype("c8"))
            QL.append(q[:, z < 0].sum()); QR.append(q[:, z > 0].sum()); QI.append(q[inner].sum())
        L = -4 * u; L[:, 1:] += u[:, :-1]; L[:, :-1] += u[:, 1:]
        L[:-1] += (1 + cr[:-1]) * u[1:]; L[1:] += (1 - cr[1:]) * u[:-1]; L[0] += (1 - cr[0]) * u[0]
        I = (u * u.conj()).real
        p, u = u, u + keep * (u - p) + DT * DT * (L / H ** 2 - (1 - 1.2 * I + .35 * I * I) * u)
    assert np.isfinite(u).all()
    os.makedirs("runs", exist_ok=True)
    np.savez_compressed(f"runs/{name}.npz", z=z, dt=2 * DT, line=np.array(line), QL=QL, QR=QR, QI=QI, wL=wL, wR=wR, th=th, d0=d0)
    return name, QL[0], QR[0], QL[-1], QR[-1], QI[0], QI[-1]


JOBS = [(.8, .8, 0, 10, 300), (.8, .8, .5, 10, 300), (.8, .8, 1, 10, 300), (.8, -.8, 0, 10, 300),
        (.75, .8, 0, 10, 300), (.8, .85, 0, 10, 300), (.75, .8, 1, 10, 300), (.8, .8, 0, 14, 300),
        (.8, .9, 0, 10, 300), (.75, .85, 0, 10, 300), (.8, .8, .25, 10, 300), (.75, .8, 0, 14, 300)]
if __name__ == "__main__":
    jobs = JOBS[int(sys.argv[1]):int(sys.argv[2])] if len(sys.argv) > 2 else JOBS
    with Pool(4) as p:
        for n, a, b, c, d, e, f in p.map(run, jobs, chunksize=1):
            print(f"{n:16s} charge L/R start {a:8.2f} {b:8.2f}  end {c:8.2f} {d:8.2f}   inner box {e:8.2f} -> {f:8.2f}", flush=True)
