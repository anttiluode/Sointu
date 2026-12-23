"""Real time: does a wound ring find its radius by itself?

Start the same charge Q and winding n as a crude Gaussian ring at different radii R0 (amplitude 1.5, the width chosen
so every start carries exactly Q, all turning at w0 = 0.7), let the full wave equation run, and watch the radius.
Axial symmetry with winding: phi = u(rho, z, t) e^{i n theta}, so

    u_tt = lap_{rho,z} u - n^2 u / rho^2 - (1 - 1.2|u|^2 + 0.35|u|^4) u

Leapfrog, h = 0.4, dt = 0.05, a sponge beyond rho = 32 and |z| = 20 eats what is radiated. Nothing else is damped.
Saved every 0.5: the charge inside the sponge-free box, its charge-weighted radius, the peak |u| and the field on z = 0.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, json, numpy as np
from multiprocessing import Pool

H, DT, A, W0 = .4, .05, 1.5, .7


def run(job):
    n, Q, R0, end = job
    z = np.arange(-round(28 / H), round(28 / H) + 1) * H; rho = (np.arange(round(40 / H)) + .5) * H; R = rho[:, None]
    vol = 2 * np.pi * R * H * H
    keep = 1 - DT * 2 * np.clip(np.maximum(abs(z) - 20, R - 32) / 8, 0, 1) ** 2
    inner = (abs(z) < 20) & (R < 32)
    g = lambda w: A * np.exp(-((R - R0) ** 2 + z ** 2) / w ** 2) * np.minimum(R / R0, 1) ** n
    lo, hi = .05, 12.0                                          # width giving exactly charge Q:  Q = w0 int |u|^2
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if W0 * (g(mid) ** 2 * vol).sum() < Q else (lo, mid)
    u = g(lo).astype(complex); p = u * np.exp(-1j * W0 * DT)
    cr = H / (2 * R); cent = n * n / R ** 2
    rec = dict(t=[], Q=[], R=[], fmax=[], mid=[])
    for i in range(round(end / DT) + 1):
        if i % 10 == 0:
            q = np.imag(np.conj(p) * u) / DT * vol * inner; I = abs(u) ** 2
            rec["t"].append(i * DT); rec["Q"].append(q.sum()); rec["R"].append((R * q).sum() / q.sum())
            rec["fmax"].append(np.sqrt(I.max())); rec["mid"].append(u[:, len(z) // 2].astype("c8"))
        L = -4 * u; L[:, 1:] += u[:, :-1]; L[:, :-1] += u[:, 1:]
        L[:-1] += (1 + cr[:-1]) * u[1:]; L[1:] += (1 - cr[1:]) * u[:-1]; L[0] += (1 - cr[0]) * u[0] * (n == 0)
        I = (u * u.conj()).real
        p, u = u, u + keep * (u - p) + DT * DT * (L / H ** 2 - (cent + 1 - 1.2 * I + .35 * I * I) * u)
    assert np.isfinite(u).all()
    os.makedirs("runs", exist_ok=True)
    np.savez_compressed(f"runs/ax_{n}_{Q}_{R0}.npz", rho=rho, **{k: np.array(v) for k, v in rec.items()}, n=n, Q0=Q, R0=R0, width0=lo)
    return n, Q, R0, lo, rec["Q"][-1], np.mean(rec["R"][-200:]), np.std(rec["R"][-200:]), rec["fmax"][-1]


JOBS = [(1, 1200, R0, 800) for R0 in (2, 3, 4.35, 6, 9, 13)] + [(2, 2200, R0, 800) for R0 in (3, 5, 7.35, 10, 14)] \
     + [(3, 3000, R0, 800) for R0 in (6, 10.35, 15)] + [(1, 500, R0, 800) for R0 in (2, 3.5, 6)]
if __name__ == "__main__":
    ref = {(r["n"], r["Q"]): r["Rq"] for r in json.load(open("rings.json"))}
    with Pool(6) as pool:
        for n, Q, R0, w, Qe, Rm, Rs, fm in pool.imap(run, JOBS):
            print(f"n {n}  Q {Q:5d}  start R0 {R0:5.2f} (width {w:.2f})  ->  charge kept {Qe:7.1f}  radius over last 100: {Rm:5.2f} +- {Rs:.2f}"
                  f"   peak {fm:.2f}   (stationary ring: {ref.get((n, Q), float('nan')):.2f})", flush=True)
