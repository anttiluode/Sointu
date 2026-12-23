"""Full 3D, no symmetry imposed: does a wound ring stay a ring, or does it break into pieces?

The axisymmetric runs can only see a ring change its radius and thickness. In 3D it can also wobble or split round
its length (azimuthal modes e^{i m theta}). Start the exact stationary ring of profile.py (same h = 0.4), add 1%
random noise so every mode is seeded, and evolve the full Cartesian equation
    phi_tt = lap phi - (1 - 1.2|phi|^2 + 0.35|phi|^4) phi
(leapfrog, dt = 0.1, sponge on the outer 6 units). Every 1.0: the charge in the box, and how lopsided the charge
is round the ring: |c_m| = |sum q e^{-i m theta}| / sum q for m = 1..6 (0 for a perfect ring, 1 for one lump).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, numpy as np
from multiprocessing import Pool
from scipy.interpolate import RegularGridInterpolator
from profile import ring

H, DT = .4, .1


def run(job):
    n, Q, L, end = job
    r = ring(Q, n, R0=4 + 2 * n, h=H, RHO=L, Z=L)
    x = np.arange(-round(L / H), round(L / H) + 1) * H; X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    P = np.hypot(X, Y); TH = np.arctan2(Y, X)
    f = RegularGridInterpolator((r["rho"], r["z"]), r["f"], bounds_error=False, fill_value=0)((np.clip(P, r["rho"][0], None), Z))
    rng = np.random.default_rng(1)
    u = f * np.exp(1j * n * TH) * (1 + .01 * (rng.standard_normal(f.shape) + 1j * rng.standard_normal(f.shape)))
    p = u * np.exp(-1j * r["w"] * DT)
    edge = np.maximum.reduce([abs(X), abs(Y), abs(Z)])
    keep = 1 - DT * 2 * np.clip((edge - (L - 6)) / 6, 0, 1) ** 2; inner = edge < L - 6
    E = np.exp(-1j * np.outer(np.arange(1, 7), TH[inner]))
    rec = dict(t=[], Q=[], c=[], snaps=[], snap_t=[])
    for i in range(round(end / DT) + 1):
        if i % 10 == 0:
            q = (np.imag(np.conj(p) * u) / DT)[inner]
            rec["t"].append(i * DT); rec["Q"].append(q.sum() * H ** 3); rec["c"].append(abs(E @ q) / q.sum())
        if i % round(end / DT / 8) == 0:
            rec["snaps"].append(abs(u[:, :, len(x) // 2]).astype("f4")); rec["snap_t"].append(i * DT)
        lap = -6 * u
        for ax in range(3):
            lap += np.roll(u, 1, ax) + np.roll(u, -1, ax)
        I = (u * u.conj()).real
        p, u = u, u + keep * (u - p) + DT * DT * (lap / H ** 2 - (1 - 1.2 * I + .35 * I * I) * u)
        if not np.isfinite(u[len(x) // 2, len(x) // 2, len(x) // 2]): break
    os.makedirs("runs", exist_ok=True)
    c = np.array(rec["c"])
    np.savez_compressed(f"runs/r3_{n}_{Q}.npz", x=x, t=rec["t"], Q=rec["Q"], c=c, snaps=np.array(rec["snaps"]), snap_t=rec["snap_t"],
                        n=n, Q0=Q, w=r["w"], R=r["Rq"])
    grow = [f"m{m + 1}: {c[0, m]:.3f}->{c[-1, m]:.3f}" for m in range(6)]
    return n, Q, r["w"], r["Rq"], rec["Q"][0], rec["Q"][-1], " ".join(grow)


JOBS = [(1, 1200, 16, 600), (2, 2200, 20, 600), (3, 3000, 22, 600)]
if __name__ == "__main__":
    jobs = JOBS[int(sys.argv[1]):int(sys.argv[2])] if len(sys.argv) > 2 else JOBS
    with Pool(len(jobs)) as pool:
        for n, Q, w, R, Q0, Q1, g in pool.imap(run, jobs):
            print(f"n {n} Q {Q} (w {w:.3f}, radius {R:.2f}): charge in box {Q0:.1f} -> {Q1:.1f}   lopsidedness {g}", flush=True)
