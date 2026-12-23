"""Concentric rings, full 3D: a winding-1 ring inside a winding-3 ring.

Each is the exact stationary ring of its own charge and winding (profile.py). On their own they sit at radius
4.8 (n = 1, Q = 1200) and 10.4 (n = 3, Q = 3000), so they nest with a gap. They turn at different rates
(w = 0.687 and 0.691) and carry different spin (J = 1200 and 9000). Question: do they keep apart as shells,
pass charge across, or merge? The charge is split at rho = 7.6 (halfway) and followed in time; c_m measures how
lopsided each shell becomes round its length. Second run: the same two with the outer one also n = 1 (it then
has no reason to stay big, so this is the control).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, numpy as np
from multiprocessing import Pool
from scipy.interpolate import RegularGridInterpolator
from profile import ring

H, DT, L = .4, .1, 22


def run(job):
    name, parts, end = job
    x = np.arange(-round(L / H), round(L / H) + 1) * H; X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    P = np.hypot(X, Y); TH = np.arctan2(Y, X)
    rng = np.random.default_rng(2); u = 0; p = 0
    for n, Q, R0, shift in parts:
        r = ring(Q, n, R0=R0, h=H, RHO=L, Z=L)
        f = RegularGridInterpolator((r["rho"], r["z"]), r["f"], bounds_error=False, fill_value=0)((np.clip(P, r["rho"][0], None), Z))
        if shift:                                                  # move the ring outward by `shift` (control run)
            f = RegularGridInterpolator((r["rho"] + shift, r["z"]), r["f"], bounds_error=False, fill_value=0)((P, Z))
        v = f * np.exp(1j * n * TH); u = u + v; p = p + v * np.exp(-1j * r["w"] * DT)
    u = u * (1 + .01 * rng.standard_normal(u.shape)); p = p * (1 + .01 * rng.standard_normal(u.shape))
    edge = np.maximum.reduce([abs(X), abs(Y), abs(Z)])
    keep = 1 - DT * 2 * np.clip((edge - (L - 5)) / 5, 0, 1) ** 2; inner = edge < L - 5
    ins = (P < 7.6)[inner]; Em = np.exp(-1j * np.outer(np.arange(1, 7), TH[inner]))
    rec = dict(t=[], Qin=[], Qout=[], cin=[], cout=[], snaps=[], snap_t=[], Rq=[])
    for i in range(round(end / DT) + 1):
        if i % 10 == 0:
            q = (np.imag(np.conj(p) * u) / DT)[inner]
            rec["t"].append(i * DT); rec["Qin"].append(q[ins].sum() * H ** 3); rec["Qout"].append(q[~ins].sum() * H ** 3)
            rec["cin"].append(abs(Em[:, ins] @ q[ins]) / q[ins].sum()); rec["cout"].append(abs(Em[:, ~ins] @ q[~ins]) / q[~ins].sum())
            rec["Rq"].append(float((P[inner] * q).sum() / q.sum()))
        if i % round(end / DT / 8) == 0:
            rec["snaps"].append(abs(u[:, :, len(x) // 2]).astype("f4")); rec["snap_t"].append(i * DT)
        lap = -6 * u
        for ax in range(3):
            lap += np.roll(u, 1, ax) + np.roll(u, -1, ax)
        I = (u * u.conj()).real
        p, u = u, u + keep * (u - p) + DT * DT * (lap / H ** 2 - (1 - 1.2 * I + .35 * I * I) * u)
    os.makedirs("runs", exist_ok=True)
    np.savez_compressed(f"runs/sh_{name}.npz", x=x, **{k: np.array(v) for k, v in rec.items()})
    return name, rec["Qin"][0], rec["Qout"][0], rec["Qin"][-1], rec["Qout"][-1], rec["cin"][-1], rec["cout"][-1]


JOBS = [("n1_in_n3", [(1, 1200, 5, 0), (3, 3000, 10, 0)], 600), ("n1_in_n1", [(1, 1200, 5, 0), (1, 1200, 5, 5.6)], 600)]
if __name__ == "__main__":
    with Pool(2) as pool:
        for name, a, b, c, d, ci, co in pool.imap(run, JOBS):
            print(f"{name}: inner charge {a:.0f} -> {c:.0f}, outer {b:.0f} -> {d:.0f};  lopsided at end: inner {np.round(ci, 3)}  outer {np.round(co, 3)}", flush=True)
