"""Does self-lensing hold the ring together?

TorusAstra (Astra) found that a winding-1 ring with lensing T = 0.1 stays a ring to t = 1600, while ring3d.py here
(T = 0) breaks through m = 2 by t ~ 250. This asks why. Field energy (TorusAstra's model, written from an energy so
nothing is pumped in):

    1/2 |q_t|^2 + 1/2 g(s) |grad q|^2 + V(s),   g(s) = 1 / (1 + T s),   s = |q|^2
    V(s) = s/2 - 0.3 s^2 + 0.35 s^3 / 6          (the same potential as everywhere in this folder)

Large field: smaller gradient cost, so slower waves. That is best.py's "waves slow where the field is large", written
so that energy is conserved. The operator below follows TorusAstra's torus.py (g evaluated on each grid link, with the
-g'(s)|grad q|^2 q term). Grid, seed and step also follow TorusAstra: 96^3, h = 0.5, dt = 0.125, a Gaussian tube of
width 2.2 at R = 6, w0 = 0.8, Q = 1200, a radial sponge.

New here: the seed disturbance. Instead of TorusAstra's cos 2theta + sin 3theta + sin z, either 'white' noise of
the given size (every mode seeded equally, so the fastest-growing one wins) or 'astra' (theirs, for comparison).
Logged every 2: charge inside radius 14, the charge-weighted radius, and lopsidedness |c_m| = |sum q e^{-i m theta}|
/ sum q for m = 1..6, where q is the charge density inside radius 14.
Exponential growth of |c_m| = unstable (lensing only slows it). Bounded |c_m| = the lens holds the ring.
"""
import sys, json, numpy as np
try:
    import cupy as xp; GPU = True
except ImportError:
    xp = np; GPU = False

N, H, DT = 96, .5, .125


def force(q, T):
    s = q.real ** 2 + q.imag ** 2
    F = -(1 - 1.2 * s + .35 * s * s) * q
    for k in range(3):
        v = xp.roll(q, -1, k); d = v - q
        g = 1 / (1 + .5 * T * (s + v.real ** 2 + v.imag ** 2))
        b = g * d; a = .5 * T * g * g * (d.real ** 2 + d.imag ** 2)
        F += (b - xp.roll(b, 1, k) + (a + xp.roll(a, 1, k)) * q) / H ** 2
    return F


def run(name, T, kick, size, end, R=6, Q=1200, w0=.8, seed=1):
    a = (np.arange(N) - N // 2) * H; x, y, z = np.meshgrid(a, a, a, indexing="ij")
    r = np.hypot(x, y); th = np.arctan2(y, x); rad = np.sqrt(r * r + z * z)
    q = np.exp(-((r - R) ** 2 + z ** 2) / (2 * 2.2 ** 2)) * np.tanh(r / 1.5) * np.exp(1j * th)
    if kick == "astra":
        q = q * (1 + size * (np.cos(2 * th) + .5 * np.sin(3 * th) + .4 * np.sin(z)))
    else:
        g = np.random.default_rng(seed)
        q = q * (1 + size * (g.standard_normal(q.shape) + 1j * g.standard_normal(q.shape)))
    q = q * np.sqrt(Q / (w0 * (abs(q) ** 2).sum() * H ** 3))
    v = 1j * w0 * q
    drag = np.exp(-DT * np.clip((rad - N * H / 2 + 7) / 7, 0, 1) ** 2 * 1.6)
    inside = rad <= 14
    E = np.exp(-1j * np.outer(np.arange(1, 7), th[inside]))
    q, v, drag, Eg, rin = (xp.asarray(u) for u in (q.astype("c8"), v.astype("c8"), drag.astype("f4"), E.astype("c8"), r[inside].astype("f4")))
    ins = xp.asarray(inside)
    v -= .5 * DT * force(q, T)
    rec = dict(t=[], Q=[], R=[], c=[])
    for i in range(round(end / DT) + 1):
        if i % round(2 / DT) == 0:
            qd = (q.real * v.imag - q.imag * v.real)[ins]; tot = float(qd.sum())
            rec["t"].append(i * DT); rec["Q"].append(tot * H ** 3)
            rec["R"].append(float((rin * qd).sum()) / tot if tot > 1 else np.nan)
            rec["c"].append([float(u) for u in abs(Eg @ qd) / max(tot, 1e-9)])
        v += DT * force(q, T); v *= drag; q += DT * v
    c = np.array(rec["c"]); t = np.array(rec["t"])
    np.savez_compressed(f"runs/lens_{name}.npz", t=t, Q=rec["Q"], R=rec["R"], c=c, T=T, kick=kick, size=size)
    return name, c, t, rec


JOBS = {  # name: (T, kick, size, end)
    "T0_white": (0, "white", 1e-3, 600),
    "T0.05_white": (.05, "white", 1e-3, 800),
    "T0.1_white": (.1, "white", 1e-3, 1600),
    "T0.2_white": (.2, "white", 1e-3, 1600),
    "T0.1_astra015": (.1, "astra", .015, 1600),
    "T0.1_astra03": (.1, "astra", .03, 800),
    "T0.1_white02": (.1, "white", .02, 1600),
    "T0.025_white": (.025, "white", 1e-3, 800),
    "T0.075_white": (.075, "white", 1e-3, 1600),
    "T0.1_astra02": (.1, "astra", .02, 1600),
    "T0.1_astra025": (.1, "astra", .025, 1600),
}
if __name__ == "__main__":
    import os, time; os.makedirs("runs", exist_ok=True)
    names = sys.argv[1:] or list(JOBS)
    for nm in names:
        t0 = time.time(); _, c, t, rec = run(nm, *JOBS[nm])
        row = " ".join(f"t{int(tt)}:" + ",".join(f"{v:.0e}" for v in c[np.searchsorted(t, tt)][:4])
                       for tt in (0, 100, 200, 400, 800, 1200, 1600) if tt <= t[-1])
        print(f"{nm:14s} ({time.time() - t0:4.0f}s) Q {rec['Q'][0]:.0f}->{rec['Q'][-1]:.0f}  R end {rec['R'][-1]:.2f}  |c1..c4|: {row}", flush=True)
