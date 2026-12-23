"""figure.png: the rings choose their radius; what 3D does to them; nested rings."""
import glob, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from profile import ring

C = ["#2a6fdb", "#e0703a", "#3a9a5b", "#9b59b6", "#c0392b", "#7f8c8d"]
fig, ax = plt.subplots(2, 3, figsize=(16, 9.6)); ax = ax.ravel()

# A: radius in time, winding 1, Q = 1200, six starts
a = ax[0]; st = json.load(open("rings.json"))
for k, fn in enumerate(sorted(glob.glob("runs/ax_1_1200_*.npz"), key=lambda s: float(s.split("_")[-1][:-4]))):
    d = np.load(fn); a.plot(d["t"], d["R"], color=C[k % 6], lw=1.1, label=f"start R = {float(d['R0']):g}")
a.axhline(next(r["Rq"] for r in st if r["n"] == 1 and r["Q"] == 1200), color="k", ls="--", lw=1, label="stationary ring")
a.set(xlabel="time", ylabel="radius of the charge", title="A. Winding 1, charge 1200: every start ends at one radius", ylim=(0, 14))
a.legend(fontsize=8, ncol=2)

# B: windings 2 and 3
a = ax[1]
for k, fn in enumerate(sorted(glob.glob("runs/ax_2_2200_*.npz")) + sorted(glob.glob("runs/ax_3_3000_*.npz"))):
    d = np.load(fn); n = int(d["n"])
    a.plot(d["t"], d["R"], color=C[k % 6] if n == 2 else C[(k + 2) % 6], lw=.9, ls="-" if n == 2 else ":",
           label=f"n={n}, start {float(d['R0']):g}")
for n, Q in ((2, 2200), (3, 3000)):
    a.axhline(next(r["Rq"] for r in st if r["n"] == n and r["Q"] == Q), color="k", ls="--", lw=1)
a.set(xlabel="time", ylabel="radius of the charge", title="B. Windings 2 and 3: same radius on average, still breathing", ylim=(0, 20))
a.legend(fontsize=7, ncol=2)

# C: the map of stationary rings
a = ax[2]
for n in range(4):
    s = sorted((r["Q"], r["Rq"], r["EQ"]) for r in st if r["n"] == n); q, R, e = np.array(s).T
    a.plot(q, R, "-", color=C[n], lw=1.5, label=f"n = {n}" + (" (plain Q-ball)" if n == 0 else ""))
    a.plot(q[e < 1], R[e < 1], "o", color=C[n], ms=4); a.plot(q[e >= 1], R[e >= 1], "o", mfc="white", color=C[n], ms=4)
a.set(xscale="log", xlabel="charge Q", ylabel="radius (charge-weighted)",
      title="C. Each (winding, charge) has one ring\nfilled: E/Q < 1, cannot fall apart into free quanta")
a.legend(fontsize=8)

# D: cross-sections of the rings at Q = 3000
a = ax[3]
for n in (0, 1, 2, 3):
    r = ring(3000, n, R0=.5 if n == 0 else 4 + 2 * n, RHO=20, Z=10)
    a.plot(r["rho"], r["f"][:, len(r["z"]) // 2], color=C[n], lw=1.5, label=f"n = {n},  w = {r['w']:.3f}")
a.set(xlabel="distance from the axis (z = 0)", ylabel="|phi|", title="D. Charge 3000: winding pushes the lump out into a ring")
a.legend(fontsize=8)

# E: 3D lopsidedness
a = ax[4]
for k, fn in enumerate(sorted(glob.glob("runs/r3_*.npz"))):
    d = np.load(fn); n = int(d["n"]); c = d["c"]; m = np.argmax(c[np.argmax(c.max(1) > .1)])
    a.semilogy(d["t"], c.max(1), color=C[n], lw=1.3, label=f"n = {n}: first to grow is m = {m + 1}")
a.set(xlabel="time", ylabel="lopsidedness round the ring (largest |c_m|)", title="E. Full 3D, 1% noise: every ring breaks", ylim=(1e-4, 1.5))
a.legend(fontsize=8)

# F: the winding-1 ring breaking, z = 0 slices
a = ax[5]; d = np.load("runs/r3_1_1200.npz"); x = d["x"]; sn = d["snaps"]; ts = d["snap_t"]; ks = [0, 3, 4, 5]
tiles = [sn[k] / sn[k].max() for k in ks]; img = np.block([[tiles[0].T, tiles[1].T], [tiles[2].T, tiles[3].T]])
a.imshow(img, origin="lower", cmap="magma"); a.set_xticks([]); a.set_yticks([])
w = sn[0].shape[0]
for (i, j), k in zip(((0, 0), (1, 0), (0, 1), (1, 1)), ks):
    a.text(i * w + 4, j * w + w - 12, f"t = {ts[k]:.0f}", color="w", fontsize=9)
a.set_title("F. Full 3D, winding 1: the ring pinches in two\nand its spin flings the halves apart")
plt.tight_layout(); plt.savefig("figure.png", dpi=110)
