"""lens.png: the m = 2 mode with and without self-lensing (runs from lens.py)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C = ["#c0392b", "#e0703a", "#d4a017", "#3a9a5b", "#2a6fdb", "#9b59b6"]
ld = lambda n: np.load(f"runs/lens_{n}.npz")
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
a = ax[0]
for k, T in enumerate(("0", "0.025", "0.05", "0.075", "0.1", "0.2")):
    d = ld(f"T{T}_white"); a.semilogy(d["t"], np.maximum(d["c"][:, 1], 1e-6), color=C[k], lw=1.3, label=f"T = {T}")
d = ld("fine_T0.05"); a.semilogy(d["t"], d["c"][:, 1], color=C[2], ls=":", lw=1.2, label="T = 0.05, finer grid")
d = ld("fine_T0.1"); a.semilogy(d["t"], d["c"][:, 1], color=C[4], ls=":", lw=1.2, label="T = 0.1, finer grid")
a.set(xlabel="time", ylabel="|c_2| (two-lobed lopsidedness)", ylim=(1e-6, 2), title="A. Same ring, 0.1% white noise:\nthe lens turns m = 2 growth off near T = 0.075")
a.legend(fontsize=8, ncol=2)
a = ax[1]
for k, (n, lab) in enumerate((("T0.1_astra015", "kick 0.015"), ("T0.1_astra02", "kick 0.02"), ("T0.1_astra025", "kick 0.025"), ("T0.1_astra03", "kick 0.03"))):
    d = ld(n); a.semilogy(d["t"], d["c"][:, 1], color=C[[4, 3, 2, 0][k]], lw=1.3, label=lab)
a.set(xlabel="time", ylabel="|c_2|", ylim=(1e-3, 2), title="B. T = 0.1, TorusAstra's cos 2θ kick:\nbounded up to 0.025, broken at 0.03")
a.legend(fontsize=8)
a = ax[2]
for n, col, lab in (("T0_white", C[0], "T = 0"), ("T0.05_white", C[2], "T = 0.05"), ("T0.1_white", C[4], "T = 0.1"), ("T0.2_white", C[5], "T = 0.2")):
    d = ld(n); a.plot(d["t"], d["R"], color=col, lw=1, label=lab)
a.set(xlabel="time", ylabel="charge-weighted radius (inside 14)", ylim=(0, 14), title="C. Radius: with the lens the ring stays at ~4.5;\nwithout, the pieces fly out")
a.legend(fontsize=8)
plt.tight_layout(); plt.savefig("lens.png", dpi=110)
