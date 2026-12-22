"""figure_network.png from results/network.json and results/long.json"""
import json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
INK, SOFT, GRID, BLUE, ORANGE, AQUA = "#191919", "#666666", "#c9c9c9", "#257de0", "#f47230", "#00b894"
d = json.load(open("results/network.json")); z = json.load(open("results/long.json")); L = np.array(d["L"])
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10.5, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
f, (a, b, c) = plt.subplots(1, 3, figsize=(15, 5.4), width_ratios=[1, 1.15, 1.5], dpi=130); f.subplots_adjust(left=.05, right=.98, top=.8, bottom=.13, wspace=.45)
for ax in (a, b, c): [ax.spines[s].set_visible(False) for s in ("top", "right")]; [ax.spines[s].set_color(GRID) for s in ("left", "bottom")]; ax.tick_params(color=GRID)
mixes = ["0", "0.1", "0.25", "0.5", "0.75", "1.0"]
for v, t in ((.386, "random"), (.531, "chaos"), (.600, "chaos with an arrow")):
    a.axhline(v, color="#c4c4c4", lw=1.2, zorder=0); a.text(.55, v + .004, t, va="bottom", color=SOFT, fontsize=9.5)
a.plot([float(m) for m in mixes], [d[m]["r"] for m in mixes], "-o", color=BLUE, lw=2, ms=8, mec="white", mew=1.2)
a.plot([1.1], [d["dft"]["r"]], "D", color=AQUA, ms=8, mec="white", mew=1.2); a.text(1.1, d["dft"]["r"] - .014, "even\njunction", ha="center", va="top", fontsize=9.5, color=INK)
a.plot([1.1], [.617], "o", color=ORANGE, ms=8, mec="white", mew=1.2); a.text(1.06, .617, "zeta zeros", ha="right", va="center", fontsize=9.5)
a.set_xlim(-.05, 1.2); a.set_ylim(.35, .64); a.set_xticks([0, .25, .5, .75, 1]); a.set_xticklabels(["0\nseparate\nrings", ".25", ".5", ".75", "1\nfull\njunction"])
a.set_ylabel("r (neighbouring gaps)"); a.set_title("Short range: coupling makes the levels repel", loc="left", fontsize=11.5)
b.plot(L, z["gue"], color="#8a8a8a", lw=2); b.text(30.5, z["gue"][-1], "random matrices", va="center", color=SOFT, fontsize=9.5)
b.plot(L, d["0"]["var"], color=BLUE, lw=2, ls=(0, (1, 2))); b.text(30.5, d["0"]["var"][-1], "separate rings", va="center", fontsize=9.5)
b.plot(L, d["1.0"]["var"], color=BLUE, lw=2); b.text(30.5, d["1.0"]["var"][-1], "full junction", va="center", fontsize=9.5)
b.plot(L, d["dft"]["var"], color=AQUA, lw=2); b.text(30.5, d["dft"]["var"][-1] + .02, "even junction", va="center", fontsize=9.5)
b.plot(L, z["zeta"], color=ORANGE, lw=2); b.text(30.5, z["zeta"][-1] - .05, "zeta zeros", va="center", fontsize=9.5)
b.set_xlim(0, 30); b.set_ylim(0, 3.6); b.set_xlabel("window holding L levels on average"); b.set_ylabel("number variance")
b.set_title("Long range: every version stops growing", loc="left", fontsize=11.5)
n = np.arange(2, 26); kind = lambda q: "p" if all(q % k for k in range(2, q)) else ("pp" if len({k for k in range(2, q + 1) if q % k == 0 and all(k % j for j in range(2, k))}) == 1 else "c")
Zt, Zs = np.array(z["tau_zeta"]), np.convolve(z["len_zeta"], np.ones(15) / 15, "same"); Zs = Zs / Zs.max()
Nt, Ns = np.array(d["tau"]), np.array(d["dft"]["len"])
for q in n:
    hz = Zs[np.argmin(abs(Zt - np.log(q)))]; hn = Ns[np.argmin(abs(Nt - np.log(q)))]; k = kind(q)
    c.vlines(np.log(q), 0, hz, color=ORANGE, lw=3); c.vlines(np.log(q), -hn, 0, color=AQUA, lw=3)
    if k == "p" or max(hz, hn) > .04: c.text(np.log(q), max(hz, .02) + .03, str(q), ha="center", va="bottom", fontsize=9.5, color=INK if k == "p" else SOFT)
c.axhline(0, color=GRID, lw=1); c.set_xlim(.55, 3.3); c.set_ylim(-1.12, 1.15); c.set_yticks([-1, -.5, 0, .5, 1]); c.set_yticklabels(["1", ".5", "0", ".5", "1"])
c.text(.6, .97, "zeta zeros", color=INK, fontsize=10); c.text(.6, -1.05, "even junction", color=INK, fontsize=10)
c.set_xlabel("loop length = log n  (labels: primes in black, others grey)"); c.set_ylabel("peak height (tallest = 1)")
c.set_title("Which loops each one spells", loc="left", fontsize=11.5)
f.text(.05, .93, "A flower of TADS wires, one loop of length log p per prime: it repels and saturates, but it spells the primes unevenly.", fontsize=14, weight="semibold")
f.savefig("figure_network.png", facecolor="white")
