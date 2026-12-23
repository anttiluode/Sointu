"""figure.png: charge of each ball over time, six pairs"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from analyse import track
INK, SOFT, GRID, L, R = "#191919", "#666666", "#c9c9c9", "#257de0", "#f47230"
RUNS = [("0.8_0.8_1_10", "Same clock, opposite phase", "repel; no charge moves"),
        ("0.8_0.8_0.5_10", "Same clock, quarter turn apart", "charge flows, then they part with new beats"),
        ("0.8_0.8_0.25_10", "Same clock, eighth of a turn", "one eats the other; the small one later evaporates"),
        ("0.8_0.8_0_10", "Same clock, in phase", "fuse into one ball (one curve), shedding 17%"),
        ("0.75_0.8_0_14", "Different clocks, 14 apart", "phase rotates; the pull averages away"),
        ("0.8_-0.8_0_10", "Ball and antiball", "pass through each other, each losing 38%")]
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
f, ax = plt.subplots(2, 3, figsize=(15, 8), dpi=130, sharex=True); f.subplots_adjust(left=.06, right=.98, top=.84, bottom=.08, hspace=.42, wspace=.22)
for a, (n, title, sub) in zip(ax.flat, RUNS):
    D = track(f"runs/{n}.npz"); t = D["t"]
    [a.spines[s].set_visible(False) for s in ("top", "right")]; [a.spines[s].set_color(GRID) for s in ("left", "bottom")]; a.tick_params(color=GRID)
    a.axhline(0, color="#ececec", lw=1, zorder=0)
    a.plot(t, D["QL"], color=L, lw=2, label="left ball"); a.plot(t, D["QR"], color=R, lw=2, label="right ball", ls="--" if n == "0.8_0.8_0_10" else "-")
    a.set_title(title, loc="left", fontsize=11.5); a.text(0, 1.0, sub, transform=a.transAxes, color=SOFT, fontsize=9.5, va="bottom")
    a.set_title(title + "\n", loc="left", fontsize=11.5)
for a in ax[1]: a.set_xlabel("time")
for a in ax[:, 0]: a.set_ylabel("charge in each half of the box")
ax[0, 0].legend(loc="center right", frameon=False)
f.text(.06, .94, "Two Q-balls: a conserved charge turns the clocks into particles that trade, fuse and pass through", fontsize=14, weight="semibold")
f.savefig("figure.png", facecolor="white")
