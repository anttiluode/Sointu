"""figure.png from runs/*_t600.npz and runs/300_300_0_12.npz"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from analyse import track
INK, SOFT, GRID = "#191919", "#666666", "#c9c9c9"
RUNS = [("300_300_0_12", "same beat, in step", "#257de0"), ("300_300_0.1_12_t600", "same beat, 0.1 turn apart", "#f47230"),
        ("300_400_0_12_t600", "beats differ by 0.013", "#00b894"), ("300_700_0_12_t600", "beats differ by 0.025", "#6a4ce2"),
        ("150_700_0_12_t600", "beats differ by 0.056", "#f2a600")]
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10.5, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
f, (a, b) = plt.subplots(1, 2, figsize=(14, 5.6), dpi=130); f.subplots_adjust(left=.06, right=.93, top=.8, bottom=.12, wspace=.22)
for ax in (a, b): [ax.spines[s].set_visible(False) for s in ("top", "right")]; [ax.spines[s].set_color(GRID) for s in ("left", "bottom")]; ax.tick_params(color=GRID)
for n, lab, col in RUNS:
    R = track(f"runs/{n}.npz"); t, ok = R["t"], R["alive"] & (R["t"] > 3) & (R["t"] < R["t"][-1] - 3)
    if n == "300_300_0_12": ok &= t < t[np.argmax(~R["alive"] & (t > 5))]        # stop at the merger; afterwards there is one core
    d = np.where(ok, R["d"], np.nan); p = np.where(ok, R["dphi"], np.nan); p -= np.round(p[np.flatnonzero(ok)[0]])
    a.plot(t, d, color=col, lw=2, label=lab); b.plot(t, p, color=col, lw=2)
    if n == "300_300_0_12":
        tm = t[ok][-1]; a.plot([tm], [d[ok][-1]], "o", color=col, ms=8, mec="white"); a.text(tm + 8, d[ok][-1] - .3, "merge", color=INK, va="top", fontsize=10)
a.set_xlabel("time"); a.set_ylabel("distance between the cores"); a.set_xlim(0, 600); a.set_ylim(0, 32)
a.set_title("Distance: every pair but the exact one flies apart", loc="left", fontsize=11.5)
for v in (-1, -.5, 0, .5, 1, 1.5): b.axhline(v, color="#ececec", lw=1, zorder=0)
b.text(603, .5, "opposite", va="center", color=SOFT, fontsize=9.5); b.text(603, 0, "in step", va="center", color=SOFT, fontsize=9.5); b.text(603, 1, "in step", va="center", color=SOFT, fontsize=9.5)
b.text(603, -.5, "opposite", va="center", color=SOFT, fontsize=9.5); b.text(603, 1.5, "opposite", va="center", color=SOFT, fontsize=9.5); b.text(603, -1, "in step", va="center", color=SOFT, fontsize=9.5)
b.set_xlabel("time"); b.set_ylabel("relative phase (turns)"); b.set_xlim(0, 600)
b.set_title("Relative phase: it slips through opposite as they meet", loc="left", fontsize=11.5)
a.legend(loc="upper left", frameon=False, fontsize=10)
f.text(.06, .93, "Two PhiWorld clocks: the pull follows their timing, the timing slips as they meet, and they bounce apart", fontsize=14, weight="semibold")
f.savefig("figure.png", facecolor="white")
