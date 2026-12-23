"""figure.png: the media that ring at the zeros and at random-matrix notes, and where the primes are (and are not)."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from targets import Nbar
INK, SOFT, GRID = "#191919", "#666666", "#c9c9c9"; Z, G, S0 = "#257de0", "#f47230", "#9a9a9a"
F = np.load("fits.npz"); x, Vs = F["x"], F["Vs"]; H = x[1] - x[0]; T = np.load("targets.npz")
Vg = np.linspace(25, 330, 3051); taus = np.linspace(.2, 3.4, 3201); win = np.hanning(len(Vg))
def spec(d): d = d - np.polyval(np.polyfit(Vg, d, 2), Vg); s = np.abs(np.exp(1j * np.outer(taus, Vg)) @ (d * win)) ** 2; return s
width = lambda V: 2 * H * (V[None, :] < Vg[:, None]).sum(1)
stair = spec((Vg[:, None] > T["zeros"][None, :]).sum(1) - Nbar(Vg)); stair /= stair.max()
wz, wg = spec(width(F["zeros"]) - width(Vs)), spec(width(F["gue"]) - width(Vs)); m = max(wz.max(), wg.max()); wz /= m; wg /= m
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 10.5, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
f, ax = plt.subplots(1, 3, figsize=(16, 5.4), dpi=130); f.subplots_adjust(left=.05, right=.98, top=.78, bottom=.12, wspace=.25)
for a in ax: [a.spines[s].set_visible(False) for s in ("top", "right")]; [a.spines[s].set_color(GRID) for s in ("left", "bottom")]; a.tick_params(color=GRID)
a = ax[0]; k = x < 24
a.plot(x[k], Vs[k], color=S0, lw=2, label="smooth medium (average density only)"); a.plot(x[k], F["zeros"][k], color=Z, lw=1.6, label="rings exactly at the first 200 zeros")
a.plot(x[k], F["gue"][k], color=G, lw=1.2, alpha=.8, label="rings exactly at 200 random-matrix notes")
a.set_xlabel("position"); a.set_ylabel("height of the medium"); a.set_ylim(-20, 430); a.legend(loc="upper left", frameon=False, fontsize=9.5)
a.set_title("The media, solved backwards from the notes", loc="left", fontsize=11.5)
lp = [2, 3, 4, 5, 7, 8, 9, 11, 13]
for a, s, title in ((ax[1], [(stair, Z, "zeros")], "The notes themselves: prime lines"), (ax[2], [(wz, Z, "zeros' medium"), (wg, G, "random-matrix medium")], "The medium's shape: no prime lines")):
    for q in lp: a.axvline(np.log(q), color="#ececec", lw=1, zorder=0)
    for q in (2, 3, 5, 7): a.text(np.log(q), 1.04, f"log {q}", ha="center", color=SOFT, fontsize=9)
    for y, c, lab in s: a.plot(taus, y, color=c, lw=1.4, label=lab)
    a.set_xlim(.2, 2.6); a.set_ylim(0, 1.1); a.set_xlabel("length τ (the line of prime p sits at τ = log p)"); a.set_ylabel("power")
    a.set_title(title, loc="left", fontsize=11.5); a.legend(loc="center right", frameon=False, fontsize=9.5)
f.text(.05, .92, "Inverse hunt: a medium that rings at the zeta zeros is easy to find, but its shape hides the primes", fontsize=14, weight="semibold")
f.text(.05, .865, "The zeros' staircase has lines at log 2, 3, 5, 7 and none at composites. The smoothest exact medium shows no more lines than one fitted to random-matrix notes.", fontsize=10.5, color=SOFT)
f.savefig("figure.png", facecolor="white")
