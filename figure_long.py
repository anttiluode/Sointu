"""figure_long.png from results/long.json"""
import json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
INK, SOFT, GRID, BLUE, ORANGE = "#191919", "#666666", "#c9c9c9", "#257de0", "#f47230"
d = json.load(open("results/long.json")); L = np.array(d["L"])
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 11, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
f, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.6), dpi=130); f.subplots_adjust(left=.06, right=.97, top=.8, bottom=.13, wspace=.22)
for ax in (a, b): [ax.spines[s].set_visible(False) for s in ("top", "right")]; [ax.spines[s].set_color(GRID) for s in ("left", "bottom")]; ax.tick_params(color=GRID)
a.plot(L, d["gue"], color="#8a8a8a", lw=2); a.text(30.4, d["gue"][-1], "random matrices\nwith an arrow", va="center", color=SOFT, fontsize=10)
a.plot(L, d["berry"], color=ORANGE, lw=2, ls=(0, (4, 2))); a.text(30.4, d["berry"][-1] - .07, "sum over primes", va="center", color=SOFT, fontsize=10)
a.plot(L, d["zeta"], "o", ms=8, color=ORANGE, mec="white", mew=1.2); a.text(30.4, d["zeta"][-1] + .04, "zeta zeros", va="center", color=INK, fontsize=10)
La = L[:len(d["atoms"])]; a.plot(La, d["atoms"], "o", ms=8, color=BLUE, mec="white", mew=1.2); a.text(30.4, d["atoms"][-1], "TADS crowd", va="center", color=INK, fontsize=10)
a.set_xlim(0, 30); a.set_ylim(0, 2.05); a.set_xlabel("window holding L levels on average"); a.set_ylabel("wobble of the count (number variance)")
a.set_title("Where the resemblance breaks", loc="left", fontsize=12)
t, s = np.array(d["tau_zeta"]), np.convolve(d["len_zeta"], np.ones(15) / 15, "same"); s = s / s.max()
b.plot(t, s, color=ORANGE, lw=1.6)
for q, lab in ((2, "2"), (3, "3"), (4, "4"), (5, "5"), (7, "7"), (8, "8"), (9, "9"), (11, "11"), (13, "13"), (16, "16"), (17, "17"), (19, "19"), (23, "23")):
    x = np.log(q); h = s[np.argmin(abs(t - x))]; b.text(x, h + .03, lab, ha="center", va="bottom", color=INK if lab not in ("4", "8", "9", "16") else SOFT, fontsize=10)
b.set_xlim(.3, 3.25); b.set_ylim(0, 1.12); b.set_yticks([]); b.spines["left"].set_visible(False)
b.set_xlabel("loop length read from the ripples (log of the number above each peak)")
b.set_title("What the zeta zeros' ripples spell: log 2, log 3, log 5 …", loc="left", fontsize=12)
f.text(.06, .93, "Both break from random matrices near L ≈ 3: the zeros grow stiffer and spell out the primes, the atoms grow looser.", fontsize=14.5, weight="semibold")
f.savefig("figure_long.png", facecolor="white")
