"""figure.png from results/*.json"""
import json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from sointu import field, place
INK, SOFT, BLUE, ORANGE = "#191919", "#666666", "#257de0", "#f47230"
R = {q["name"]: q for part in ("controls", "atoms", "zeta") for q in json.load(open(f"results/{part}.json"))}
rows = [("one round atom", "one round atom, twist 0"), ("one round atom, twisted ¼ turn", "one round atom, twist 0.25"), ("eight atoms", "eight atoms, twist 0"),
        ("eight atoms, twisted 1/50 turn", "eight atoms, twist 0.02"), ("eight atoms, twisted 1/10 turn", "eight atoms, twist 0.1"), ("eight atoms, twisted ¼ turn", "eight atoms, twist 0.25"),
        ("eight atoms, twisted ½ turn", "eight atoms, twist 0.5"), ("eight atoms, twisted 1 turn", "eight atoms, twist 1"), ("zeta zeros 1000–1499", "zeta zeros 1000-1499")]
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 11, "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": INK})
f, (a, b) = plt.subplots(1, 2, figsize=(13, 5.6), width_ratios=[1, 1.35], dpi=130)
f.subplots_adjust(left=.03, right=.975, top=.8, bottom=.13, wspace=.52)
x, y = np.meshgrid(np.linspace(0, 64, 384), np.linspace(0, 51, 306))
im = a.imshow(1 / np.sqrt(1 + 5 * field(place(0), x, y) ** 2), origin="lower", extent=(0, 64, 0, 51), vmin=.2, vmax=1,
              cmap=LinearSegmentedColormap.from_list("b", ["#0e3d7e", "#257de0", "#84b9f3", "#ffffff"]))
a.set_xticks([]); a.set_yticks([]); [s.set_color("#c9c9c9") for s in a.spines.values()]
a.set_title("One of the 20 boxes: eight frozen atoms", loc="left", fontsize=12, color=INK)
c = f.colorbar(im, ax=a, orientation="horizontal", fraction=.045, pad=.05); c.set_label("wave speed (dark = time runs slow)"); c.outline.set_visible(False)
for v, t in ((.386, "random"), (.531, "chaos"), (.600, "chaos with\na time arrow")):
    b.axvline(v, color="#c4c4c4", lw=1.2, zorder=0); b.text(v, -1.0, t, ha="center", va="bottom", color=SOFT, fontsize=10, linespacing=1.05)
for i, (lab, k) in enumerate(rows):
    q = R[k]; col = ORANGE if "zeta" in k else BLUE
    b.errorbar(q["r"], i, xerr=2 * q["se"], fmt="o", ms=9, color=col, elinewidth=2, mec="white", mew=1.2); b.text(.668, i, f"{q['r']:.3f}", va="center", ha="right", color=INK)
b.set_yticks(range(len(rows)), [r[0] for r in rows]); b.set_ylim(len(rows) - .4, -.7); b.set_xlim(.35, .67); b.set_xticks([.4, .45, .5, .55, .6])
b.tick_params(length=0); [b.spines[s].set_visible(False) for s in ("top", "right", "left")]; b.spines["bottom"].set_color("#c9c9c9")
b.set_xlabel("how strongly neighbouring levels keep apart (r); bars are ± 2 standard errors")
f.text(.03, .93, "A crowd of twisted TADS atoms spaces its notes like the zeta zeros. One atom does not.", fontsize=15.5, weight="semibold")
f.savefig("figure.png", facecolor="white")
