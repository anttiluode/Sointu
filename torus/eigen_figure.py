"""eigen.png: the exact m = 2 growth rate of the wound ring against lensing strength T."""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d = json.load(open("eigen.json"))
p4 = sorted([(r["T"], r["rate"]) for r in d["m2_even"]] + [(r["T"], r["rate"]) for r in d["edge"] if r["h"] == .4])
p3 = sorted([(r["T"], r["rate"]) for r in d["edge"] if r["h"] == .3] + [(r["T"], r["rate"]) for r in d["fine"]])
astra = [(0, .02438), (.01, .02056), (.02, .01612), (.03, .01029), (.035, .00565)]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
for a, sq in zip(ax, (False, True)):
    f = (lambda r: r * r) if sq else (lambda r: r)
    T, R = np.array(p4).T; a.plot(T, f(R), "o-", color="#2a6fdb", label="exact eigenvalue, h = 0.4")
    T, R = np.array(p3).T; a.plot(T, f(R), "s", color="#3a9a5b", ms=7, mfc="none", label="exact eigenvalue, h = 0.3")
    T, R = np.array(astra).T; a.plot(T, f(R), "^--", color="#e0703a", label="TorusAstra 3D runs (fitted growth)")
    a.axhline(0, color="k", lw=.6); a.set_xlabel("lensing strength T"); a.set_xlim(-.003, .105)
    a.legend(fontsize=8)
ax[0].set(ylabel="growth rate of the two-lobed mode", title="A. The pinching instability switches off at T ≈ 0.032\n(above it every eigenvalue is on the imaginary axis)")
ax[1].set(ylabel="(growth rate)²", xlim=(-.002, .045), title="B. rate² falls linearly to zero: a true crossing\n(a Krein collision), not a slowly growing mode")
plt.tight_layout(); plt.savefig("eigen.png", dpi=110)
