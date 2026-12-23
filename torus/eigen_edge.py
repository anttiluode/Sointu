"""Pin the crossing: m = 2 even near T = 0.03-0.035 (h = 0.4), and the grid check at T = 0.03 (h = 0.3)."""
import json, numpy as np
from eigen import Ring
res = json.load(open("eigen.json")); res["edge"] = []
for T, h in ((.031, .4), (.032, .4), (.033, .4), (.034, .4), (.03, .3), (.032, .3)):
    r = Ring(T, h=h, RHO=16 if h == .4 else 13.5, Z=10 if h == .4 else 7.5); st = r.stationary(1200)
    lam = r.spectrum(2, +1); top = np.sort(lam.real)[-3:]
    k = np.argmax(lam.real); res["edge"].append(dict(T=T, h=h, rate=float(lam[k].real), freq=float(abs(lam[k].imag)), top3=[float(x) for x in top]))
    json.dump(res, open("eigen.json", "w"), indent=1)
    print(f"h {h} T {T}: largest Re {lam[k].real:+.6f} (Im {abs(lam[k].imag):.4f}); top three Re {np.round(top, 7)}", flush=True)
