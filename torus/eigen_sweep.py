"""Run eigen.py's stability analysis: the m = 2 (z-even) rate across T, then every mode at a few T, then a finer grid."""
import json, time, numpy as np
from eigen import Ring

out = {"m2_even": [], "all_modes": [], "fine": []}
def top(lam):
    k = np.argmax(lam.real); return [float(lam[k].real), float(abs(lam[k].imag))]
def save(): json.dump(out, open("eigen.json", "w"), indent=1)

for T in (0, .01, .02, .03, .035, .0375, .04, .045, .05, .1):
    t0 = time.time(); r = Ring(T); st = r.stationary(1200); g = top(r.spectrum(2, +1))
    out["m2_even"].append(dict(T=T, w=st["w"], R=st["R"], residual=st["residual"], rate=g[0], freq=g[1])); save()
    print(f"T {T:.4f}  w {st['w']:.4f}  R {st['R']:.2f}  residual {st['residual']:.1e}  m=2 even: {g[0]:+.5f} +- {g[1]:.4f}i  ({time.time()-t0:.0f}s)", flush=True)
for T in (0, .04, .1):
    r = Ring(T); r.stationary(1200); row = dict(T=T)
    for m, par in ((0, 1), (1, 1), (1, -1), (2, -1), (3, 1), (3, -1), (4, 1), (4, -1)):
        row[f"m{m}{'e' if par > 0 else 'o'}"] = top(r.spectrum(m, par))
    out["all_modes"].append(row); save()
    print(f"T {T}: " + "  ".join(f"{k}: {v[0]:+.5f}" for k, v in row.items() if k != 'T'), flush=True)
for T in (.035, .04):
    r = Ring(T, h=.3, RHO=13.5, Z=7.5); st = r.stationary(1200); g = top(r.spectrum(2, +1))
    out["fine"].append(dict(T=T, h=.3, rate=g[0], freq=g[1], R=st["R"])); save()
    print(f"fine h=0.3  T {T}: m=2 even {g[0]:+.5f} +- {g[1]:.4f}i", flush=True)
