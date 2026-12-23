"""Grid refinement of the m = 2 rate in the full box (rho < 16, |z| < 10), sparse shift-invert. Adds 'refine' to eigen.json."""
import json, time, numpy as np
from eigen import Ring, rate_near
d = json.load(open("eigen.json")); d["refine"] = d.get("refine", [])
done = {(e["T"], e["h"]) for e in d["refine"]}
JOBS = [(0, .3), (0, .25), (0, .2), (.03, .3), (.035, .3), (.0375, .3), (.04, .3), (.0425, .3),
        (.03, .2), (.035, .2), (.0375, .2), (.04, .2), (.0425, .2)]
for T, h in JOBS:
    if (T, h) in done: continue
    t = time.time(); r = Ring(T, h=h); st = r.stationary(1200)
    lam = rate_near(r, sigma=.008 + .075j, k=6); k = np.argmax(lam.real)
    d["refine"].append(dict(T=T, h=h, w=st["w"], rate=float(max(lam[k].real, 0)), freq=float(abs(lam[k].imag)),
                            near=[[float(l.real), float(l.imag)] for l in lam]))
    json.dump(d, open("eigen.json", "w"), indent=1)
    print(f"T {T} h {h}: w {st['w']:.8f} rate {lam[k].real:+.7f} freq {abs(lam[k].imag):.6f} ({time.time() - t:.0f}s)", flush=True)
