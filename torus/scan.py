"""The map of spinning rings: for each winding n, follow the bound ring from large charge down until it lets go
(warm start from the previous charge). Also n = 0 (the plain Q-ball) for comparison. Writes rings.json."""
import json, numpy as np
from profile import ring

out = []
for n in (0, 1, 2, 3):
    f = None
    for Q in (6000, 4000, 3000, 2200, 1600, 1200, 900, 700, 550, 450, 380, 320, 270, 230, 200, 170, 150, 130):
        r = ring(Q, n, R0=6 + 2 * n if n else .5, f=f, RHO=30, Z=16) if f is None else ring(Q, n, f=f, RHO=30, Z=16)
        bound = r["w"] < 1 and r["fmax"] > .5
        print(f"n {n}  Q {Q:5d}  w {r['w']:.4f}  E/Q {r['EQ']:.4f}  ridge R {r['R']:6.2f}  Rq {r['Rq']:6.2f}  width {r['width']:.2f}  fmax {r['fmax']:.3f}  {'bound' if bound else 'NOT bound'}", flush=True)
        if not bound: break
        out.append({k: r[k] for k in ("n", "Q", "w", "EQ", "R", "Rq", "width", "fmax")}); f = r["f"]
json.dump(out, open("rings.json", "w"), indent=1)
