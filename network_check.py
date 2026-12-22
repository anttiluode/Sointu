"""short range, long range and loop lengths of the prime-loop network (needs results/network_levels.json)"""
import json
import numpy as np
from long import variance, lengths, LS
from sointu import ratios
from network import TOTAL
lev = {k: np.array(v) for k, v in json.load(open("results/network_levels.json")).items()}
tz = np.linspace(.3, 3.25, 2951); out = {"L": LS.tolist(), "tau": tz.tolist()}
sm = lambda s, k: np.convolve(s, np.ones(k) / k, "same")
for mix, e in lev.items():
    x = e * TOTAL / np.pi                     # unfolded: exact smooth count of a graph is k L / pi
    r = ratios(e).mean(); v = variance(x, LS)
    s = sm(lengths([e], tz), 15); s = s / s.max()
    out[str(mix)] = dict(r=float(r), var=v.tolist(), len=s.tolist())
    print(f"mix {mix:>4}  r={r:.3f}  var L=1 {v[3]:.2f}  L=3 {v[11]:.2f}  L=10 {v[18]:.2f}  L=30 {v[-1]:.2f}")
json.dump(out, open("results/network.json", "w"))
Z = np.array(json.load(open("results/long.json"))["len_zeta"]); zt = np.array(json.load(open("results/long.json"))["tau_zeta"]); Z = sm(Z, 15); Z = Z / Z.max()
groups = dict(primes=(2, 3, 5, 7, 11, 13, 17, 19, 23), powers=(4, 8, 9, 16, 25), composites=(6, 10, 12, 14, 15, 18, 20, 21, 22, 24), background=(2.5, 3.5, 4.5, 5.5, 6.5, 7.5))
out["groups"] = {}
for name, s, t in (("zeta", Z, zt), ("full junction", np.array(out["1.0"]["len"]), tz), ("even junction", np.array(out["dft"]["len"]), tz)):
    h = lambda q: float(s[np.argmin(abs(t - np.log(q)))]); g = {k: [round(h(q), 3) for q in v] for k, v in groups.items()}; out["groups"][name] = g
    print(f"\n{name}: peak height at log n (tallest = 1)"); [print(f"  {k:10s}", dict(zip(groups[k], v))) for k, v in g.items()]
json.dump(out, open("results/network.json", "w"))
print("density of levels per unit k:", round(TOTAL / np.pi, 2), "| zeta zeros near t=7000 per unit t:", round(np.log(7000 / 2 / np.pi) / 2 / np.pi, 2))
