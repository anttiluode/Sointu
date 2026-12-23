"""Compare where each real-time ring settled with the stationary ring of the charge it kept. Writes results.json."""
import glob, json, numpy as np

st = json.load(open("rings.json"))
def stat_R(n, Q):
    s = sorted((r["Q"], r["Rq"]) for r in st if r["n"] == n); q, R = np.array(s).T
    return float(np.interp(np.log(Q), np.log(q), R))

out = []
for fn in sorted(glob.glob("runs/ax_*.npz")):
    d = np.load(fn); n, Q0, R0 = int(d["n"]), float(d["Q0"]), float(d["R0"]); t, R, Q = d["t"], d["R"], d["Q"]
    last = t > t[-1] - 200
    row = dict(n=n, Q0=Q0, R0=R0, Q_end=float(Q[-1]), R_end=float(R[last].mean()), R_swing=float(R[last].std()),
               R_stationary_at_Q_end=stat_R(n, Q[-1]), shed=float(1 - Q[-1] / Q0))
    out.append(row)
    print(f"n {n} Q0 {Q0:5.0f} R0 {R0:5.2f} | keeps {Q[-1]:6.0f} ({100 * row['shed']:4.1f}% shed) | radius {row['R_end']:5.2f} +- {row['R_swing']:.2f}"
          f" | stationary ring of that charge {row['R_stationary_at_Q_end']:5.2f}")
r3 = []
for fn in sorted(glob.glob("runs/r3_*.npz")):
    d = np.load(fn); c = d["c"]; t = d["t"]; m = int(np.argmax(c[np.searchsorted(t, 250)])) + 1
    first = t[np.argmax(c.max(1) > .1)]
    r3.append(dict(n=int(d["n"]), Q=float(d["Q0"]), w=float(d["w"]), radius=float(d["R"]), first_mode=m, t_lopsided_10pc=float(first),
                   Q_box_end=float(d["Q"][-1])))
    print(f"3D n {int(d['n'])}: first mode to grow m = {m}, 10% lopsided at t = {first:.0f}, charge left in box {d['Q'][-1]:.0f} of {d['Q'][0]:.0f}")
sh = {}
for fn in sorted(glob.glob("runs/sh_*.npz")):
    d = np.load(fn); name = fn.split("sh_")[1][:-4]
    sh[name] = dict(Qin0=float(d["Qin"][0]), Qout0=float(d["Qout"][0]), Qin_end=float(d["Qin"][-1]), Qout_end=float(d["Qout"][-1]),
                    lopsided_end=float(np.max(np.r_[d["cin"][-1], d["cout"][-1]])))
    print(name, sh[name])
json.dump(dict(axisymmetric=out, full3d=r3, nested=sh), open("results.json", "w"), indent=1)
