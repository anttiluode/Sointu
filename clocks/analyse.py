"""distance, relative phase and beats of each pair over time -> results.json"""
import json, glob, os
import numpy as np
from scipy.signal import hilbert


def track(f):
    q = np.load(f); z, L, dt = q["z"], q["line"].astype(float), float(q["dt"]); t = np.arange(len(L)) * dt
    w = round(5 / dt); sm = lambda x: np.convolve(x, np.ones(w) / w, "same")
    E = np.sqrt(np.apply_along_axis(lambda c: sm(c * c), 0, L)); lt, rt = z < 0, z > 0
    xl = (E[:, lt] ** 4 @ z[lt]) / (E[:, lt] ** 4).sum(1); xr = (E[:, rt] ** 4 @ z[rt]) / (E[:, rt] ** 4).sum(1)
    I = np.arange(len(t)); cl = L[I, [np.argmin(abs(z - x)) for x in xl]]; cr = L[I, [np.argmin(abs(z - x)) for x in xr]]
    ph = lambda c: np.unwrap(np.angle(hilbert(c - sm(c))))
    pl, pr = ph(cl), ph(cr); one = E[:, abs(z) < 1].max(1) > .6 * E.max(1)      # a single core sitting in the middle
    alive = (E[:, lt].max(1) > .3) & (E[:, rt].max(1) > .3) & ~one
    return dict(t=t, d=xr - xl, dphi=(sm(pr - pl)) / (2 * np.pi), wl=sm(np.gradient(pl, dt)), wr=sm(np.gradient(pr, dt)), alive=alive, w0=(float(q["wL"]), float(q["wR"])), d0=float(q["d0"]))


if __name__ == "__main__":
    out = {}
    for f in sorted(glob.glob("runs/*.npz")):
        n = os.path.basename(f)[:-4]; R = track(f); t, d, a = R["t"], R["d"], R["alive"]
        gone = t[np.argmax(~a & (t > 5))] if (~a & (t > 5)).any() else None
        ok = a & (t > 5) & (t < t[-1] - 5); idx = [np.argmin(abs(t - s)) for s in range(10, int(t[-1]), 40 if t[-1] < 400 else 60)]
        rot = (R["dphi"][ok][-1] - R["dphi"][ok][0]) if ok.any() else np.nan
        print(f"\n{n}: beats {R['w0'][0]:.4f}/{R['w0'][1]:.4f}  (mismatch {R['w0'][1]-R['w0'][0]:+.4f})  " +
              (f"two cores until t={gone:.0f}" if gone else "two cores throughout") + f"   relative phase turned {rot:+.2f} turns")
        print("   t     " + "".join(f"{t[i]:7.0f}" for i in idx))
        print("   d     " + "".join(f"{d[i]:7.2f}" if a[i] else "      -" for i in idx))
        print("   dphi  " + "".join(f"{R['dphi'][i]:+7.2f}" if a[i] else "      -" for i in idx))
        print("   w R-L " + "".join(f"{R['wr'][i]-R['wl'][i]:+7.3f}" if a[i] else "      -" for i in idx))
        out[n] = dict(mismatch=R["w0"][1] - R["w0"][0], d0=R["d0"], merged_at=gone, turns=float(rot),
                      t=t[::10].round(2).tolist(), d=np.where(a, d, np.nan)[::10].round(3).tolist(), dphi=np.where(a, R["dphi"], np.nan)[::10].round(4).tolist())
    json.dump(out, open("results.json", "w"))
