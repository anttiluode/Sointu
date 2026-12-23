"""Distance, beats, relative phase and charge flow for runs/*.npz -> tables and results.json"""
import glob, json, numpy as np


def track(f):
    D = np.load(f); z, line, dt = D["z"], D["line"], float(D["dt"]); a = np.abs(line); t = np.arange(len(line)) * dt
    w4 = a ** 4; L, R = z < 0, z > 0
    zL = (w4[:, L] * z[L]).sum(1) / w4[:, L].sum(1); zR = (w4[:, R] * z[R]).sum(1) / w4[:, R].sum(1)
    pk = lambda row: np.sum((row[1:-1] > row[:-2]) & (row[1:-1] >= row[2:]) & (row[1:-1] > .5 * row.max()))
    two = np.array([pk(row) >= 2 for row in a])
    iL = np.argmin(abs(z[None, :] - zL[:, None]), 1); iR = np.argmin(abs(z[None, :] - zR[:, None]), 1)
    ph = lambda i: np.unwrap(np.angle(line[np.arange(len(t)), i]))
    pL, pR = ph(iL), ph(iR)
    k = max(1, int(round(10 / dt)))
    wL = (pL[k:] - pL[:-k]) / (k * dt); wR = (pR[k:] - pR[:-k]) / (k * dt)
    return dict(t=t, d=zR - zL, two=two, dphi=(pR - pL) / (2 * np.pi), wL=np.r_[wL, [np.nan] * k], wR=np.r_[wR, [np.nan] * k],
                QL=D["QL"], QR=D["QR"], QI=D["QI"], amp=a.max(1), meta=(float(D["wL"]), float(D["wR"]), float(D["th"]), float(D["d0"])))


if __name__ == "__main__":
    out = {}
    for f in sorted(glob.glob("runs/*.npz")):
        R = track(f); t = R["t"]; wl, wr, th, d0 = R["meta"]; n = f[5:-4]
        merged = np.flatnonzero(~R["two"] & (t > 2)); tm = float(t[merged[0]]) if len(merged) else None
        idx = [np.argmin(abs(t - s)) for s in range(5, int(t[-1]) + 1, 35)]
        print(f"\n{n}: w {wl:+.2f}/{wr:+.2f}, offset {th:.2f} half-turns, d0 {d0}:  " + (f"merge at t = {tm:.1f}" if tm else "two balls throughout")
              + f";  charge kept in box {R['QI'][-1] / R['QI'][0]:.4f}")
        row = lambda lab, v, fmt: print(f"   {lab:7s}" + " ".join(fmt.format(v[i]) for i in idx))
        row("t", t, "{:7.0f}"); row("d", np.where(R["two"], R["d"], np.nan), "{:7.2f}"); row("dphi", R["dphi"], "{:+7.2f}")
        row("w L", R["wL"], "{:7.3f}"); row("w R", R["wR"], "{:7.3f}"); row("Q L", R["QL"], "{:7.1f}"); row("Q R", R["QR"], "{:7.1f}")
        out[n] = dict(meta=R["meta"], merge=tm, keep=float(R["QI"][-1] / R["QI"][0]), d_end=float(R["d"][-1]) if R["two"][-1] else None,
                      QL=[float(R["QL"][i]) for i in idx], QR=[float(R["QR"][i]) for i in idx], t=[float(t[i]) for i in idx],
                      d=[float(R["d"][i]) if R["two"][i] else None for i in idx], dphi=[float(R["dphi"][i]) for i in idx])
    json.dump(out, open("results.json", "w"), indent=1)
