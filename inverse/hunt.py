"""Hunt for the primes in the shape of the reconstructed media.

width(V) = 2 x length of {x : V(x) < V}, the size of the region a vibration of height V can fill.
Semiclassically width(V) = Abel transform of the level density, so its wobble around the smooth medium's width
should carry Riemann's lines at tau = r log p for the zeros' medium, and no lines for the random-matrix medium.
The same is checked on four grids of the zeros' fit (robust.npy) to see which lines survive.
"""
import json
import numpy as np

F = np.load("fits.npz"); x, Vs = F["x"], F["Vs"]; H = x[1] - x[0]; R = np.load("robust.npy")
Vg = np.linspace(25, 330, 3051); taus = np.linspace(.2, 3.4, 3201)
width = lambda V: 2 * H * (V[None, :] < Vg[:, None]).sum(1)
win = np.hanning(len(Vg))


def spec(w):
    d = w - width(Vs); d = d - np.polyval(np.polyfit(Vg, d, 2), Vg)
    return d, np.abs(np.exp(1j * np.outer(taus, Vg)) @ (d * win)) ** 2


S, D = {}, {}
for n in ("zeros", "gue", "fence"): D[n], S[n] = spec(width(F[n]))
grids = [spec(width(V))[1] for V in R]
T = np.load("targets.npz")
for n, t in (("zeros", T["zeros"]), ("gue", T["gue"])):          # what the notes themselves say (no medium): Abel transform of the staircase
    k = np.where(Vg[:, None] > t[None, :], 1 / np.sqrt(np.clip(Vg[:, None] - t[None, :], 1e-9, None)), 0).sum(1) * np.pi / np.log(Vg / 2 / np.pi) * 0
top = S["zeros"].max()
at = lambda s, q: float(s[np.argmin(abs(taus - np.log(q)))] / top)
near = lambda s, q: float(s[abs(taus - np.log(q)) < .02].max() / top)
bg = lambda s: float(np.median(s) / top)
print("width wobble, rms:", {n: round(float(D[n].std()), 4) for n in D})
pp = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27]; comp = [6, 10, 12, 14, 15, 18, 20, 21, 22, 24, 26, 28]
for n in ("zeros", "gue", "fence"):
    s = S[n]; print(f"\n{n}: median level {bg(s):.4f}")
    print("  prime powers:", " ".join(f"{q}:{near(s, q):.3f}" for q in pp))
    print("  composites:  ", " ".join(f"{q}:{near(s, q):.3f}" for q in comp))
print("\nzeros, four grids: peak height at log 2, 3, 5, 7 ->", [[round(near(g, q), 3) for q in (2, 3, 5, 7)] for g in grids])
s = S["zeros"]; i = [j for j in range(1, len(s) - 1) if s[j] >= s[j - 1] and s[j] > s[j + 1]]; i.sort(key=lambda j: -s[j]); keep = []
for j in i:
    if all(abs(taus[j] - taus[k]) > .04 for k in keep): keep.append(j)
blind = sorted(float(taus[j]) for j in keep[:10])
print("zeros, 10 tallest lines found blind:", [round(b, 3) for b in blind])
print("nearest log n for each:", [(round(b, 3), min(range(2, 40), key=lambda q: abs(np.log(q) - b))) for b in blind])
json.dump(dict(taus=taus[::2].tolist(), S={n: (S[n][::2] / top).tolist() for n in S}, Vg=Vg[::3].tolist(), D={n: D[n][::3].tolist() for n in D},
               x=x[::10].tolist(), Vs=Vs[::10].tolist(), V={n: F[n][::10].tolist() for n in ("zeros", "gue", "fence")}), open("hunt.json", "w"))
