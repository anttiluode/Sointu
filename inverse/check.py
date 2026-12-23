import numpy as np
from targets import Nbar
from scipy.special import expit
F = np.load("fits.npz"); x, Vs = F["x"], F["Vs"]; H = x[1] - x[0]; T = np.load("targets.npz")
Vg = np.linspace(25, 330, 3051); taus = np.linspace(.2, 3.4, 3201); win = np.hanning(len(Vg))
def spec(d):
    d = d - np.polyval(np.polyfit(Vg, d, 2), Vg); return np.abs(np.exp(1j * np.outer(taus, Vg)) @ (d * win)) ** 2
def stair(t): return (Vg[:, None] > t[None, :]).sum(1) - Nbar(Vg)       # counting-function ripple
def abel(t):
    """semiclassical width from the notes alone: 2 * integral (dN - dNbar)/sqrt(V - E), done by parts on the ripple"""
    E = np.linspace(10, 330, 64001); dE = E[1] - E[0]; n = (E[:, None] > t[None, :]).sum(1) - Nbar(E); n = n - n.mean() * 0
    out = []
    for v in Vg:
        m = E < v - 1e-3; k = 1 / np.sqrt(v - E[m]); out.append(np.sum(np.diff(n[m], prepend=n[m][0]) * k))
    return 2 * np.array(out)
width = lambda V: 2 * H * (V[None, :] < Vg[:, None]).sum(1)
for name in ("zeros", "gue"):
    st = spec(stair(T[name])); top = st.max()
    near = lambda s, q: float(s[abs(taus - np.log(q)) < .02].max() / s.max())
    print(f"{name} staircase:  " + " ".join(f"{q}:{near(st, q):.2f}" for q in (2, 3, 4, 5, 7, 6, 10, 12)), f"  median {np.median(st) / top:.3f}")
    a = abel(T[name]); w = width(F[name]) - width(Vs)
    a2 = a - np.polyval(np.polyfit(Vg, a, 2), Vg); w2 = w - np.polyval(np.polyfit(Vg, w, 2), Vg)
    print(f"{name}: medium width wobble vs width predicted from the notes (semiclassical): correlation {np.corrcoef(a2, w2)[0, 1]:.3f}, rms {w2.std():.3f} vs {a2.std():.3f}")
    sa = spec(a); print(f"{name} predicted width: " + " ".join(f"{q}:{near(sa, q):.2f}" for q in (2, 3, 4, 5, 7, 6, 10, 12)))
