"""Spinning Q-balls: the complex PhiWorld field wound n times round the z axis.

    phi = f(rho, z) e^{i (w t + n theta)}        (theta = angle round the z axis)
    phi_tt = lap(phi) - (1 - 1.2|phi|^2 + 0.35|phi|^4) phi

For n >= 1 the field must vanish on the axis, so the lump is a ring: a torus with a vortex line through its hole.
At fixed charge Q the rotation speed is not free (w = Q / N, N = int f^2), so the energy is a plain function of f:

    E[f] = Q^2 / (2N) + 1/2 int ( |grad f|^2 + n^2 f^2 / rho^2 + U(f^2) ),   U(I) = I - 0.6 I^2 + 0.35 I^3 / 3

Its minimum over f is the ring this charge and winding settle into. The radius is not put in anywhere:
the tension of the ring wants it small, the winding (n^2/rho^2) and the charge (Q^2/2N) want it big.
Grid: rho = (j + 1/2) h (cell centres, nothing needed on the axis), z symmetric; the same discrete Laplacian as evolve.py.
The angular momentum about z is exactly J = n Q for every field of this form: spin comes in units of the charge.
"""
import numpy as np
from scipy.optimize import minimize

U = lambda I: I - .6 * I ** 2 + .35 * I ** 3 / 3
dU = lambda I: 1 - 1.2 * I + .35 * I * I


def grid(h=.3, RHO=24.0, Z=14.0):
    rho = (np.arange(round(RHO / h)) + .5) * h; z = (np.arange(-round(Z / h), round(Z / h) + 1)) * h
    return rho, z


def energy(f, rho, h, Q, n):
    """discrete E and dE/df (f is (len(rho), len(z)), zero beyond the edges)"""
    vol = 2 * np.pi * rho[:, None] * h * h
    wr = 2 * np.pi * (rho[:-1] + h / 2)[:, None]                          # radial faces (area x h / h^2 = 2 pi rho_face)
    dr = f[1:] - f[:-1]; dz = f[:, 1:] - f[:, :-1]
    N = (f * f * vol).sum(); I = f * f
    Eg = .5 * (wr * dr * dr).sum() + .5 * (2 * np.pi * rho[:, None] * dz * dz).sum()     # plus the walls (f = 0 outside):
    Eg += .5 * (2 * np.pi * rho[:, None] * (f[:, :1] ** 2)).sum() + .5 * (2 * np.pi * rho[:, None] * (f[:, -1:] ** 2)).sum()
    Eg += .5 * (2 * np.pi * (rho[-1] + h / 2) * f[-1] ** 2).sum()
    Ep = .5 * ((n * n / rho[:, None] ** 2 * I + U(I)) * vol).sum()
    E = Q * Q / (2 * N) + Eg + Ep
    g = np.zeros_like(f)
    g[1:] += wr * dr; g[:-1] -= wr * dr
    g[:, 1:] += 2 * np.pi * rho[:, None] * dz; g[:, :-1] -= 2 * np.pi * rho[:, None] * dz
    g[:, :1] += 2 * np.pi * rho[:, None] * f[:, :1]; g[:, -1:] += 2 * np.pi * rho[:, None] * f[:, -1:]
    g[-1] += 2 * np.pi * (rho[-1] + h / 2) * f[-1]
    g += (n * n / rho[:, None] ** 2 + dU(I)) * f * vol
    g -= Q * Q / N ** 2 * f * vol
    return E, g


def ring(Q, n, R0=6.0, w0=2.0, h=.3, RHO=24.0, Z=14.0, A=1.5, f=None):
    """minimise E at fixed Q, starting from a Gaussian ring at R0 (or from f); returns a dict"""
    rho, z = grid(h, RHO, Z)
    if f is None:
        f = A * np.exp(-((rho[:, None] - R0) ** 2 + z ** 2) / w0 ** 2) * (rho[:, None] / R0) ** n
    s = minimize(lambda x: energy(x.reshape(f.shape), rho, h, Q, n), f.ravel(), jac=True, method="L-BFGS-B",
                 options=dict(maxiter=40000, maxcor=30, ftol=1e-15, gtol=1e-9))
    f = np.abs(s.x.reshape(f.shape)); vol = 2 * np.pi * rho[:, None] * h * h; N = (f * f * vol).sum()
    I = f * f; mz = f.max(1)
    return dict(rho=rho, z=z, h=h, f=f, Q=Q, n=n, w=Q / N, E=float(s.fun), EQ=float(s.fun) / Q, fmax=float(f.max()),
                R=float(rho[np.argmax(mz)]),                                         # radius of the ridge
                Rq=float((rho[:, None] * I * vol).sum() / (I * vol).sum()),           # charge-weighted radius
                width=float(np.sqrt(((rho[:, None] - rho[np.argmax(mz)]) ** 2 * I * vol).sum() / (I * vol).sum())),
                ok=bool(s.success), it=s.nit)


if __name__ == "__main__":
    import sys, json
    b = ring(147.1, 0, R0=.5)
    print(f"check n=0 Q=147.1: w {b['w']:.4f} (shooting gave 0.800)  E/Q {b['EQ']:.4f} (0.937)")
    out = []
    print(" n     Q      w     E/Q    ridge R  width  fmax   (start R0 -> same answer?)")
    for n in (1, 2, 3):
        for Q in (150, 250, 400, 700):
            rs = [ring(Q, n, R0=R0) for R0 in (3, 6, 10)]
            for r in rs:
                print(f"{n}  {Q:5d}  {r['w']:.4f}  {r['EQ']:.4f}  {r['R']:6.2f}  {r['width']:.2f}  {r['fmax']:.3f}  it {r['it']} ok {r['ok']}", flush=True)
            best = min(rs, key=lambda r: r["E"])
            out.append({k: best[k] for k in ("n", "Q", "w", "EQ", "R", "Rq", "width", "fmax")} | {"spread_R": float(np.ptp([r["R"] for r in rs]))})
    json.dump(out, open("rings.json", "w"), indent=1)
