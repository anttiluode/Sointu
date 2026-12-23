"""Exact Q-balls of the complex PhiWorld potential (complexphiworld2.py, 'Q-ball' preset), in 3D.

    phi_tt = lap(phi) - (1 - 1.2|phi|^2 + 0.35|phi|^4) phi,   phi = f(r) e^{i w t}
    f'' + 2 f'/r = (1 - 1.2 f^2 + 0.35 f^4 - w^2) f
Vacuum mass 1. U(I) = I - 0.6 I^2 + 0.35 I^3 / 3, so U/I has minimum 0.229 at I = 2.57: Q-balls exist for 0.478 < w < 1.
Shooting on f(0) by bisection: too high crosses zero, too low turns back up.
"""
import numpy as np
from scipy.integrate import solve_ivp

U = lambda I: I - .6 * I ** 2 + .35 * I ** 3 / 3


def shoot(f0, w, R=40.0):
    rhs = lambda r, y: [y[1], (1 - 1.2 * y[0] ** 2 + .35 * y[0] ** 4 - w * w) * y[0] - 2 * y[1] / r]
    cross = lambda r, y: y[0]; cross.terminal = True
    turn = lambda r, y: y[1]; turn.terminal = True; turn.direction = 1
    s = solve_ivp(rhs, (1e-6, R), [f0, 0], events=(cross, turn), rtol=1e-11, atol=1e-13, max_step=.05, dense_output=True)
    return s, (1 if len(s.t_events[0]) else -1 if len(s.t_events[1]) else 0)


def qball(w, h=.05, R=40.0):
    """profile on r = 0, h, 2h, ... with tail fitted as A e^{-k r}/r past the last reliable point; returns r, f, charge Q, energy E"""
    I1, I2 = np.sort(np.roots([.35, -1.2, 1 - w * w]).real)              # f'' < 0 at the centre only for I1 < f0^2 < I2
    lo, hi = np.sqrt(I1) + 1e-9, np.sqrt(I2) - 1e-12
    for _ in range(200):
        mid = (lo + hi) / 2; s, k = shoot(mid, w, R)
        if k > 0: hi = mid
        elif k < 0: lo = mid
        else: break
        if hi - lo < 1e-14: break
    s, _ = shoot(lo, w, R); rend = s.t[-1] * .9; r = np.arange(0, R, h); f = np.zeros_like(r)
    m = (r > 1e-6) & (r < rend); f[m] = s.sol(r[m])[0]; f[0] = lo
    kap = np.sqrt(1 - w * w); A = s.sol(rend)[0] * rend * np.exp(kap * rend); f[r >= rend] = A * np.exp(-kap * r[r >= rend]) / r[r >= rend]
    fp = np.gradient(f, h); vol = 4 * np.pi * r * r * h
    Q = float(np.sum(w * f * f * vol)); E = float(np.sum((.5 * w * w * f * f + .5 * fp * fp + .5 * U(f * f)) * vol))
    return r, f, Q, E


if __name__ == "__main__":
    print(" w     f(0)   radius(f=f0/2)   Q        E      E/Q   (stable against breaking into free quanta if E/Q < 1)")
    for w in (.6, .7, .75, .8, .85, .9, .95):
        r, f, Q, E = qball(w); print(f"{w:.2f}  {f[0]:.4f}  {r[np.argmax(f < f[0] / 2)]:6.2f}       {Q:9.2f} {E:9.2f}  {E / Q:.3f}")
