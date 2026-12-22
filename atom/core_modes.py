"""Can the PhiWorld core hold a second note? Floquet search for bound vibrations below the vacuum floor.

Background: SointuAstra's radial core equation (T = 0.1), field f = 1 + y:
    y_tt = lap(y) / (1 + T y^2) - y (1 + y)(2 + y)            vacuum floor: omega^2 = V''(0) = 2
seeded with y = -2 exp(-(r/2.8)^2), i.e. a bubble of the other vacuum f = -1.  It settles into an oscillon.

Perturbation delta = (v(r)/r) Y_lm.  Linearised:
    v_tt = g(y) (v'' - l(l+1) v / r^2) + (g'(y) lap(y) - V''(y)) v,    g = 1/(1+T y^2)
The background is periodic with period P, so perturbations obey Floquet theory: v(t + P) = M v(t).
Eigenvalues of M with |lambda| ~ 1 and a vector held in the core are bound vibrations; box waves leak
into the sponge and come back weaker.  Checks: l = 0 must show lambda = 1 (shift in time),
l = 1 must show lambda = 1 (shift in space).

    python core_modes.py      -> results.json
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import json, sys, time
from multiprocessing import Pool
import numpy as np

T = 0.1
V1 = lambda y: y * (1 + y) * (2 + y)
V2 = lambda y: 3 * y * y + 6 * y + 2
G = lambda y: 1 / (1 + T * y * y)
G1 = lambda y: -2 * T * y / (1 + T * y * y) ** 2


def lap(u, h): return (np.r_[u[1:], 0] + np.r_[0, u[:-1]] - 2 * u) / h ** 2       # u = 0 at r = 0 and r = R


def grow(age, R=150., h=.1, w=2.8, sponge=15.):
    """evolve the seeded bubble to time `age`; return the state and the centre field"""
    dt = h / 4; r = np.arange(1, round(R / h)) * h; keep = 1 - dt * 2 * np.maximum(0, (r - R + sponge) / sponge) ** 2
    u = -2 * r * np.exp(-(r / w) ** 2); prev = u.copy(); n = round(age / dt); c = np.empty(n)
    for i in range(n):
        y = u / r; prev, u = u, u + keep * (u - prev) + dt * dt * (lap(u, h) * G(y) - r * V1(y)); c[i] = y[0]
    return r, u, (u - prev) / dt, c, dt


def maxima(c, dt):
    i = np.flatnonzero((c[1:-1] > c[:-2]) & (c[1:-1] >= c[2:])) + 1; a, b, d = c[i - 1], c[i], c[i + 1]
    return (i + .5 * (a - d) / (a - 2 * b + d)) * dt


def period(age, R=150., h=.1):
    """the background over one period, starting at a maximum of the centre field, on a time step that fits P exactly"""
    r, u, v, c, dt = grow(age, R, h); tm = maxima(c[-round(60 / dt):], dt); P = float(np.diff(tm).mean())
    # step on to the next maximum with a step that divides P
    K = 4 * round(P / dt / 4); dt2 = P / K; keep = 1 - dt2 * 2 * np.maximum(0, (r - R + 15) / 15) ** 2
    prev = u - v * dt2; y0 = []
    for _ in range(4 * K):                                    # find the phase of a maximum
        y = u / r; prev, u = u, u + keep * (u - prev) + dt2 * dt2 * (lap(u, h) * G(y) - r * V1(y)); y0.append(y[0])
    y0 = np.array(y0); j = 3 * K + int(np.argmax(y0[3 * K:]))
    for _ in range(j + 1 - 4 * K + K):                       # advance to that maximum (one extra period of slack)
        y = u / r; prev, u = u, u + keep * (u - prev) + dt2 * dt2 * (lap(u, h) * G(y) - r * V1(y))
    U = [prev.copy(), u.copy()]
    for _ in range(K):
        y = u / r; prev, u = u, u + keep * (u - prev) + dt2 * dt2 * (lap(u, h) * G(y) - r * V1(y)); U.append(u.copy())
    U = np.array(U)                                           # U[0] = step -1, U[1] = step 0 ... U[K+1] = step K
    drift = float(np.abs(U[-1] - U[1]).max() / np.abs(U[1]).max())
    return dict(r=r, U=U, P=P, K=K, dt=dt2, h=h, drift=drift, amp=float(c[-round(60 / dt):].max()), low=float(c[-round(60 / dt):].min()))


def monodromy(B, l, RF, sponge=10.):
    """one-period map of (v_n, v_{n-1}) for angular channel l on r < RF"""
    h, dt, K = B["h"], B["dt"], B["K"]; N = round(RF / h) - 1; r = B["r"][:N]; U = B["U"][:, :N]
    keep = 1 - dt * 2 * np.maximum(0, (r - RF + sponge) / sponge) ** 2; ll = l * (l + 1) / r ** 2
    X0 = np.hstack([np.zeros((N, N)), np.eye(N)]); X1 = np.hstack([np.eye(N), np.zeros((N, N))])   # step -1, step 0
    trace = []
    for n in range(K):
        u = U[n + 1]; y = u / r; uyy = (np.r_[u[1:], B["U"][n + 1, N]] + np.r_[0, u[:-1]] - 2 * u) / h ** 2 / r
        g = G(y)[:, None]; W = (G1(y) * uyy - V2(y) - G(y) * ll)[:, None]
        L = (np.vstack([X1[1:], np.zeros((1, 2 * N))]) + np.vstack([np.zeros((1, 2 * N)), X1[:-1]]) - 2 * X1) / h ** 2
        X0, X1 = X1, X1 + keep[:, None] * (X1 - X0) + dt * dt * (g * L + W * X1)
        trace.append(X1[round(1 / h) - 1])                                                       # r = 1 row, for harmonics
    M = np.vstack([X1, X0]); lam, vec = np.linalg.eig(M); trace = np.array(trace)
    out = []
    for k in np.argsort(-abs(lam))[:40]:
        z = vec[:, k]; d = z[:N]; core = float(np.sum(abs(d[r < 8]) ** 2) / np.sum(abs(d) ** 2))
        nu = float(np.angle(lam[k]) / B["P"]); w0 = 2 * np.pi / B["P"]
        s = trace @ z * np.exp(-1j * nu * dt * np.arange(1, K + 1)); ck = np.fft.fft(s) / K; ks = np.fft.fftfreq(K, 1 / K)
        top = np.argsort(-abs(ck))[:2]; hz = [(round(abs(nu + ks[i] * w0), 4), round(float(abs(ck[i]) / abs(ck).sum()), 3)) for i in top]
        out.append(dict(l=l, abs=round(float(abs(lam[k])), 5), nu=round(nu, 4), core=round(core, 3), freq=hz))
    return out


def frozen(B, l, RF):
    """the quick estimate: replace the vibrating core by its average over one period, solve for omega^2 < 2"""
    h = B["h"]; N = round(RF / h) - 1; r = B["r"][:N]; Y = B["U"][1:, :N] / r
    uyy = np.array([(np.r_[u[1:N], u[N]] + np.r_[0, u[:N - 1]] - 2 * u[:N]) / h ** 2 for u in B["U"][1:]]) / r
    g = G(Y).mean(0); W = (G1(Y) * uyy - V2(Y)).mean(0)
    D = (np.eye(N, k=1) + np.eye(N, k=-1) - 2 * np.eye(N)) / h ** 2
    A = -(g[:, None] * D) + np.diag(g * l * (l + 1) / r ** 2 - W)
    w2, vec = np.linalg.eig(A); i = np.argsort(w2.real)[:4]
    return [dict(omega2=round(float(w2[k].real), 4), core=round(float(np.sum(abs(vec[r < 8, k]) ** 2) / np.sum(abs(vec[:, k]) ** 2)), 3)) for k in i], \
        dict(r=r[:120].round(2).tolist(), V2avg=(-W)[:120].round(4).tolist())


def kind(m, l):
    top = m["freq"][0][0]
    if top > 5: return "grid"
    if m["core"] < .5 or m["abs"] < .95: return "box"
    if abs(m["nu"]) < .05 and l in (0, 1): return "zero"
    return "bound" if min(f for f, _ in m["freq"]) < 2 ** .5 else "other"


def job(a):
    age, l, RF, h = a; B = period(age, h=h); res = monodromy(B, l, RF); fz, prof = frozen(B, l, RF)
    for m in res: m["kind"] = kind(m, l)
    return dict(age=age, l=l, RF=RF, h=h, P=B["P"], omega=2 * np.pi / B["P"], drift=B["drift"], amp=B["amp"], low=B["low"], modes=res, frozen=fz, profile=prof)


if __name__ == "__main__":
    t = time.time()
    jobs = [(400, l, 40, .05) for l in range(5)] + [(400, l, 40, .1) for l in range(5)] + [(400, l, 60, .1) for l in range(3)] + [(250, l, 40, .1) for l in range(3)]
    with Pool(3) as p: R = p.map(job, jobs, chunksize=1)
    for q in R:
        k = [m["kind"] for m in q["modes"]]
        print(f"age {q['age']} l={q['l']} R={q['RF']} h={q['h']}: omega {q['omega']:.4f} | top 40 multipliers: "
              + ", ".join(f"{n} {k.count(n)}" for n in ("grid", "box", "zero", "bound", "other")))
        for m in q["modes"]:
            if m["kind"] in ("zero", "bound", "other") or m["abs"] > 1.01:
                print(f"     {m['kind']:5s} |lambda| {m['abs']:.4f}  nu {m['nu']:+.4f}  core {m['core']:.2f}  {m['freq']}")
        print("     frozen average, lowest omega^2 (floor 2):", [(f["omega2"], f["core"]) for f in q["frozen"]])
    json.dump(R, open("results.json", "w")); print("sec", round(time.time() - t))
