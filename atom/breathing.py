"""Is the l = 0 multiplier of 1.77 a growing instability or the core's slow ageing?

Push the core along that Floquet vector by a tiny amount and run the full nonlinear equation for 8 periods.
Exponential growth (x1.77 per period) means a real instability; growth like n (one more unit per period)
means the push only moved the core along its own family of slightly different oscillons, whose clocks drift apart.
"""
import numpy as np, json, core_modes as c

B = c.period(400); r, U, K, h, dt, P = B["r"], B["U"], B["K"], B["h"], B["dt"], B["P"]
RF = 40; N = round(RF / h) - 1
M = None
# monodromy vectors: rebuild quickly for l = 0
X0 = np.hstack([np.zeros((N, N)), np.eye(N)]); X1 = np.hstack([np.eye(N), np.zeros((N, N))]); rr = r[:N]
keep = 1 - dt * 2 * np.maximum(0, (rr - RF + 10) / 10) ** 2
for n in range(K):
    u = U[n + 1]; y = u[:N] / rr; uyy = c.lap(u, h)[:N] / rr
    L = (np.vstack([X1[1:], np.zeros((1, 2 * N))]) + np.vstack([np.zeros((1, 2 * N)), X1[:-1]]) - 2 * X1) / h ** 2
    X0, X1 = X1, X1 + keep[:, None] * (X1 - X0) + dt * dt * (c.G(y)[:, None] * L + (c.G1(y) * uyy - c.V2(y))[:, None] * X1)
lam, vec = np.linalg.eig(np.vstack([X1, X0])); k = np.argmax(abs(lam)); v = vec[:, k].real
d1, d0 = np.zeros(len(r)), np.zeros(len(r)); d1[:N], d0[:N] = v[:N], v[N:]
print("multiplier", lam[k].real)
R = 150.; keepF = 1 - dt * 2 * np.maximum(0, (r - R + 15) / 15) ** 2; core = r < 8


def run(p, u, periods):
    out = [u.copy()]
    for n in range(periods * K):
        y = u / r; p, u = u, u + keepF * (u - p) + dt * dt * (c.lap(u, h) * c.G(y) - r * c.V1(y))
        if (n + 1) % K == 0: out.append(u.copy())
    return np.array(out)


base = run(U[0], U[1], 8); res = {}
for eps in (1e-6, -1e-6, 1e-5):
    pert = run(U[0] + eps * d0 / abs(d1).max(), U[1] + eps * d1 / abs(d1).max(), 8)
    g = np.abs(pert - base)[:, core].max(1); g = g / g[0]; res[eps] = g.round(2).tolist()
    print(f"push {eps:+.0e}: core difference after n periods / start:", g.round(2))
print("exponential x1.77 would give:", (lam[k].real ** np.arange(9)).round(1))
json.dump(dict(multiplier=float(lam[k].real), growth={str(k): v for k, v in res.items()}), open("breathing.json", "w"))
