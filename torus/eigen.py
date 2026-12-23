"""Exact linear stability of the wound ring with self-lensing: the rotating-frame eigenvalues for each angular mode m.

Field energy (TorusAstra's lensed model), q complex, s = |q|^2:
    E = int [ 1/2 g(s) |grad q|^2 + V(s) ],   g = 1/(1 + T s),   V = s/2 - 0.3 s^2 + 0.35 s^3/6,   q_tt = -2 dE/dq*
Write q = e^{i(w t + n theta)} w(rho, z, theta, t). Then
    w_tt + 2 i w w_t - w^2 w = S(w),   S = -2 dE/dw* / volume
The ring is a theta-independent real w = f with S(f) + w^2 f = 0. It is found at fixed charge Q by minimising
Q^2/2N + E (N = sum f^2 vol), as in profile.py, with the lens included in E.

The energy is written once, as a discrete function on a (rho, z, theta) grid: cell-centred rho, Dirichlet walls,
spectral theta, g on each rho/z link at the mean density (as in TorusAstra) and at the cell for the theta part.
S is its exact gradient (torch autograd). The linear operator is the derivative of that same S (central differences,
step 1e-5, error ~1e-10), so the stationary ring and its linearisation are consistent, with g' kept in both.

A perturbation eta = a(rho,z) e^{i m theta} + b(rho,z) e^{-i m theta} (a, b complex) closes for each m. With x
the four real fields and K the matrix of dS on them:
    x_tt = (K + w^2) x - 2 w I x_t   (I = multiplication by i)
The eigenvalues of [[0, 1], [K + w^2, -2 w I]] are the growth rates. Any eigenvalue with Re > 0 is an instability.
z-even and z-odd perturbations separate. Checks: m = 0 has the phase zero mode, and T = 0 must reproduce the m = 2
growth of the full 3D runs (rate about 0.025).
"""
import os, sys, json, time, numpy as np, torch
from scipy.optimize import minimize

torch.set_default_dtype(torch.float64)
NTH = 16


class Ring:
    def __init__(self, T, n=1, h=.4, RHO=16., Z=10.):
        self.T, self.n, self.h = T, n, h
        self.rho = (torch.arange(round(RHO / h)) + .5) * h
        self.z = torch.arange(-round(Z / h), round(Z / h) + 1) * h
        th = torch.arange(NTH) * 2 * np.pi / NTH
        self.th = th; self.dth = 2 * np.pi / NTH
        self.k = torch.fft.fftfreq(NTH, 1 / NTH)                       # integer theta wavenumbers
        R = self.rho[:, None, None]
        self.vol = R * h * h * self.dth                                  # cell volume
        self.wr = (self.rho + h / 2)[:, None, None] * h * h * self.dth / h ** 2   # rho-link weight / h^2
        self.wz = R * h * h * self.dth / h ** 2

    def g(self, s):
        return 1 / (1 + self.T * s)

    def energy(self, w):
        """w: (Nrho, Nz, NTH) complex (or real), zero outside"""
        s = w.real ** 2 + w.imag ** 2 if w.is_complex() else w * w
        pad = lambda u, dim: torch.cat([u, torch.zeros_like(u.narrow(dim, 0, 1))], dim)
        # rho links (outer wall to zero); no link through the axis (cell-centred, weight rho_face = 0 there)
        wp = pad(w, 0); sp = pad(s, 0)
        d = wp[1:] - wp[:-1]; gl = self.g(.5 * (sp[1:] + sp[:-1]))
        E = .5 * (self.wr * gl * (d.real ** 2 + d.imag ** 2 if d.is_complex() else d * d)).sum()
        # z links, walls at both ends
        zp = torch.cat([torch.zeros_like(w[:, :1]), w, torch.zeros_like(w[:, :1])], 1)
        szp = torch.cat([torch.zeros_like(s[:, :1]), s, torch.zeros_like(s[:, :1])], 1)
        d = zp[:, 1:] - zp[:, :-1]; gl = self.g(.5 * (szp[:, 1:] + szp[:, :-1]))
        E = E + .5 * (self.wz * gl * (d.real ** 2 + d.imag ** 2 if d.is_complex() else d * d)).sum()
        # theta: (d_theta + i n) w / rho, spectral
        wc = w if w.is_complex() else w.to(torch.complex128)
        Dt = torch.fft.ifft(1j * (self.k + self.n) * torch.fft.fft(wc, dim=2), dim=2) / self.rho[:, None, None]
        E = E + .5 * (self.vol * self.g(s) * (Dt.real ** 2 + Dt.imag ** 2)).sum()
        E = E + (self.vol * (s / 2 - .3 * s * s + .35 * s ** 3 / 6)).sum()
        return E

    def S(self, w):
        w = w.detach().requires_grad_(True)
        E = self.energy(w); gw, = torch.autograd.grad(E, w)
        return -gw / self.vol                                         # torch: grad = dE/dRe + i dE/dIm = 2 dE/dw*

    def stationary(self, Q, R0=4.5, f0=None):
        Nr, Nz = len(self.rho), len(self.z)
        vol2 = (self.vol[:, :, 0] * NTH)
        if f0 is None:
            Rg, Zg = self.rho[:, None], self.z[None, :]
            f0 = (1.6 * torch.exp(-((Rg - R0) ** 2 + Zg ** 2) / 4) * torch.tanh(Rg / 1.5) ** self.n).numpy()

        def fun(x):
            f = torch.tensor(x.reshape(Nr, Nz), requires_grad=True)
            F = f[:, :, None].expand(Nr, Nz, NTH)
            N = (f * f * vol2).sum(); E = Q * Q / (2 * N) + self.energy(F)
            g, = torch.autograd.grad(E, f)
            return float(E), g.numpy().ravel()
        s = minimize(fun, f0.ravel(), jac=True, method="L-BFGS-B", options=dict(maxiter=50000, maxcor=40, ftol=1e-16, gtol=1e-11))
        f = torch.tensor(np.abs(s.x.reshape(Nr, Nz)))
        N = float((f * f * vol2).sum()); self.f, self.w, self.Q = f, Q / N, Q
        F = f[:, :, None].expand(Nr, Nz, NTH).to(torch.complex128)
        res = (self.S(F) + self.w ** 2 * F).abs().max().item()
        I = f ** 2; Rq = float((self.rho[:, None] * I * vol2).sum() / (I * vol2).sum())
        return dict(w=self.w, E=float(s.fun), R=Rq, fmax=float(f.max()), residual=res, it=s.nit)

    def matrix(self, m, parity=+1, batch=256):
        """K for mode m on the z >= 0 half (z-even if parity = +1, z-odd if -1). Unknowns per point: Re a, Im a, Re b, Im b
        (for m = 0 only a)."""
        Nr, Nz = len(self.rho), len(self.z); K0 = Nz // 2
        zs = list(range(K0, Nz)) if parity > 0 else list(range(K0 + 1, Nz))
        P = Nr * len(zs); comps = 2 if m == 0 else 4; M = P * comps
        F = self.f[:, :, None].expand(Nr, Nz, NTH).to(torch.complex128).contiguous()
        ep, em = torch.exp(1j * m * self.th), torch.exp(-1j * m * self.th)

        eps = 1e-5
        Sfun = lambda w: self.S(w).detach()
        cols = []
        idx = [(j, zs[k]) for j in range(Nr) for k in range(len(zs))]
        for start in range(0, M, batch):
            outs = []
            for col in range(start, min(M, start + batch)):
                p, c = divmod(col, comps); j, kz = idx[p]
                coef = [1, 1j, 1, 1j][c]
                pat = coef * (ep if c < 2 else em)
                v = torch.zeros(Nr, Nz, NTH, dtype=torch.complex128)
                v[j, kz] = pat; mirror = Nz - 1 - kz
                if mirror != kz: v[j, mirror] = parity * pat
                jv = (Sfun(F + eps * v) - Sfun(F - eps * v)) / (2 * eps)
                A = (jv * em).mean(2); B = (jv * ep).mean(2)         # e^{+im theta} and e^{-im theta} parts
                A = A[:, zs].reshape(-1); B = B[:, zs].reshape(-1)
                if m == 0:
                    col_v = torch.stack([A.real, A.imag], 1).reshape(-1)
                else:
                    col_v = torch.stack([A.real, A.imag, B.real, B.imag], 1).reshape(-1)
                outs.append(col_v.detach())
            cols.append(torch.stack(outs, 1))
        return torch.cat(cols, 1).numpy(), comps

    def spectrum(self, m, parity=+1):
        K, comps = self.matrix(m, parity); M = K.shape[0]; w = self.w
        Ii = np.zeros((comps, comps)); Ii[0, 1], Ii[1, 0] = -1, 1
        if comps == 4: Ii[2, 3], Ii[3, 2] = -1, 1
        Im = np.kron(np.eye(M // comps), Ii)
        A = np.block([[np.zeros((M, M)), np.eye(M)], [K + w * w * np.eye(M), -2 * w * Im]])
        return np.linalg.eigvals(A)


if __name__ == "__main__":
    Ts = [float(x) for x in sys.argv[1:]] or [0, .02, .03, .035, .0375, .04, .05, .1]
    out = json.load(open("eigen.json")) if os.path.exists("eigen.json") else []
    for T in Ts:
        t0 = time.time(); r = Ring(T); st = r.stationary(1200)
        row = dict(T=T, **st)
        for m in (0, 1, 2, 3, 4):
            for par in (+1, -1):
                if m == 0 and par < 0: continue
                lam = r.spectrum(m, par); k = np.argmax(lam.real)
                row[f"m{m}{'e' if par > 0 else 'o'}"] = [float(lam[k].real), float(abs(lam[k].imag))]
        out = [o for o in out if o["T"] != T] + [row]
        json.dump(sorted(out, key=lambda o: o["T"]), open("eigen.json", "w"), indent=1)
        print(f"T {T:.4f}  w {st['w']:.4f}  R {st['R']:.2f}  residual {st['residual']:.1e}  ({time.time() - t0:.0f}s)  max Re(lambda): " +
              "  ".join(f"m{k}: {row[k][0]:+.5f}" for k in row if k.startswith("m")), flush=True)


def sparse_K(r, m, parity=+1):
    """Same as Ring.matrix, stored sparse (each column touches only a stencil), for fine grids."""
    import scipy.sparse as sp
    Nr, Nz = len(r.rho), len(r.z); K0 = Nz // 2
    zs = list(range(K0, Nz)) if parity > 0 else list(range(K0 + 1, Nz))
    comps = 4; P = Nr * len(zs); M = P * comps
    F = r.f[:, :, None].expand(Nr, Nz, NTH).to(torch.complex128).contiguous()
    ep, em = torch.exp(1j * m * r.th), torch.exp(-1j * m * r.th); eps = 1e-5
    rows, cols, vals = [], [], []
    idx = [(j, zs[k]) for j in range(Nr) for k in range(len(zs))]
    for col in range(M):
        p, c = divmod(col, comps); j, kz = idx[p]
        pat = [1, 1j, 1, 1j][c] * (ep if c < 2 else em)
        v = torch.zeros(Nr, Nz, NTH, dtype=torch.complex128); v[j, kz] = pat; mir = Nz - 1 - kz
        if mir != kz: v[j, mir] = parity * pat
        jv = (r.S(F + eps * v) - r.S(F - eps * v)) / (2 * eps)
        A = (jv * em).mean(2)[:, zs].reshape(-1); B = (jv * ep).mean(2)[:, zs].reshape(-1)
        cv = torch.stack([A.real, A.imag, B.real, B.imag], 1).reshape(-1).numpy()
        nz = np.nonzero(np.abs(cv) > 1e-9 * np.abs(cv).max())[0]
        rows += list(nz); cols += [col] * len(nz); vals += list(cv[nz])
    return sp.csr_matrix((vals, (rows, cols)), shape=(M, M))


def rate_near(r, m=2, parity=+1, sigma=.024 + .077j, k=6):
    """growth rate of the eigenvalue nearest sigma (shift-invert); returns the eigenvalues found"""
    import scipy.sparse as sp, scipy.sparse.linalg as sla
    K = sparse_K(r, m, parity); M = K.shape[0]; w = r.w
    Ii = sp.kron(sp.eye(M // 4), sp.csr_matrix(np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], float)))
    A = sp.bmat([[None, sp.eye(M)], [K + w * w * sp.eye(M), -2 * w * Ii]]).tocsc()
    return sla.eigs(A.astype(complex), k=k, sigma=sigma, return_eigenvectors=False)
