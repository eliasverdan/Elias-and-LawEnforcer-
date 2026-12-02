"""Referee check C1(b)-(e): the fitted one-loop structure constants (w1_fit.npz) against the beta functional computed
directly with the referee's own code at random field points, random couplings and random quartic coefficients.

Only the author's coordinate map phi -> (H_R, H_L, Phi) (fields.Content.tensor) and basis evaluator I_m(phi)
(betacore.Basis.val, the definition of the 37 coordinates c_m) are used. Everything else is the referee's own:
  - su(4), su(2) generators (own construction), gauge action on the tensors, vector mass matrix and tr M_V^4;
  - the per-family Weyl mass matrix and tr (M_F M_F^dag)^2;
  - the Hessian V'' from Richardson-extrapolated differences of gradients, gradients checked against an exact 5-point
    stencil of the basis values (the author's Hessian code is not used);
  - Y2 and C2 per field, gamma_X = Y2_X - 3 C2_X.
Also: orthonormality / decuplet property of the coordinate map, finite-group invariance of the 37 basis elements
under own group elements (and U(1)_X), linear independence, gauge invariance of the Yukawa terms.
"""
import sys, os, math, pickle, json, pathlib, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
W1DIR = pathlib.Path(__file__).resolve().parents[2] / 'w1'
sys.path.insert(0, str(W1DIR))
from scipy.linalg import expm
from fields import Content
import invariants
from betacore import Basis
from fastv2 import FastV2

t0 = time.time()
C = Content()
terms = pickle.load(open(W1DIR / 'basis_37.pkl', 'rb'))
B = Basis(C, terms, invariants.EPS)
fit = np.load(W1DIR / 'w1_fit.npz', allow_pickle=True)
Gm = fit['Gm']; Tm = {(str(k)[0], str(k)[1]): v for k, v in zip(fit['Tkeys'], fit['Tvals'])}
Fm = {tuple(str(k)): v for k, v in zip(fit['Fkeys'], fit['Fvals'])}
deg = fit['deg']; groups = [str(x) for x in fit['groups']]
meta = json.load(open(W1DIR / 'w1_fit_meta.json'))
K = Gm.shape[0]
print('K =', K, 'groups', groups)

# ---------------- own generators ----------------
def gens_su(n):
    out = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 1; out.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -1j; m[k, j] = 1j; out.append(m)
    # Cartan: orthogonal diagonal matrices built by Gram-Schmidt from a different starting set
    diag = [np.diag([1.0 if i == l else (-1.0 if i == l + 1 else 0.0) for i in range(n)]) for l in range(n - 1)]
    ortho = []
    for d in diag:
        v = d.astype(complex)
        for o in ortho:
            v = v - np.trace(o @ v) / np.trace(o @ o) * o
        ortho.append(v)
    out += ortho
    out = [m / np.sqrt(2 * np.trace(m @ m).real) for m in out]     # tr T_a T_b = delta/2
    G = np.array(out)
    assert np.allclose(np.einsum('aij,bji->ab', G, G), 0.5 * np.eye(len(G)))
    return G
T4 = gens_su(4); T2 = gens_su(2)
I2 = np.eye(2); I4 = np.eye(4)
GEN = [('4', T) for T in T4] + [('L', T) for T in T2] + [('R', T) for T in T2]

def fields_of(phi):
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8); P = C.tensor(phi, 'P')
    return HR, HL, P

def deltas(HR, HL, P):
    """infinitesimal variations i T . X for each generator (unit coupling)."""
    out = []
    for kind, T in GEN:
        if kind == '4':
            G = np.kron(T, I2)
            out.append((1j * (G @ HR + HR @ G.T), 1j * (G @ HL + HL @ G.T), np.zeros_like(P)))
        elif kind == 'L':
            G = np.kron(I4, T)
            out.append((np.zeros_like(HR), 1j * (G @ HL + HL @ G.T), 1j * (T @ P)))
        else:
            G = np.kron(I4, T)
            out.append((1j * (G @ HR + HR @ G.T), np.zeros_like(HL), -1j * (P @ T)))
    return out

def MV2(phi, g):
    HR, HL, P = fields_of(phi)
    D = deltas(HR, HL, P)
    gv = np.array([g[k] for k, _ in GEN])
    n = len(GEN); M = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            s = sum(np.vdot(D[a][i], D[b][i]) for i in range(3))
            M[a, b] = M[b, a] = gv[a] * gv[b] * 2 * s.real
    return M

def MF(phi, f, y):
    HR, HL, P = fields_of(phi)
    D = np.kron(I4, P.conj())
    M = np.zeros((16, 16), complex)
    M[:8, :8] = f * HL.conj(); M[8:, 8:] = f * HR
    M[:8, 8:] = y * D; M[8:, :8] = y * D.T
    return M

# ---------------- checks of the coordinate map ----------------
B10 = C.basis['R'].reshape(30, 8, 8)
gram = np.einsum('kij,lij->kl', B10.conj(), B10)
sym = max(np.abs(b - b.T).max() for b in B10)
def swapc(H):
    return H.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)
csym = max(np.abs(b - swapc(b)).max() for b in B10)
print(f'decuplet basis: |Gram - 1| = {np.abs(gram - np.eye(30)).max():.1e}, max |B - B^T| = {sym:.1e}, '
      f'max |B - colour-swap(B)| = {csym:.1e} (Sym^2(C4) x Sym^2(C2) has dim 30)')
rng = np.random.default_rng(2026)
phi = rng.normal(size=C.n)
HR, HL, P = fields_of(phi)
o = C.off
print('isometry: |H_R|^2 - |phi_R|^2/2 =', abs(np.linalg.norm(HR)**2 - phi[o['R']:o['R'] + 60] @ phi[o['R']:o['R'] + 60] / 2),
      '; |Phi|^2 - |phi_P|^2/2 =', abs(np.linalg.norm(P)**2 - phi[o['P']:o['P'] + 8] @ phi[o['P']:o['P'] + 8] / 2))

# ---------------- invariance of the basis under own finite group elements ----------------
def rand_group_element(rng):
    a4 = rng.normal(size=15); aL = rng.normal(size=3); aR = rng.normal(size=3); ax = rng.normal()
    m = expm(1j * np.einsum('a,aij->ij', a4, T4)); qL = expm(1j * np.einsum('a,aij->ij', aL, T2))
    qR = expm(1j * np.einsum('a,aij->ij', aR, T2))
    return m, qL, qR, np.exp(1j * ax)
def act(phi, ge):
    m, qL, qR, ph = ge
    HR, HL, P = fields_of(phi)
    WR = np.kron(m, qR); WL = np.kron(m, qL)
    HR2 = ph * WR @ HR @ WR.T; HL2 = ph * WL @ HL @ WL.T; P2 = qL @ P @ qR.conj().T
    return C.assemble({'R': HR2.reshape(4, 2, 4, 2), 'L': HL2.reshape(4, 2, 4, 2), 'P': P2})
worst = 0.0
for trial in range(3):
    phi = rng.normal(size=C.n)
    ge = rand_group_element(rng)
    v0 = B.val(phi); v1 = B.val(act(phi, ge))
    worst = max(worst, np.abs(v1 - v0).max() / np.abs(v0).max())
print(f'basis invariance under random finite SU(4)xSU(2)xSU(2)xU(1)_X elements (own construction): worst rel. change {worst:.1e}')
# linear independence
P_ = [rng.normal(size=C.n) for _ in range(80)]
Vm = np.array([B.val(p) for p in P_])
sv = np.linalg.svd(Vm / np.linalg.norm(Vm, axis=0), compute_uv=False)
print(f'linear independence: 80 points, singular values of the normalised 80x37 value matrix: max {sv.max():.3f}, min {sv.min():.3e}')
# Yukawa gauge invariance with own generators
worst = 0.0
for trial in range(2):
    phi = rng.normal(size=C.n); ge = rand_group_element(rng)
    m, qL, qR, ph = ge
    UL = np.kron(m, qL); Uc = np.kron(m.conj(), qR.conj())    # psi_L -> UL psi_L, psi^c -> Uc psi^c ; X: psi_L e^{i a/2}, psi^c e^{-i a/2}
    sq = np.sqrt(ph)
    # X: H_R, H_L -> ph H (charge 1), so psi_L -> ph^{1/2} psi_L and psi^c -> ph^{-1/2} psi^c
    U = np.zeros((16, 16), complex); U[:8, :8] = UL * sq; U[8:, 8:] = Uc * sq.conj()
    M0 = MF(phi, 0.7, 0.3); M1 = MF(act(phi, ge), 0.7, 0.3)
    worst = max(worst, np.abs(U.T @ M1 @ U - M0).max())
print(f'Yukawa invariance psi^T M(g.phi) psi with psi -> U psi (own group elements incl. U(1)_X): worst {worst:.1e}')

# ---------------- gauge part ----------------
def engine_gauge(phi, g):
    I = B.val(phi)
    c = sum(1.5 * g[f1]**2 * g[f2]**2 * T for (f1, f2), T in Tm.items())
    return c @ I
worst = 0.0
for trial in range(4):
    phi = rng.normal(size=C.n)
    g = {'4': rng.uniform(0.3, 1.2), 'L': rng.uniform(0.3, 1.2), 'R': rng.uniform(0.3, 1.2)}
    M = MV2(phi, g)
    direct = 1.5 * np.sum(M * M)
    eng = engine_gauge(phi, g)
    worst = max(worst, abs(direct - eng) / abs(direct))
    print(f'  gauge: g = ({g["4"]:.3f},{g["L"]:.3f},{g["R"]:.3f})  3/2 tr M_V^4 own {direct:.12e}  engine {eng:.12e}')
print(f'gauge part: worst relative deviation {worst:.1e}')

# ---------------- fermion part ----------------
def engine_ferm(phi, fam):
    I = B.val(phi)
    tot = 0.0
    for key, F in Fm.items():
        tot += sum(np.prod([cp[s] for s in key]) for cp in fam) * (F @ I)
    return tot
worst = 0.0
for trial in range(4):
    phi = rng.normal(size=C.n)
    fam = [{'f': rng.uniform(-1, 1), 'y': rng.uniform(-1, 1)} for _ in range(3)]
    direct = 0.0
    for cp in fam:
        M = MF(phi, cp['f'], cp['y'])
        A = M @ M.conj().T
        direct += np.trace(A @ A).real
    eng = engine_ferm(phi, fam)
    worst = max(worst, abs(direct - eng) / abs(direct))
    print(f'  fermion: tr(M_F M_F^dag)^2 own {direct:.12e}  engine {eng:.12e}')
print(f'fermion part: worst relative deviation {worst:.1e}')

# ---------------- scalar part ----------------
dense = pickle.load(open(W1DIR / 'w1_dense.pkl', 'rb'))
class W1lite:
    pass
wl = W1lite(); wl.C = C; wl.dense = dense

def grad_fast(fv, X):
    return fv.val_grad(X)[1]

def check_grad(c, phi, fv):
    """FastV2 gradient vs exact 5-point stencil of the basis values (Basis.val) on 6 random coordinates."""
    g = grad_fast(fv, phi[None, :])[0]
    h = 1e-2 * np.linalg.norm(phi) / np.sqrt(C.n)
    worst = 0.0
    for i in rng.choice(C.n, 6, replace=False):
        e = np.zeros(C.n); e[i] = h
        Vp1, Vm1, Vp2, Vm2 = (c @ B.val(phi + s * e) for s in (1, -1, 2, -2))
        d = (8 * (Vp1 - Vm1) - (Vp2 - Vm2)) / (12 * h)
        worst = max(worst, abs(d - g[i]) / (np.abs(g).max()))
    return worst

def hessian(fv, phi):
    """Richardson (h, 2h) central differences of the gradient: exact for a quartic V up to rounding."""
    n = C.n
    h = 1e-3 * np.linalg.norm(phi)
    E = np.eye(n)
    X = np.concatenate([phi + h * E, phi - h * E, phi + 2 * h * E, phi - 2 * h * E])
    G = grad_fast(fv, X)
    D1 = (G[:n] - G[n:2 * n]) / (2 * h); D2 = (G[2 * n:3 * n] - G[3 * n:]) / (4 * h)
    H = (4 * D1 - D2) / 3
    return 0.5 * (H + H.T), np.abs(H - H.T).max()

cN = None
pts = [rng.normal(size=C.n) for _ in range(2 * K + 10)]
Vs = np.array([B.val(p) for p in pts])
cN, *_ = np.linalg.lstsq(Vs, np.array([(p @ p)**2 / 4 for p in pts]), rcond=None)
print('expansion of N = (phi.phi)^2/4 on the basis: residual',
      np.linalg.norm(Vs @ cN - np.array([(p @ p)**2 / 4 for p in pts])) / np.linalg.norm(Vs @ cN))
# exact identity for the O(128)-symmetric quartic: 1/2 tr V''^2 = (n+8)/2 (phi.phi)^2 lambda^2  ->  0.5 Gm(cN,cN) = 2(n+8) cN
lhs = 0.5 * np.einsum('mkl,k,l->m', Gm, cN, cN)
print(f'0.5 Gm(cN,cN) vs 2(n+8) cN = {2 * (C.n + 8)} cN: max |diff| / max|rhs| = {np.abs(lhs - 2 * (C.n + 8) * cN).max() / np.abs(2 * (C.n + 8) * cN).max():.1e}')

worst = 0.0; worstg = 0.0
for trial in range(3):
    c = rng.normal(size=K)
    phi = rng.normal(size=C.n)
    fv = FastV2(wl, c)
    worstg = max(worstg, check_grad(c, phi, fv))
    H, asym = hessian(fv, phi)
    direct = 0.5 * np.sum(H * H)
    eng = 0.5 * np.einsum('mkl,k,l->m', Gm, c, c) @ B.val(phi)
    worst = max(worst, abs(direct - eng) / abs(direct))
    print(f'  scalar: 1/2 tr V\'\'^2 own {direct:.12e}  engine {eng:.12e}  (Hessian asymmetry {asym:.1e})')
print(f'scalar part: worst relative deviation {worst:.1e}; FastV2 gradient vs 5-point stencil of Basis.val: {worstg:.1e}')

# ---------------- anomalous dimensions ----------------
def yuk_deriv(name, s):
    out = []
    sl = range(C.off[name], C.off[name] + 2 * C.nc[name])
    for a in sl:
        e = np.zeros(C.n); e[a] = 1.0
        out.append(MF(e, 1.0, 0.0) if s == 'f' else MF(e, 0.0, 1.0))
    return np.array(out)
myY2 = {}; myC2 = {}
for name in ('R', 'L', 'P'):
    for s in ('f', 'y'):
        Y = yuk_deriv(name, s)
        Y2 = 0.5 * np.real(np.einsum('aij,bij->ab', Y.conj(), Y) + np.einsum('bij,aij->ab', Y.conj(), Y))
        myY2[(name, s)] = (np.diag(Y2).mean(), np.abs(Y2 - np.diag(Y2).mean() * np.eye(len(Y2))).max())
# C2 from own generators: sum_A T_A T_A on each field's representation (complex): use real coordinates
for name in ('R', 'L', 'P'):
    nc = C.nc[name]
    for fac in ('4', 'L', 'R'):
        tot = np.zeros((nc, nc), complex)
        Bm = C.basis[name].reshape(nc, -1)
        for ig, (kind, T) in enumerate(GEN):
            if kind != fac:
                continue
            # action on basis tensors
            cols = []
            for k in range(nc):
                e = np.zeros(C.n); e[C.off[name] + k] = np.sqrt(2)     # z_k = 1
                HR, HL, P = fields_of(e)
                d = deltas(HR, HL, P)[ig]
                X = {'R': d[0], 'L': d[1], 'P': d[2]}[name]
                cols.append(Bm.conj() @ (X.reshape(-1) / 1j))          # T acting in coordinates
            Tc = np.array(cols).T
            tot += Tc @ Tc
        myC2[(name, fac)] = (np.diag(tot).real.mean(), np.abs(tot - np.diag(tot).real.mean() * np.eye(nc)).max())
print('Y2 (own, mean diag / max dev from scalar) vs author:')
for k, v in myY2.items():
    print(f'   {k}: {v[0]:.6f} (dev {v[1]:.1e}); author {meta["Y2"][k[0] + "|" + k[1]]:.6f}')
print('C2 (own) vs author:')
for k, v in myC2.items():
    print(f'   {k}: {v[0]:.6f} (dev {v[1]:.1e}); author {meta["C2"][k[0] + "|" + k[1]]:.6f}')

# ---------------- full functional ----------------
def engine_beta(c, g, fam):
    """re-assembly of 16pi^2 dc/dt from the fitted structure constants (own code)"""
    b = 0.5 * np.einsum('mkl,k,l->m', Gm, c, c)
    for (f1, f2), T in Tm.items():
        b += 1.5 * g[f1]**2 * g[f2]**2 * T
    for key, F in Fm.items():
        b -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
    gam = np.zeros(3)
    for i, gname in enumerate(groups):
        y2 = sum(myY2[(gname, s)][0] * sum(cp[s]**2 for cp in fam) for s in ('f', 'y'))
        c2 = sum(myC2[(gname, f)][0] * g[f]**2 for f in ('4', 'L', 'R'))
        gam[i] = y2 - 3 * c2
    return b + (deg @ gam) * c
worst = 0.0
for trial in range(3):
    c = rng.normal(size=K) * 0.3
    phi = rng.normal(size=C.n)
    g = {'4': rng.uniform(0.4, 1.0), 'L': rng.uniform(0.4, 1.0), 'R': rng.uniform(0.4, 1.0)}
    fam = [{'f': rng.uniform(0, 0.8), 'y': (rng.uniform(0, 0.8) if i == 2 else 0.0)} for i in range(3)]
    fv = FastV2(wl, c)
    H, _ = hessian(fv, phi)
    grad = grad_fast(fv, phi[None, :])[0]
    M = MV2(phi, g)
    ferm = 0.0
    for cp in fam:
        Mf = MF(phi, cp['f'], cp['y']); A = Mf @ Mf.conj().T; ferm += np.trace(A @ A).real
    gamma_term = 0.0
    for name in ('R', 'L', 'P'):
        sl = slice(C.off[name], C.off[name] + 2 * C.nc[name])
        y2 = sum(myY2[(name, s)][0] * sum(cp[s]**2 for cp in fam) for s in ('f', 'y'))
        c2 = sum(myC2[(name, f)][0] * g[f]**2 for f in ('4', 'L', 'R'))
        gamma_term += (y2 - 3 * c2) * (phi[sl] @ grad[sl])
    direct = 0.5 * np.sum(H * H) + 1.5 * np.sum(M * M) - ferm + gamma_term
    eng = engine_beta(c, g, fam) @ B.val(phi)
    worst = max(worst, abs(direct - eng) / abs(direct))
    print(f'  full functional: own {direct:.12e}  engine {eng:.12e}')
print(f'full one-loop functional: worst relative deviation {worst:.1e}')
print(f'done in {time.time() - t0:.0f} s')
