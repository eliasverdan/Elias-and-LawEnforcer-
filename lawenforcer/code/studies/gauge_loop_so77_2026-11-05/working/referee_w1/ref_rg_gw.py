"""Referee check C2/C4/C5/C6: own running and own Gildener-Weinberg evaluation.

Own pieces: gauge b from group theory; hand-derived one-loop Majorana/Dirac Yukawa betas (checked against the author's
generic yukawa_beta_matrices at random couplings); fixed-step RK4 integrators (up and down); assembly of the quartic
beta from the structure constants of w1_fit.npz (verified independently in ref_beta.py at random points); own D5
point; own scalar spectrum (Hessian by Richardson differences of gradients), own vector mass matrix, own fermion
masses; own GW formula; analytic M_WR = g_R v / sqrt2 (v = real field norm along D5); own multistart sphere
minimisation (scale-invariant objective V(p)/|p|^4, BFGS) for 'D5 flat first' at mu*; own spherical Hessian.
Usage: python ref_rg_gw.py [quick]
"""
import sys, math, json, pickle, pathlib, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
W1DIR = pathlib.Path(__file__).resolve().parents[2] / 'w1'
sys.path.insert(0, str(W1DIR))
from scipy.optimize import minimize, brentq
from fields import Content
import invariants
from betacore import Basis, yukawa_beta_matrices
from fastv2 import FastV2
import ps_model

PI = math.pi; K16 = 16 * PI * PI
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
BAND = (0.6 * MR, 1.7 * MR)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}

C = Content()
terms = pickle.load(open(W1DIR / 'basis_37.pkl', 'rb'))
B = Basis(C, terms, invariants.EPS)
fit = np.load(W1DIR / 'w1_fit.npz', allow_pickle=True)
Gm = fit['Gm']; Tm = {(str(k)[0], str(k)[1]): v for k, v in zip(fit['Tkeys'], fit['Tvals'])}
Fm = {tuple(str(k)): v for k, v in zip(fit['Fkeys'], fit['Fvals'])}
deg = fit['deg']
KB = Gm.shape[0]
dense = pickle.load(open(W1DIR / 'w1_dense.pkl', 'rb'))
class W1lite: pass
wl = W1lite(); wl.C = C; wl.dense = dense
Y2 = {('R', 'f'): 0.5, ('L', 'f'): 0.5, ('P', 'y'): 4.0}            # own values (ref_beta.py)
C2 = {('R', '4'): 4.5, ('R', 'R'): 2.0, ('L', '4'): 4.5, ('L', 'L'): 2.0, ('P', 'L'): 0.75, ('P', 'R'): 0.75}

# ---------- gauge b from group theory (own) ----------
def bcoef():
    # b = 11/3 C2(G) - 2/3 sum_Weyl T(R) - 1/3 sum_complex-scalar T(R)
    T4 = {'1': 0, '4': 0.5, '10': 3.0}; T2 = {'1': 0, '2': 0.5, '3': 2.0}; d4 = {'1': 1, '4': 4, '10': 10}; d2 = {'1': 1, '2': 2, '3': 3}
    weyl = [('4', '2', '1')] * 3 + [('4', '1', '2')] * 3
    cs = [('10', '1', '3'), ('10', '3', '1'), ('1', '2', '2')]
    b = {}
    for a, CG in (('4', 4), ('L', 2), ('R', 2)):
        def S(rep):
            r4, rL, rR = rep
            if a == '4': return T4[r4] * d2[rL] * d2[rR]
            if a == 'L': return T2[rL] * d4[r4] * d2[rR]
            return T2[rR] * d4[r4] * d2[rL]
        b[a] = 11 / 3 * CG - 2 / 3 * sum(S(r) for r in weyl) - 1 / 3 * sum(S(r) for r in cs)
    return b
BG = bcoef()

def beta_up(v):
    g4, gL, gR = v[:3]; f = v[3:6]; y = v[6]
    dg = -np.array([BG['4'] * g4**3, BG['L'] * gL**3, BG['R'] * gR**3])
    sf2 = np.sum(f * f)
    df = np.array([f[i] * (15 / 4 * f[i]**2 + (2 * y * y if i == 2 else 0.0) + 0.5 * sf2 - 45 / 4 * g4**2 - 9 / 2 * gR**2)
                   for i in range(3)])
    dy = y * (6 * y * y + 15 / 4 * f[2]**2 - 45 / 4 * g4**2 - 9 / 4 * (gL**2 + gR**2))
    return np.concatenate([dg, df, [dy]]) / K16

def rk4(fun, y0, t0, t1, n):
    h = (t1 - t0) / n; y = np.array(y0, float); t = t0
    ts = [t]; ys = [y.copy()]
    for _ in range(n):
        k1 = fun(t, y); k2 = fun(t + h / 2, y + h / 2 * k1); k3 = fun(t + h / 2, y + h / 2 * k2); k4 = fun(t + h, y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h; ts.append(t); ys.append(y.copy())
    return np.array(ts), np.array(ys)

class Interp:
    """cubic Hermite interpolation of an RK4 solution (uses the rhs for derivatives)."""
    def __init__(self, ts, ys, fun):
        self.ts = ts; self.ys = ys; self.ds = np.array([fun(t, y) for t, y in zip(ts, ys)])
    def __call__(self, t):
        ts = self.ts
        if ts[0] > ts[-1]:
            i = np.searchsorted(-ts, -t) - 1
        else:
            i = np.searchsorted(ts, t) - 1
        i = min(max(i, 0), len(ts) - 2)
        h = ts[i + 1] - ts[i]; s = (t - ts[i]) / h
        h00 = 2 * s**3 - 3 * s**2 + 1; h10 = s**3 - 2 * s**2 + s; h01 = -2 * s**3 + 3 * s**2; h11 = s**3 - s**2
        return h00 * self.ys[i] + h10 * h * self.ds[i] + h01 * self.ys[i + 1] + h11 * h * self.ds[i + 1]

def unpack(v):
    g = {'4': v[0], 'L': v[1], 'R': v[2]}
    fam = [{'f': v[3 + i], 'y': (v[6] if i == 2 else 0.0)} for i in range(3)]
    return g, fam

def beta_c(c, g, fam):
    b = 0.5 * np.einsum('mkl,k,l->m', Gm, c, c)
    for (f1, f2), T in Tm.items():
        b += 1.5 * g[f1]**2 * g[f2]**2 * T
    for key, F in Fm.items():
        b -= sum(np.prod([cp[s] for s in key]) for cp in fam) * F
    gam = np.zeros(3)
    for i, gname in enumerate(('R', 'L', 'P')):
        y2 = sum(Y2.get((gname, s), 0.0) * sum(cp[s]**2 for cp in fam) for s in ('f', 'y'))
        c2 = sum(C2.get((gname, f), 0.0) * g[f]**2 for f in ('4', 'L', 'R'))
        gam[i] = y2 - 3 * c2
    return (b + (deg @ gam) * c) / K16

# ---------- own D5 point and spectra ----------
e6 = np.zeros(8); e6[6] = 1.0                                       # (colour 3 = lepton, a = 0)
nD5 = C.assemble({'R': np.outer(e6, e6).reshape(4, 2, 4, 2).astype(complex)}); nD5 /= np.linalg.norm(nD5)
ID5 = B.val(nD5)

def gens_su(n):
    out = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 1; out.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -1j; m[k, j] = 1j; out.append(m)
    diag = [np.diag([1.0 if i == l else (-1.0 if i == l + 1 else 0.0) for i in range(n)]) for l in range(n - 1)]
    ortho = []
    for d in diag:
        v = d.astype(complex)
        for o in ortho:
            v = v - np.trace(o @ v) / np.trace(o @ o) * o
        ortho.append(v)
    out += ortho
    return np.array([m / np.sqrt(2 * np.trace(m @ m).real) for m in out])
T4g = gens_su(4); T2g = gens_su(2)
GEN = [('4', T) for T in T4g] + [('L', T) for T in T2g] + [('R', T) for T in T2g]
I2 = np.eye(2); I4 = np.eye(4)
def MV2(phi, g):
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8); P = C.tensor(phi, 'P')
    D = []
    for kind, T in GEN:
        if kind == '4':
            G = np.kron(T, I2); D.append((1j * (G @ HR + HR @ G.T), 1j * (G @ HL + HL @ G.T), 0 * P))
        elif kind == 'L':
            G = np.kron(I4, T); D.append((0 * HR, 1j * (G @ HL + HL @ G.T), 1j * T @ P))
        else:
            G = np.kron(I4, T); D.append((1j * (G @ HR + HR @ G.T), 0 * HL, -1j * P @ T))
    gv = np.array([g[k] for k, _ in GEN]); n = len(GEN); M = np.zeros((n, n))
    for a in range(n):
        for b2 in range(a, n):
            s = sum(np.vdot(D[a][i], D[b2][i]) for i in range(3))
            M[a, b2] = M[b2, a] = gv[a] * gv[b2] * 2 * s.real
    return M
def MF(phi, f, y):
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8); P = C.tensor(phi, 'P')
    D = np.kron(I4, P.conj()); M = np.zeros((16, 16), complex)
    M[:8, :8] = f * HL.conj(); M[8:, 8:] = f * HR; M[:8, 8:] = y * D; M[8:, :8] = y * D.T
    return M
def hessian(c, phi):
    fv = FastV2(wl, c); n = C.n; h = 1e-3 * np.linalg.norm(phi); E = np.eye(n)
    X = np.concatenate([phi + h * E, phi - h * E, phi + 2 * h * E, phi - 2 * h * E])
    G = fv.val_grad(X)[1]
    D1 = (G[:n] - G[n:2 * n]) / (2 * h); D2 = (G[2 * n:3 * n] - G[3 * n:]) / (4 * h)
    H = (4 * D1 - D2) / 3
    return 0.5 * (H + H.T)

def AB(c, g, fam):
    ms = np.linalg.eigvalsh(hessian(c, nD5))
    mv = np.linalg.eigvalsh(MV2(nD5, g))
    mf = np.concatenate([np.linalg.svd(MF(nD5, cp['f'], cp['y']), compute_uv=False)**2 for cp in fam])
    A = Bc = 0.0; parts = {}
    for name, m2, mult, cst in (('S', ms, 1, 1.5), ('V', mv, 3, 5 / 6), ('F', mf, -2, 1.5)):
        m2 = m2[np.abs(m2) > 1e-13]
        b_ = mult * np.sum(m2**2); a_ = mult * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
        parts[name] = (a_ / (64 * PI**2), b_ / (64 * PI**2)); A += a_; Bc += b_
    return A / (64 * PI**2), Bc / (64 * PI**2), parts, float(ms.min())

def run(fm, pat, Lb, lN, nup=6000, ndown_per_efold=400):
    mult = PATS[pat]
    v0 = np.array([G0['4'], G0['L'], G0['R'], fm * mult[0], fm * mult[1], fm * mult[2], Y3])
    tR, tb = math.log(MR), math.log(Lb)
    f_up = lambda t, v: beta_up(v)
    ts, ys = rk4(f_up, v0, tR, math.log(2.435e18), nup)
    up = Interp(ts, ys, f_up)
    def f_dn(t, c):
        g, fam = unpack(up(t)); return beta_c(c, g, fam)
    nd = max(200, int(ndown_per_efold * (tb - tR)))
    td, cd = rk4(f_dn, lN * cN, tb, tR, nd)
    dn = Interp(td, cd, f_dn)
    lam = cd @ ID5
    k = np.where(lam <= 0)[0]
    res = dict(fmax=fm, pattern=pat, Lb=Lb, lambdaN=lN, VD5_mR=float(lam[-1]))
    if not len(k):
        return res, up, dn, None
    k = k[0]
    tstar = td[0] if k == 0 else brentq(lambda t: dn(t) @ ID5, td[k], td[k - 1], xtol=1e-13)
    cs = dn(tstar); g, fam = unpack(up(tstar))
    A, Bc, parts, msmin = AB(cs, g, fam)
    expo = -A / (2 * Bc) - 0.25
    v = math.exp(tstar + expo)
    M = MV2(v * nD5, g)
    res.update(mustar=math.exp(tstar), A=A, B=Bc, exponent=expo, v=v, MWR_analytic=g['R'] * v / math.sqrt(2),
               MWR_M2_18=math.sqrt(M[18, 18]), M2_18_offdiag=float(np.abs(np.delete(M[18], 18)).max()),
               scalar_min=msmin, parts=parts, gR_mustar=g['R'], lam_mR=float(lam[-1]))
    return res, up, dn, (tstar, cs, g, fam)

rng = np.random.default_rng(99)
PTS = [rng.normal(size=C.n) for _ in range(2 * KB + 10)]
cN = np.linalg.lstsq(np.array([B.val(p) for p in PTS]), np.array([(p @ p)**2 / 4 for p in PTS]), rcond=None)[0]

def sphere_min_own(c, nstart=60, seed=0):
    """minimise the degree-0 function F(p) = V(p)/|p|^4 by BFGS from random + special starts."""
    fv = FastV2(wl, c)
    def F(p):
        v, gr = fv.val_grad(p[None, :]); v = v[0]; gr = gr[0]; r2 = p @ p
        return v / r2**2, gr / r2**2 - 4 * v * p / r2**3
    r = np.random.default_rng(seed)
    starts = [nD5 + 0.3 * r.normal(size=C.n) / math.sqrt(C.n) for _ in range(5)] + [r.normal(size=C.n) for _ in range(nstart)]
    # a few structured starts: Delta_L-D5, Phi directions, S-invertible, sum
    e = lambda i, a: np.eye(8)[2 * i + a]
    Sinv = np.kron(np.outer(np.eye(4)[3], np.eye(4)[3]), np.eye(2))
    starts += [C.assemble({'L': np.outer(e(3, 0), e(3, 0)).reshape(4, 2, 4, 2).astype(complex)}),
               C.assemble({'R': Sinv.reshape(4, 2, 4, 2).astype(complex)}),
               C.assemble({'P': np.eye(2, dtype=complex)}),
               C.assemble({'R': np.eye(8).reshape(4, 2, 4, 2).astype(complex)})]
    best = []
    for s in starts:
        res = minimize(F, s / np.linalg.norm(s), jac=True, method='BFGS', options=dict(gtol=1e-11, maxiter=5000))
        q = res.x / np.linalg.norm(res.x)
        best.append((float(fv.val_grad(q[None, :])[0][0]), q))
    best.sort(key=lambda z: z[0])
    return best

def sph_hess_min(c, n=nD5):
    H = hessian(c, n); fv = FastV2(wl, c); gr = fv.val_grad(n[None, :])[1][0]
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (H - (gr @ n) * np.eye(C.n)) @ P
    ev = np.linalg.eigvalsh(Hs)
    return ev

def orbit(phi):
    HR = C.tensor(phi, 'R').reshape(8, 8); HL = C.tensor(phi, 'L').reshape(8, 8); P = C.tensor(phi, 'P')
    nR, nL, nP = np.linalg.norm(HR), np.linalg.norm(HL), np.linalg.norm(P)
    big = HR if nR >= nL else HL
    tk = np.linalg.svd(big, compute_uv=False)
    rank = int((tk > 1e-4 * tk.max()).sum())
    U = np.array([np.concatenate([d.reshape(-1) for d in x]) for x in
                  [(1j * (np.kron(T, I2) @ HR + HR @ np.kron(T, I2).T), 1j * (np.kron(T, I2) @ HL + HL @ np.kron(T, I2).T), 0 * P.reshape(-1)) for T in T4g] +
                  [(0 * HR, 1j * (np.kron(I4, T) @ HL + HL @ np.kron(I4, T).T), (1j * T @ P)) for T in T2g] +
                  [(1j * (np.kron(I4, T) @ HR + HR @ np.kron(I4, T).T), 0 * HL, (-1j * P @ T)) for T in T2g]])
    Ur = np.concatenate([U.real, U.imag], axis=1)
    s = np.linalg.svd(Ur, compute_uv=False)
    stab = int((s < 1e-6 * s.max()).sum())
    return dict(nR=nR, nL=nL, nP=nP, rank=rank, stab=stab)

if __name__ == '__main__':
    t0 = time.time()
    quick = 'quick' in sys.argv
    print('own b:', BG)
    # Yukawa beta check against the author's generic engine
    Mmod = ps_model.build()
    Ya = {}
    for s in Mmod.ys:
        Ya[s] = np.array([Mmod.ys[s](e) for e in np.eye(C.n)])
    worst = 0.0
    for trial in range(3):
        g = {'4': rng.uniform(0.4, 1), 'L': rng.uniform(0.4, 1), 'R': rng.uniform(0.4, 1)}
        f = rng.uniform(0, 1, 3); y = rng.uniform(0, 1)
        fam = [{'f': f[i], 'y': (y if i == 2 else 0.0)} for i in range(3)]
        by, res = yukawa_beta_matrices(Ya, fam, ps_model.fermion_C2(Mmod, g))
        mine = beta_up(np.array([g['4'], g['L'], g['R'], *f, y])) * K16
        theirs = np.array([by[0]['f'], by[1]['f'], by[2]['f'], by[2]['y']])
        worst = max(worst, np.abs(mine[3:] - theirs).max() / np.abs(theirs).max())
        print('  Yukawa betas (16pi^2 beta): own', np.round(mine[3:], 10), ' author', np.round(theirs, 10), f' proj res {res:.1e}')
    print(f'Yukawa beta: worst rel. deviation own hand formula vs author generic engine: {worst:.1e}')
    out = {}
    cases = [(0.5681, 'S', 1e16, 1.0), (0.5681, 'H', 1e16, 1.0), (0.5681, 'D', 1e16, 1.0), (1e-5, 'H', 1e16, 1.0),
             (0.3, 'H', 1e16, 1.0), (0.5681, 'S', 3e16, 1.0)]
    for case in cases:
        res, up, dn, st = run(*case)
        tstar, cs, g, fam = st
        print(f"{case}: mu* {res['mustar']:.5e}  A {res['A']:.6e}  B {res['B']:.6e}  -A/2B-1/4 {res['exponent']:.4f}  "
              f"v/mu* {res['v'] / res['mustar']:.3f}  M_WR analytic {res['MWR_analytic']:.5e}  sqrt(M2[18,18]) {res['MWR_M2_18']:.5e}"
              f" (offdiag {res['M2_18_offdiag']:.1e})  in band {BAND[0] <= res['MWR_analytic'] <= BAND[1]}; V_D5(m_R) {res['VD5_mR']:+.5f}", flush=True)
        print('     parts (A, B) S/V/F:', {k: (round(a, 8), round(b, 8)) for k, (a, b) in res['parts'].items()}, 'scalar min m2', res['scalar_min'])
        out[str(case)] = {k: v for k, v in res.items() if k != 'parts'}
        out[str(case)]['parts'] = res['parts']
        if case[2] == 1e16 and case[0] == 0.5681 and not quick:
            best = sphere_min_own(cs, nstart=60, seed=hash(case[1]) % 1000)
            info = orbit(best[0][1])
            ev = sph_hess_min(cs)
            nz = ev[np.abs(ev) > 1e-10]
            print(f'     flat-first at mu*: V_4(D5) = {cs @ ID5:+.2e}; own multistart (69 starts) min V_4 = {best[0][0]:+.3e}, '
                  f'second {best[1][0]:+.3e}; minimiser {info}; spherical Hessian at D5: min nonzero eig {nz.min():+.4e}, '
                  f'#|eig|<1e-10: {int((np.abs(ev) <= 1e-10).sum())}', flush=True)
            out[str(case)]['flat'] = dict(minV=best[0][0], info=info, hess_min=float(nz.min()))
    # vector spectrum at D5 and identification of index 18
    g = G0
    M = MV2(nD5, g); ev, U = np.linalg.eigh(M)
    print('vector mass^2 eigenvalues at unit D5 (g at m_R):', np.round(ev, 6).tolist())
    print('   expected: 9 zeros(+3 su2_L), 6 leptoquarks g4^2/2 =', round(g['4']**2 / 2, 6), ', 2 W_R gR^2/2 =', round(g['R']**2 / 2, 6),
          ', Z\' (3 g4^2 + 2 gR^2)/2 =', round((3 * g['4']**2 + 2 * g['R']**2) / 2, 6))
    print('   M[18,18] =', M[18, 18], ' row 18 offdiag max', np.abs(np.delete(M[18], 18)).max(), '(index 18 = own sigma1/2 of su(2)_R)')
    json.dump(out, open(pathlib.Path(__file__).with_name('ref_rg_gw_output.json'), 'w'), indent=1, default=float)
    print(f'done in {time.time() - t0:.0f} s')
