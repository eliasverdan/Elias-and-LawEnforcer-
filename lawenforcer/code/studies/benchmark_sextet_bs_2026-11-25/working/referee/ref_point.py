"""Referee BS: checks at the BS1(a) point from the stored products (the extended fit m_x/ is reused, not recomputed).
1 reproduce BS1a's GW numbers with the engine; c_e vs the stored BS1a_order_in.npz
2 own CW supertrace A, B at mu* -> v, M_WR (own formula g_R v / sqrt2 and the W_R eigenvalue)
3 RG consistency: beta_V(D5) from the fit at mu* vs 2B (supertrace) - independent of betacore's beta functional
4 fit identities at random n / random couplings: scalar, gauge, fermion pieces vs Tr V''^2, Tr M_V^4, Tr (MM^dag)^2
5 V4(c_e) along named directions; own minimisation from stored starts (Phi only, pure sextet, D5 + X)
6 sextet Hessian block at D5 vs c_191 / 2 by hand
7 boundary: X part of c0 equals 2|X|^2 (|D|^2 + sqrt(pF)|Phi|^2 + sqrt(pS)|Sigma|^2) + |X|^4
8 sensitivity of M_WR to the stage-2 refit directions (y, s at their fit values; amplitude a) and Lambda_b scaling"""
import sys, os, math, time, json, pathlib
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np
from scipy.optimize import minimize
import bs_eng as BE
HE = BE.HE; E4 = BE.E4
t0 = time.time()
R = BE.make_R('bsx')
print(f'engine loaded {time.time() - t0:.0f} s; K {R.S.K}', flush=True)
S = R.S; C = S.C; B = S.M.B
fb, f_in, _ = BE.k1_boundary()
sig = BE.setting(R, f_in, 1.5e15)
c0 = E4.c0_of(R, fb)
r = HE.evaluate(R, c0, fb['y'], fb['s'], want_gw=True)
gw = r['gw']
st = json.load(open(W / 'out' / 'BS1a.json'))['record']['base']['GW']
print(f"1. M_WR/m_R {gw['MWR'] / HE.MR:.8f} (stored 1.2555551325); mu* {gw['mu_e']:.6e} [{st['mu_e']:.6e}] v {gw['v']:.6e} "
      f"[{st['v']:.6e}] A {gw['A']:.6e} [{st['A']:.6e}] B {gw['B']:.6e} [{st['B']:.6e}]", flush=True)
ce_st = np.load(W / 'out' / 'BS1a_order_in.npz')['ce']
ce = np.asarray(gw['c_e'])
print(f'   c_e vs stored order_in ce: max |diff| {np.abs(ce - ce_st).max():.2e} (max |c| {np.abs(ce).max():.3f})', flush=True)
g, fam = gw['g'], gw['fam']
print(f"   g at mu*: {g}; fam {fam}", flush=True)

# 2. own CW supertrace
n = S.nD5
Vpp = np.tensordot(ce, np.array(B.hess(n)), axes=1)
ms = np.linalg.eigvalsh(0.5 * (Vpp + Vpp.T))
gg = {0: g['4'], 1: g['L'], 2: g['R']}
MV = np.linalg.eigvalsh(C.mass2(n, gg))
mf = []
for cp in fam:
    MF = sum(cp[s] * S.M.ys[s](n) for s in S.names)
    mf += list(np.linalg.eigvalsh(MF @ MF.conj().T))
mf = np.array(mf)
K = 1 / (64 * math.pi ** 2)
def ab(m2, cst, mult):
    m2 = m2[m2 > 1e-13]
    return mult * np.sum(m2 ** 2 * (np.log(m2) - cst)), mult * np.sum(m2 ** 2)
aS, bS = ab(ms, 1.5, 1); aV, bV = ab(MV, 5 / 6, 3); aF, bF = ab(mf, 1.5, -2)
A_own = K * (aS + aV + aF); B_own = K * (bS + bV + bF)
v_own = gw['mu_e'] * math.exp(-A_own / (2 * B_own) - 0.25)
M2 = C.mass2(v_own * n, gg); wv = np.sort(np.linalg.eigvalsh(M2))
MWR_formula = g['R'] * v_own / math.sqrt(2)
print(f'2. own A {A_own:.6e} B {B_own:.6e} (scalar {K * bS:.4e} vector {K * bV:.4e} fermion {K * bF:.4e}); v {v_own:.6e}; '
      f'M_WR = g_R v/sqrt2 -> {MWR_formula / HE.MR:.8f} m_R; sqrt(M2[18,18]) {math.sqrt(M2[18, 18]) / HE.MR:.8f}; '
      f'distinct vector masses / M_WR: {sorted(set(np.round(np.sqrt(np.abs(wv)) / MWR_formula, 6)))}', flush=True)
mX = C.mask('X')
nsx = int(((ms > 1e-12) & (np.abs(ms - ce[191] / 2) < 1e-9)).sum())
print(f'   sextet contribution to B: 12 states x (c191/2)^2 K = {12 * (ce[191] / 2) ** 2 * K:.4e} ({12 * (ce[191] / 2) ** 2 * K / B_own * 100:.2f} % of B); '
      f'eigenvalues equal to c191/2 in the full Hessian: {nsx}', flush=True)

# 3. RG consistency at mu*
bt = S.beta_c(ce, g, fam)
dV = float(bt @ S.vD5)
print(f'3. beta_V(D5) at mu* from the fit {dV:.6e} vs 2B {2 * B_own:.6e}: rel diff {abs(dV - 2 * B_own) / (2 * B_own):.2e}; '
      f'V(D5; mu*) = {float(ce @ S.vD5):.2e}', flush=True)

# 4. fit identities at random points
rng = np.random.default_rng(2026)
K16 = 16 * math.pi ** 2
worst = dict(scal=0, gauge=0, ferm=0)
for it in range(6):
    nn = rng.normal(size=C.n)
    if it % 2 == 0:
        nn[mX] *= 3.0                 # sextet-heavy points
    nn /= np.linalg.norm(nn)
    cr = rng.normal(size=S.K) * 0.3
    val = np.array(B.val(nn)); H = np.tensordot(cr, np.array(B.hess(nn)), axes=1); H = 0.5 * (H + H.T)
    lhs = 0.5 * float(np.einsum('mkl,k,l->m', S.Gm, cr, cr) @ val); rhs = 0.5 * float(np.trace(H @ H))
    worst['scal'] = max(worst['scal'], abs(lhs - rhs) / abs(rhs))
    gr_ = {'4': rng.uniform(0.3, 0.8), 'L': rng.uniform(0.3, 0.8), 'R': rng.uniform(0.3, 0.8)}
    lhs = 1.5 * sum(gr_[f1] ** 2 * gr_[f2] ** 2 * float(T @ val) for (f1, f2), T in S.Tm.items())
    MVr = C.mass2(nn, {0: gr_['4'], 1: gr_['L'], 2: gr_['R']}); rhs = 1.5 * float(np.trace(MVr @ MVr))
    worst['gauge'] = max(worst['gauge'], abs(lhs - rhs) / abs(rhs))
    famr = [{s: rng.normal() for s in S.names} for _ in range(3)]
    lhs = sum(sum(np.prod([cp[s] for s in key]) for cp in famr) * float(F @ val) for key, F in S.Fm.items())
    rhs = 0.0
    for cp in famr:
        MF = sum(cp[s] * S.M.ys[s](nn) for s in S.names); P = MF @ MF.conj().T; rhs += float(np.real(np.trace(P @ P)))
    worst['ferm'] = max(worst['ferm'], abs(lhs - rhs) / abs(rhs))
print(f'4. fit vs supertrace identities at 6 random points (3 sextet-heavy), random couplings: worst rel diff {worst}', flush=True)

# 5. V4(c_e) along directions and own minimisations
def V(x):
    u = x / np.linalg.norm(x); return float(ce @ np.array(B.val(u)))
def Vg(x):
    nx = np.linalg.norm(x); u = x / nx
    gr = ce @ np.array(B.grad(u)); gr = gr - (gr @ u) * u
    return float(ce @ np.array(B.val(u))), gr / nx
def own_min(x0):
    res = minimize(Vg, x0, jac=True, method='BFGS', options=dict(gtol=1e-11, maxiter=20000))
    u = res.x / np.linalg.norm(res.x)
    nrm = {nm: math.sqrt(float(u[C.mask(nm)] @ u[C.mask(nm)])) for nm, _ in C.fields}
    return res.fun, nrm, res.nit
xX = np.zeros(C.n); xX[np.where(mX)[0][0]] = 1.0
print('5. V(D5) =', f'{V(n):.2e}', '; D5 + theta X (unit sphere) vs analytic c191 cos^2 sin^2 / 4 + c212-type sin^4 term:', flush=True)
Vx = V(xX)
for th in (0.05, 0.2, 0.5, 1.0):
    u = math.cos(th) * n + math.sin(th) * xX
    an = ce[191] * math.cos(th) ** 2 * math.sin(th) ** 2 / 4 + Vx * math.sin(th) ** 4 + float(ce @ S.vD5) * math.cos(th) ** 4
    print(f'     theta {th}: V {V(u):+.6e}  analytic {an:+.6e}', flush=True)
print(f'   pure-sextet unit vector (one component) V = {Vx:+.6e}', flush=True)
od = np.load(W / 'out' / 'BS1a_order_in.npz')
names = list(od['names']); starts = od['starts']
rows = {}
for p in sorted((W / 'out').glob('BS1a_order_part*of3.jsonl')):
    for line in p.read_text(encoding='utf-8').splitlines():
        d = json.loads(line); rows[d['i']] = d
want = []
for i, nm in enumerate(names):
    v_rec = rows[i]['value'] if i in rows else None
    if (v_rec is not None and (abs(v_rec - 4.5214e-3) < 2e-6 or abs(v_rec - 1.67e-2) < 2e-4 or abs(v_rec - 1.86e-2) < 2e-4)) \
            or 'X' in nm or 'rand' in nm.lower():
        want.append(i)
want = want[:16]
for i in want:
    t1 = time.time(); val_, nrm, nit = own_min(starts[i].copy())
    print(f'   start {i:3d} {names[i]:30s}: own end V {val_:+.6e} (record {rows[i]["value"]:+.6e}, isD5 {rows[i]["isD5"]}) '
          f'norms R {nrm["R"]:.3f} L {nrm["L"]:.3f} P {nrm["P"]:.3f} S {nrm["S"]:.3f} X {nrm["X"]:.2e} [{nit} it, {time.time() - t1:.0f} s]', flush=True)

# 6. sextet Hessian block at D5
P_ = np.eye(C.n) - np.outer(n, n)
gD = ce @ np.array(B.grad(n))
Hs = P_ @ (0.5 * (Vpp + Vpp.T) - (gD @ n) * np.eye(C.n)) @ P_
HX = Hs[np.ix_(mX, mX)]
wX = np.linalg.eigvalsh(HX)
print(f'6. X block of the spherical Hessian at D5: eigenvalues {np.unique(np.round(wX, 10))}, c191/2 = {ce[191] / 2:.10f}; '
      f'off-block coupling max {np.abs(Hs[np.ix_(mX, ~mX)]).max():.1e}; M_X/M_WR = {math.sqrt(ce[191] / 2) * gw["v"] / gw["MWR"]:.5f}; '
      f'15-channel portals c192 {ce[192]:.2e} c193 {ce[193]:.2e}', flush=True)

# 7. boundary X part
mA = C.mask('R') | C.mask('L'); mF = C.mask('P'); mS = C.mask('S')
q = lambda p, m: 0.5 * float(p[m] @ p[m])
worstb = 0.0
for _ in range(20):
    p = rng.normal(size=C.n); p0 = p.copy(); p0[mX] = 0
    lhs = float(c0 @ np.array(B.val(p))) - float(c0 @ np.array(B.val(p0)))
    X2 = q(p, mX)
    rhs = 2 * X2 * (q(p, mA) + math.sqrt(0.3) * q(p, mF) + math.sqrt(0.9) * q(p, mS)) + X2 ** 2
    worstb = max(worstb, abs(lhs - rhs) / abs(rhs))
print(f'7. boundary: X-dependent part of V(c0) vs 2|X|^2(|D|^2 + sqrt(pF)|Phi|^2 + sqrt(pS)|Sigma|^2) + |X|^4: worst rel {worstb:.2e}; '
      f'PQ-charged sextet entries of c0: max {np.abs(c0[BE.IXQ]).max():.1e}', flush=True)

# 8. sensitivity
def mwr(Lb=1.5e15, y=None, s=None, a_scale=1.0):
    fb2 = dict(fb);
    if y is not None: fb2['y'] = y
    if s is not None: fb2['s'] = s
    HE.LB = float(Lb)
    c = E4.c0_of(R, fb2)
    if a_scale != 1.0:
        c = c.copy(); c[HE.NN:HE.KTOT] *= a_scale
    rr = HE.evaluate(R, c, fb2['y'], fb2['s'], want_gw=True)
    return rr['gw']['MWR'] / HE.MR if rr['adm'] and rr['gw'].get('MWR') else None
print(f"8. M_WR/m_R at y_fit, s_fit (0.53485, 0.0059024): {mwr(y=0.5348526862249348, s=0.005902374331682494):.6f}", flush=True)
print(f"   M_WR/m_R with the PQ amplitude x1.01: {mwr(a_scale=1.01):.6f}", flush=True)
print(f"   M_WR/m_R at Lambda_b 1.37503e15: {mwr(Lb=1.37503e15):.8f} (stored BS1b 1.14447907)", flush=True)
print(f"   M_WR/m_R at Lambda_b 1.5e15/1.097: {mwr(Lb=1.5e15 / 1.09705):.6f}", flush=True)
print(f'done {time.time() - t0:.0f} s', flush=True)
