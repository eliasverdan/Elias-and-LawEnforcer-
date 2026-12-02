"""Referee check 3 (Test MP): independent recomputation at single test points.
Per point (argument P1..P4):
  - the meeting scale with my own finder (one loop: root on the engine's up-run su; two loops: my own DOP853 integrator
    with my own B_ab, as in ref_meet.py);
  - my own quartic down-run (DOP853, rtol 1e-10) from lambda_N = 1e4 at Lambda_b to m_R, compared with the engine's
    RK45 down-run (glw_lib.GLW.point);
  - which convention applies (does lambda_D5 = c.I(n_D5) have a zero above m_R?), lambda_D5 at m_R, method 2 at m_R
    (engine's cw_AB, my own v and M_WR, and the vector spectrum's degeneracies);
  - my own multistart for the global minimum of V_4 on the unit sphere of all 248 fields: L-BFGS-B on the homogeneous
    ratio R(x) = V_4(x)/|x|^4 (no penalty term; maxcor 30), a different seed, 100 random starts in all fields, 50
    random starts inside field subsets, and ~45 deliberate starts on the competing orbits (rank-one and rank-two to
    rank-eight Delta_R shapes, left-right mixtures, the bidoublet, Sigma's colour-singlet, octet and leptoquark
    directions, and D5 plus doublet or Sigma admixtures). My own orbit classifier (block norms, Takagi rank, whether the
    rank-one vector is a simple tensor, the stabiliser dimension, the coloured part of Sigma). V_4 is evaluated with
    the engine's FastVS; the lowest results are re-evaluated with the basis (c . B.val(x)), a different code path.
  - the distinct local minima and the margin (V - V_D5)/V_D5 to the nearest non-D5 minimum;
  - the O(248)-singlet tree-unitarity measure a0 = c.tau/(16 pi N) with GL-T's tau (glt/glt_tau.npy, read only), and
    my own Monte Carlo sphere average, a0 = (N + 2) <V_4>_sphere/(4 pi);
  - the slope of lambda_D5 at m_R (linear estimate of how far below m_R its zero lies); for P1 also a formal
    continuation of the PS running below m_R to that zero, with a multistart there (FORMAL: the record matches at m_R).
glw_lib imported read-only (no bytecode). Usage: py -3.11 -u ref_points.py P1 > ref_points_P1_output.txt"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize
import glw_lib as L
GR = L.GR

PID = sys.argv[1]
POINTS = {'P1': ((0.5681, 'D'), 'F:0.8', 'meet_1L'), 'P2': ((0.5681, 'D'), 'F:0.8', 'meet_2L'),
          'P3': ((1e-5, 'H'), "F':0.5", 'meet_1L'), 'P4': ((0.5681, 'S'), 'F:0.5', 'meet_1L')}
(fm, pat), flab, which = POINTS[PID]
K16 = 16 * math.pi ** 2
MR = 4.518e13
T0 = time.time()


def stamp():
    return f'[{time.time() - T0:.0f} s]'


W = L.GLW('sigma'); S = W.S; C = W.C; FB = W.FB
G2 = L.Gauge2L(W)
b_my = np.array([-2 / 3, -26 / 3, -26 / 3])            # derived in ref_meet.py from the content (equal to the engine's)
B_my = np.array([[591.8333333333334, 124.5, 124.5], [622.5, 259.6666666666667, 48.0], [622.5, 48.0, 259.6666666666667]])
rows = [json.loads(l) for l in open(HERE.parent / 'mp_points.jsonl', encoding='utf-8')]
rec = next(r for r in rows if tuple(r['case']) == (fm, pat) and r['fit'] == flab and r['which'] == which)
print(f'{PID}: case ({fm}, {pat}), fit {flab}, start {which}; run record: Lb {rec["Lb"]:.7e}, M_WR/m_R {rec["MWR_over_mR"]:.6f}, '
      f'lam_D5(m_R) {rec["lam_D5_at_eval"]:.6e}, minV {rec["flat_first"]["minV"]:.6e}, crossing {rec["crossing"]}', flush=True)

fit = L.fit_by_label(flab)
fam0 = L.fam_for(fm, pat, fit)
su, info = W.up(fm, pat, fit, 3e16)


def pack(g, fam):
    return np.array(list(g) + [fam[i][s] for i in range(3) for s in S.names])


def unpack(v):
    return {'4': v[0], 'L': v[1], 'R': v[2]}, [{s: v[3 + len(S.names) * i + j] for j, s in enumerate(S.names)} for i in range(3)]


def my_up_2L(Ltop=3e16):
    def rhs(t, v):
        g, fam = unpack(v); gv = v[:3]
        _, dfam, _ = S.beta_gy(g, fam)
        y4 = sum(G2.Y4u[s] * sum(cp[s] ** 2 for cp in fam) for s in S.names)
        dg = -b_my * gv ** 3 / K16 + gv ** 3 * (B_my @ (gv * gv) - y4) / K16 ** 2
        return np.concatenate([dg, [dfam[i][s] for i in range(3) for s in S.names]])
    return solve_ivp(rhs, (math.log(MR), math.log(Ltop)), pack((L.G0['4'], L.G0['L'], L.G0['R']), fam0), method='DOP853',
                     rtol=1e-11, atol=1e-13, dense_output=True)


def root_on(fun, t_lo, t_hi, n=4000):
    ts = np.linspace(t_lo, t_hi, n); v = np.array([fun(t) for t in ts])
    k = np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0][0]
    return brentq(fun, ts[k], ts[k + 1], xtol=1e-14, rtol=1e-15)


traj = su if which == 'meet_1L' else my_up_2L()
Lb = math.exp(root_on(lambda t: traj.sol(t)[0] - traj.sol(t)[1], math.log(MR), math.log(3e16)))
print(f'{stamp()} my meeting scale ({which}): {Lb:.9e} GeV; run {rec["Lb"]:.9e}; rel {Lb / rec["Lb"] - 1:+.2e}', flush=True)
gL_at = su.sol(math.log(Lb))
print(f'   on the one-loop trajectory su used for the scalar run: g4 {gL_at[0]:.6f}, gL {gL_at[1]:.6f}, gR {gL_at[2]:.6f}, '
      f'g4/gL - 1 = {gL_at[0] / gL_at[1] - 1:+.3e}', flush=True)

# ------------------------------------------------------------------ my own down-run (the scalar run is on su, as in the run)
c0 = 1e4 * S.cN
sd = solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (math.log(Lb), math.log(MR)), c0, method='DOP853', rtol=1e-10,
               atol=1e-13, dense_output=True)
cm = sd.sol(math.log(MR))
print(f'{stamp()} my down-run: status {sd.status}, {sd.t.size} steps', flush=True)
eng = W.point(su, Lb, 1e4)
ce = eng['c']
print(f'   engine down-run (RK45) at m_R vs mine: max|dc|/max|c| = {np.abs(cm - ce).max() / np.abs(ce).max():.2e}; '
      f'engine crossing {eng["crossing"]}', flush=True)
ts = np.linspace(math.log(Lb), math.log(MR), 3000)
lam_t = np.array([sd.sol(t) @ S.vD5 for t in ts])
lam_m = float(cm @ S.vD5)
print(f'   lambda_D5 along my run: min {lam_t.min():.6e} at {math.exp(ts[lam_t.argmin()]):.4e} GeV; zero above m_R: '
      f'{bool((lam_t <= 0).any())}; lambda_D5(m_R) = {lam_m:.9e} (run {rec["lam_D5_at_eval"]:.9e})', flush=True)
g, fam = S.unpack(su.sol(math.log(MR)))
A, B, parts = S.cw_AB(cm, g, fam)
v = MR * math.exp(-(lam_m + A) / (2 * B) - 0.25)
M2 = C.mass2(v * S.nD5, {0: g['4'], 1: g['L'], 2: g['R']})
MWR = math.sqrt(M2[18, 18])
ev = np.linalg.eigvalsh(M2); ev = ev[ev > 1e-10 * ev.max()]
vals, cnt = np.unique(np.round(ev / M2[18, 18], 7), return_counts=True)
print(f'   method 2 at m_R: A {A:.6e}, B {B:.6e} (run {rec["B"]:.6e}), v {v:.6e} (run {rec["v"]:.6e}), '
      f'M_WR {MWR:.6e} = {MWR / MR:.6f} m_R (run {rec["MWR_over_mR"]:.6f}); Lb/M_WR {Lb / MWR:.3f}', flush=True)
print(f'   vector masses^2 / M_WR^2 (value: multiplicity): {dict(zip(vals.tolist(), cnt.tolist()))}', flush=True)
dlam = float(FB.beta(cm, su.sol(math.log(MR))) @ S.vD5)
print(f'   d lambda_D5/dt at m_R = {dlam:.6e}; linear estimate of the zero: {lam_m / dlam:.3f} e-fold below m_R; '
      f'ln(m_R/M_WR) = {math.log(MR / MWR):.3f}', flush=True)

# ------------------------------------------------------------------ the potential at m_R
t1 = time.time()
fv = GR.FastVS(S, cm)
print(f'{stamp()} FastVS built in {time.time() - t1:.0f} s', flush=True)


def V4(x):
    return float(fv.val_grad(np.asarray(x, float)[None, :])[0][0])


rngc = np.random.default_rng(424242)
for k in range(3):
    x = rngc.normal(size=C.n); x /= np.linalg.norm(x)
    vb = float(cm @ S.M.B.val(x))
    print(f'   value check, random point {k}: FastVS {V4(x):.12e}, basis c.B.val {vb:.12e}, diff {V4(x) - vb:+.1e}', flush=True)
VD5 = V4(S.nD5)
print(f'   V_4(n_D5) = {VD5:.12e}; basis {float(cm @ S.vD5):.12e}', flush=True)

# a0, the singlet-channel tree-unitarity measure
N = C.n
tau = np.load(NOTES / 'gl_mechanisms_2026-11-06' / 'glt' / 'glt_tau.npy')
a0_tau = float(cm @ tau / (16 * math.pi * N))
acc = []
rmc = np.random.default_rng(99)
for _ in range(10 if PID in ('P1', 'P2') else 2):                  # the MC cross-check of tau is costly; fewer for P3, P4
    X = rmc.normal(size=(500, N)); X /= np.linalg.norm(X, axis=1)[:, None]
    acc.append(fv.val_grad(X)[0])
acc = np.concatenate(acc)
mean = acc.mean(); se = acc.std(ddof=1) / math.sqrt(acc.size)
print(f'   a0 (GL-T tau) = {a0_tau:.4f}; my Monte Carlo ({acc.size} points): <V_4>_sphere = {mean:.6e} +- {se:.1e}, '
      f'a0 = (N+2)<V>/(4 pi) = {(N + 2) * mean / (4 * math.pi):.4f} +- {(N + 2) * se / (4 * math.pi):.4f}', flush=True)

# ------------------------------------------------------------------ starts
oR, oL, oP, oS = C.off['R'], C.off['L'], C.off['P'], C.off['S']
BLK = {'R': slice(oR, oR + 60), 'L': slice(oL, oL + 60), 'P': slice(oP, oP + 8), 'S': slice(oS, oS + 120)}
E8 = np.eye(8)


def e(i, a):
    return E8[2 * i + a]


def HR(m):
    return C.assemble({'R': np.asarray(m, complex).reshape(4, 2, 4, 2)})


def HLf(m):
    return C.assemble({'L': np.asarray(m, complex).reshape(4, 2, 4, 2)})


def PHI(m):
    return C.assemble({'P': np.asarray(m, complex)})


T15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2 * math.sqrt(6))       # tr T^2 = 1/2, colour singlet (B - L)
import fields as _W1F                                              # W1's generator list (read only): A = 14 is T15?
assert np.allclose(_W1F.SU4[14], T15) or np.allclose(_W1F.SU4[14], -T15), 'SU4[14] is not the B-L generator'
EP = [np.zeros((2, 2), complex) for _ in range(4)]
for k in range(4):
    EP[k].reshape(-1)[k] = 1.0


def SIG(X, E):
    return C.assemble({'S': np.einsum('ij,ab->ijab', np.asarray(X, complex), np.asarray(E, complex))})


def nz(x):
    return x / np.linalg.norm(x)


oo = lambda u, w: np.outer(u, w)
Xoct = np.zeros((4, 4)); Xoct[0, 1] = Xoct[1, 0] = 0.5
XLQ1 = np.zeros((4, 4)); XLQ1[0, 3] = 1.0
XLQ2 = np.zeros((4, 4)); XLQ2[3, 0] = 1.0
D5R = nz(HR(oo(e(3, 0), e(3, 0)))); D5L = nz(HLf(oo(e(3, 0), e(3, 0))))
r2R = nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 0), e(2, 0)))); r2L = nz(HLf(oo(e(3, 0), e(3, 0)) + oo(e(2, 0), e(2, 0))))
PU = nz(PHI([[1, 0], [0, 0]])); PD = nz(PHI([[0, 0], [0, 1]]))
S15 = nz(SIG(T15, EP[0])); SOCT = nz(SIG(Xoct, EP[0])); SLQ = nz(SIG(XLQ1, EP[0]))
rs = np.random.default_rng(20261121)
start = {
    'D5_R': D5R, 'D5_R_pert': D5R + 0.05 * nz(rs.normal(size=N)),
    'r2_colour_same_iso': r2R,
    'r2_lepton_both_iso': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(3, 1), e(3, 1)))),
    'r2_mixed_diag': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 1), e(2, 1)))),
    'r2_offdiag_mixed': nz(HR(oo(e(3, 0), e(2, 1)) + oo(e(2, 1), e(3, 0)))),
    'r2_offdiag_sameiso': nz(HR(oo(e(3, 0), e(2, 0)) + oo(e(2, 0), e(3, 0)))),
    'r2_offdiag_lepton': nz(HR(oo(e(3, 0), e(3, 1)) + oo(e(3, 1), e(3, 0)))),
    'r2_unequal': nz(HR(oo(e(3, 0), e(3, 0)) + 0.5 * oo(e(2, 0), e(2, 0)))),
    'r2_phase': nz(HR(oo(e(3, 0), e(3, 0)) + 1j * oo(e(2, 1), e(2, 1)))),
    'r1_nonsimple': nz(HR(oo((e(3, 0) + e(2, 1)) / math.sqrt(2), (e(3, 0) + e(2, 1)) / math.sqrt(2)))),
    'r3_colour': nz(HR(sum(oo(e(i, 0), e(i, 0)) for i in (1, 2, 3)))),
    'r3_colour_sextet': nz(HR(sum(oo(e(i, 0), e(i, 0)) for i in (0, 1, 2)))),
    'r4_colour': nz(HR(sum(oo(e(i, 0), e(i, 0)) for i in range(4)))),
    'r4_mixed': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(3, 1), e(3, 1)) + oo(e(2, 0), e(2, 0)) + oo(e(2, 1), e(2, 1)))),
    'S8_R': nz(HR(np.eye(8))),
    'D5_L': D5L, 'D5_R+D5_L': nz(D5R + D5L), 'D5_R+0.5D5_L': nz(D5R + 0.5 * D5L), 'D5_R+r2_L': nz(D5R + r2L),
    'r2_R+r2_L': nz(r2R + r2L), 'D5_R+r2_R_small': nz(D5R + 0.3 * r2R),
    'Phi_up': PU, 'Phi_dn': PD, 'Phi_diag': nz(PHI(np.eye(2))), 'Phi_offdiag': nz(PHI([[0, 1], [0, 0]])),
    'Phi_rand': nz(PHI(rs.normal(size=(2, 2)) + 1j * rs.normal(size=(2, 2)))),
    'Sig15_k0': S15, 'Sig15_k1': nz(SIG(T15, EP[1])), 'Sig15_k3': nz(SIG(T15, EP[3])),
    'Sig15_diag': nz(SIG(T15, EP[0] + EP[3])), 'Sig15_all': nz(SIG(T15, np.eye(2))),
    'Sig_oct': SOCT, 'Sig_oct_diag': nz(SIG(np.diag([1.0, -1.0, 0, 0]) / 2, EP[0])), 'Sig_LQ1': SLQ,
    'Sig_LQ2': nz(SIG(XLQ2, EP[1])),
    'Sig_rand': nz(np.concatenate([np.zeros(oS), rs.normal(size=120)])),
    'D5_R+0.3Phi_up': nz(D5R + 0.3 * PU), 'D5_R+0.3Phi_dn': nz(D5R + 0.3 * PD), 'D5_R+0.3Sig15': nz(D5R + 0.3 * S15),
    'D5_R+0.3Sig_oct': nz(D5R + 0.3 * SOCT), 'D5_R+0.3Sig_LQ1': nz(D5R + 0.3 * SLQ), 'r2_R+0.3Phi_up': nz(r2R + 0.3 * PU),
    'Phi_up+Sig15': nz(PU + S15), 'D5_R+Phi_up': nz(D5R + PU),
}
for nm, x in start.items():
    assert x.shape == (N,) and np.isfinite(x).all() and abs(np.linalg.norm(x) - 1) < 1e-12 or nm == 'D5_R_pert', nm
subsets = [('R',), ('L',), ('P',), ('S',), ('R', 'L'), ('R', 'P'), ('R', 'S'), ('P', 'S'), ('R', 'L', 'P'), ('R', 'P', 'S')]
for sub in subsets:
    for j in range(5):
        x = np.zeros(N)
        for f in sub:
            x[BLK[f]] = rs.normal(size=BLK[f].stop - BLK[f].start)
        start[f'rand_{"".join(sub)}_{j}'] = nz(x)
for j in range(100):
    start[f'rand_all_{j}'] = nz(rs.normal(size=N))
print(f'{stamp()} {len(start)} starts', flush=True)


# ------------------------------------------------------------------ my minimiser and classifier
def Rg(x):
    r2 = float(x @ x)
    V, G = fv.val_grad(x[None, :]); V = float(V[0]); G = G[0]
    return V / r2 ** 2, G / r2 ** 2 - 4 * V * x / r2 ** 3


def sphere_min(x0):
    res = minimize(Rg, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=30000, maxcor=30, gtol=1e-12, ftol=1e-15))
    x = res.x / np.linalg.norm(res.x)
    V, G = fv.val_grad(x[None, :]); V = float(V[0]); G = G[0]
    return V, x, float(np.linalg.norm(G - 4 * V * x)), int(res.nit)


SU4diag14 = None


def classify(x):
    nR, nL, nP, nS = (float(np.linalg.norm(x[BLK[f]])) for f in ('R', 'L', 'P', 'S'))
    out = dict(nR=nR, nL=nL, nP=nP, nS=nS)
    for f, nf in (('R', nR), ('L', nL)):
        H = C.tensor(x, f).reshape(8, 8)
        U, s, Vh = np.linalg.svd(H)
        rk = int((s > 1e-3 * max(s.max(), 1e-300)).sum()) if nf > 1e-6 else 0
        simple = None
        if rk == 1:
            sv = np.linalg.svd(U[:, 0].reshape(4, 2), compute_uv=False)
            simple = bool(sv[1] < 1e-3 * sv[0])
        out['rank' + f] = rk; out['simple' + f] = simple
    zS = C.z(x, 'S')                                   # 60 complex coefficients, index 4 A + k (A = 14: colour singlet)
    col = [4 * A + k for A in range(15) for k in range(4) if A != 14]
    out['nS_col'] = float(math.sqrt(2) * np.linalg.norm(zS[col]))
    sv = np.linalg.svd(C.t @ x, compute_uv=False)
    out['stab'] = int((sv < 1e-6 * max(1.0, sv.max())).sum())
    big = max(nR, nL); small = min(nR, nL)
    rk = out['rankR'] if nR >= nL else out['rankL']; simp = out['simpleR'] if nR >= nL else out['simpleL']
    d5_like = bool(big > 1e-3 and rk == 1 and simp and small < 1e-5 * big and out['nS_col'] < 1e-5 * big)
    out['D5_up_to_doublets'] = d5_like
    out['D5_strict'] = bool(d5_like and nP < 1e-5 * big and nS < 1e-5 * big and out['stab'] == 12)
    if out['D5_strict']:
        lab = 'D5'
    elif d5_like:
        lab = 'D5+doublets'
    else:
        parts = [f'{f}{out["rank" + f]}' if f in 'RL' else f for f, nf in (('R', nR), ('L', nL), ('P', nP), ('S', nS))
                 if nf > 1e-3]
        if out['nS_col'] > 1e-3:
            parts.append('Scol')
        lab = '+'.join(parts) + f'/stab{out["stab"]}'
    out['label'] = lab
    return out


t1 = time.time()
res = []
for nm, x0 in start.items():
    V, x, gn, nit = sphere_min(x0)
    cl = classify(x)
    res.append(dict(start=nm, V=V, gnorm=gn, nit=nit, **cl, x=x))
print(f'{stamp()} multistart done: {len(res)} starts in {time.time() - t1:.0f} s; max Riemannian |grad| at the results '
      f'{max(r["gnorm"] for r in res):.1e}', flush=True)
res.sort(key=lambda r: r['V'])
best = res[0]
print(f'   global minimum found: V_4 = {best["V"]:.12e} ({best["label"]}, start {best["start"]}); V_4(D5) = {VD5:.12e}; '
      f'best - V_D5 = {best["V"] - VD5:+.2e}', flush=True)
print(f'   basis re-evaluation at the best point: {float(cm @ S.M.B.val(best["x"])):.12e}', flush=True)
below = [r for r in res if r['V'] < VD5 - 1e-9 * max(1.0, abs(VD5))]
print(f'   results below V_4(D5) - 1e-9: {len(below)}' + ('' if not below else f' (lowest {below[0]["V"]:.6e}, {below[0]["label"]})'), flush=True)
nd5 = [r for r in res if not r['D5_up_to_doublets']]
d5c = sum(r['D5_up_to_doublets'] for r in res)
print(f'   starts ending on D5 up to doublets: {d5c} of {len(res)} (strict D5: {sum(r["D5_strict"] for r in res)})', flush=True)

groups = []
for r in res:
    key = (round(r['V'], 7), r['label'])
    for g_ in groups:
        if g_['key'] == key:
            g_['n'] += 1; g_['starts'].append(r['start']); break
    else:
        groups.append(dict(key=key, n=1, starts=[r['start']], r=r))
print('   distinct local minima (V_4, class, count, margin over D5, example starts, orbit data):', flush=True)
for g_ in groups:
    r = g_['r']
    print(f"     {r['V']:.7f}  {r['label']:28s} x{g_['n']:3d}  margin {(r['V'] - VD5) / VD5:+8.2%}  "
          f"nR {r['nR']:.3f} nL {r['nL']:.3f} nP {r['nP']:.3f} nS {r['nS']:.3f} nScol {r['nS_col']:.1e} "
          f"rankR {r['rankR']} rankL {r['rankL']} stab {r['stab']}  e.g. {', '.join(g_['starts'][:4])}", flush=True)
if nd5:
    r = nd5[0]
    print(f'   nearest non-D5 local minimum: {r["V"]:.9f} ({r["label"]}), margin (V - V_D5)/V_D5 = {(r["V"] - VD5) / VD5:+.3%}; '
          f'basis re-evaluation {float(cm @ S.M.B.val(r["x"])):.9f}', flush=True)
    pure = [q for q in nd5 if q['nR'] < 1e-3 and q['nL'] < 1e-3]
    if pure:
        print(f'   lowest pure bidoublet/Sigma minimum: {pure[0]["V"]:.6f} ({pure[0]["label"]}), margin {(pure[0]["V"] - VD5) / VD5:+.1%}', flush=True)
word = 'D5-FIRST' if (best['D5_up_to_doublets'] and not below) else 'OTHER-FIRST'
print(f'   order word by my multistart: {word}', flush=True)

summary = dict(point=PID, case=[fm, pat], fit=flab, which=which, Lb=Lb, Lb_run=rec['Lb'], lam_D5_mR=lam_m, A=A, B=B, v=v,
               MWR_over_mR=MWR / MR, MWR_over_mR_run=rec['MWR_over_mR'], VD5=VD5, a0_tau=a0_tau,
               a0_mc=(N + 2) * mean / (4 * math.pi), dlam_dt_mR=dlam, best=dict((k, best[k]) for k in ('V', 'label', 'start')),
               n_below=len(below), word=word,
               minima=[dict(V=g_['r']['V'], label=g_['r']['label'], n=g_['n']) for g_ in groups],
               all=[(r['start'], r['V'], r['label'], r['gnorm']) for r in res])

# ------------------------------------------------------------------ P1 only: formal continuation below m_R
if PID == 'P1':
    print(f'{stamp()} FORMAL continuation of the PS running below m_R (the record matches at m_R; reading only)', flush=True)
    sdn = S.run_up(dict(L.G0), fam0, MR * math.exp(-1.0), mR=MR)           # gauge + Yukawa, m_R downward
    ev0 = lambda t, c: float(c @ S.vD5)
    ev0.terminal = True; ev0.direction = -1
    sq = solve_ivp(lambda t, c: FB.beta(c, sdn.sol(t)), (math.log(MR), math.log(MR) - 1.0), cm, method='DOP853',
                   rtol=1e-10, atol=1e-13, events=ev0, dense_output=True)
    if len(sq.t_events[0]):
        tz = float(sq.t_events[0][0]); cz = sq.sol(tz)
        print(f'   lambda_D5 reaches zero {math.log(MR) - tz:.4f} e-fold below m_R (mu0 = {math.exp(tz):.4e} GeV)', flush=True)
        gz, famz = S.unpack(sdn.sol(tz))
        Az, Bz, _ = S.cw_AB(cz, gz, famz)
        vz = math.exp(tz - Az / (2 * Bz) - 0.25)
        Mz = math.sqrt(C.mass2(vz * S.nD5, {0: gz['4'], 1: gz['L'], 2: gz['R']})[18, 18])
        print(f'   method 1 at mu0 (formal): B {Bz:.5e}, M_WR {Mz:.5e} = {Mz / MR:.4f} m_R (method 2 at m_R gave {MWR / MR:.4f})', flush=True)
        fv = GR.FastVS(S, cz)
        sub = ['D5_R', 'D5_L', 'r2_colour_same_iso', 'r2_lepton_both_iso', 'r2_mixed_diag', 'r2_offdiag_mixed', 'r1_nonsimple',
               'r3_colour', 'r4_colour', 'S8_R', 'D5_R+D5_L', 'Phi_up', 'Phi_dn', 'Phi_diag', 'Sig15_k0', 'Sig15_diag', 'Sig_oct',
               'Sig_LQ1', 'Sig_LQ2', 'D5_R+0.3Phi_up', 'D5_R+0.3Sig15'] + [f'rand_all_{j}' for j in range(25)] + \
              [f'rand_R_{j}' for j in range(5)] + [f'rand_PS_{j}' for j in range(5)]
        rz = []
        for nm in sub:
            V, x, gn, nit = sphere_min(start[nm])
            rz.append(dict(start=nm, V=V, **classify(x)))
        rz.sort(key=lambda r: r['V'])
        VD5z = V4(S.nD5)
        print(f'   at mu0: V_4(D5) = {VD5z:.3e}; lowest of {len(rz)} starts {rz[0]["V"]:.3e} ({rz[0]["label"]}); '
              f'nearest non-D5: ' + next((f'{r["V"]:.6f} ({r["label"]})' for r in rz if not r['D5_up_to_doublets']), 'none'),
              flush=True)
        summary['formal_zero_below_mR_efold'] = math.log(MR) - tz
        summary['formal_minV_at_zero'] = rz[0]['V']; summary['formal_label_at_zero'] = rz[0]['label']
    else:
        print('   no zero within 1 e-fold below m_R', flush=True)

json.dump(L.jclean(summary), open(HERE / f'ref_points_{PID}.json', 'w', encoding='utf-8'), indent=1)
print(f'{stamp()} done', flush=True)
