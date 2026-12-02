"""Referee check of GL-C C3 (self-consistent thresholds), independent of glc/glc_thresholds.py and c3_thresholds.py:
 - the referee's own SM running (two-loop gauge and y_t, one-loop lambda; Buttazzo et al. MS-bar couplings at M_t
   with the record's inputs M_t = 172.57, M_h = 125.20, alpha_s = 0.1180, M_W = 80.3692);
 - the SM embedding found from the stabiliser of n_D5 (SU(3) = stabiliser inside su(4); U(1)_Y = the centre of the
   stabiliser outside su(2)_L, normalised to |Y| = 1/2 on the bidoublet);
 - the heavy spectrum at the GW point (tree Hessian at v n_D5 with the couplings of the evaluation scale), Goldstones,
   radial mode and both bidoublet doublets removed (a (1,2,2) doublet has b1 - 0.6 b2 - 0.4 b3 = 0 exactly);
 - Hall's one-loop matching (MS-bar): heavy real scalar D_i = -(b_i/2pi) ln(M/mu); heavy vector D_i =
   -(T_i/12pi)(1 - 21 ln(M/mu)) with T from the referee's own adjoint-action computation; parity condition
   (1/a1 - D1) - 0.6 (1/a2 - D2) - 0.4 (1/a3 - D3) = 0 at mu = kappa M_WR.
Points: GL-C's window centres of (1e-5, H) and (0.5681, D), their Lambda_b^sc, and the edge of the crossing region
AFTER the self-consistent rematch (mu*' = m_R(own)), where rho' and u are evaluated.
Usage: python ref_c3.py > ref_c3_run1_output.txt"""
import sys, math, json, time, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ref_gw as RG

PI = math.pi; K16 = RG.K16
t0 = time.time()
E = RG.Engine(); C = E.C; n5 = E.n5; n = C.n

# ---------------------------------------------------------------- SM running (referee's own)
def buttazzo(Mt=172.57, Mh=125.20, als=0.1180, MW=80.3692):
    lam = 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34)
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return Mt, [math.sqrt(5 / 3) * gY, g2, g3, yt, lam]
bSM = np.array([41 / 10, -19 / 6, -7.0])
BSM = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12.0], [11 / 10, 9 / 2, -26.0]])
CSM = np.array([17 / 10, 3 / 2, 2.0])
def sm_rhs(t, y):
    g = y[:3]; yt, lam = y[3], y[4]; g2 = g * g
    dg = bSM * g ** 3 / K16 + g ** 3 * (BSM @ g2 - CSM * yt * yt) / K16 ** 2
    g1s, g2s, g3s = g2; gYs = 0.6 * g1s
    dyt = yt * (4.5 * yt ** 2 - 17 / 20 * g1s - 9 / 4 * g2s - 8 * g3s) / K16
    dyt += yt * (-12 * yt ** 4 + yt ** 2 * (393 / 80 * g1s + 225 / 16 * g2s + 36 * g3s - 12 * lam) + 6 * lam ** 2
                 + 1187 / 600 * g1s ** 2 - 9 / 20 * g1s * g2s + 19 / 15 * g1s * g3s - 23 / 4 * g2s ** 2 + 9 * g2s * g3s - 108 * g3s ** 2) / K16 ** 2
    dlam = (24 * lam ** 2 - 6 * yt ** 4 + 3 / 8 * (2 * g2s ** 2 + (g2s + gYs) ** 2) + lam * (12 * yt ** 2 - 9 * g2s - 3 * gYs)) / K16
    return np.concatenate([dg, [dyt, dlam]])
def sm_solution(**kw):
    Mt, y0 = buttazzo(**kw)
    return solve_ivp(sm_rhs, (math.log(Mt), math.log(1e17)), y0, method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
SM = sm_solution()
def ainv(sm, t):
    return 4 * PI / sm.sol(t)[:3] ** 2
tm0 = brentq(lambda t: (lambda a: a[0] - 0.6 * a[1] - 0.4 * a[2])(ainv(SM, t)), math.log(1e12), math.log(1e15), xtol=1e-13)
print(f'SM (referee): no-threshold m_R = {math.exp(tm0):.6e} GeV (record 4.517990e13); y_t there {SM.sol(tm0)[3]:.6f} (W1 0.458480); '
      f'g3 {SM.sol(tm0)[2]:.6f} (W1 g4 0.568090), g2 {SM.sol(tm0)[1]:.6f} (W1 0.540755)', flush=True)

# ---------------------------------------------------------------- SM embedding from the stabiliser of n_D5
t = C.t; U5 = t @ n5                                   # (21, n)
def null(Mx, tol=1e-9):
    u, s, vt = np.linalg.svd(Mx)
    r = int((s > tol * max(s.max(), 1e-300)).sum())
    return vt[r:].T
gram4 = np.array([[-np.trace(t[a] @ t[b]) for b in range(15)] for a in range(15)])
print(f'su(4) generators orthonormal in the trace form: max off-diagonal/diag spread {np.abs(gram4 - gram4[0, 0] * np.eye(15)).max():.1e}')
X3 = null(U5[:15].T)                                   # su(3): coefficient vectors in su(4)
assert X3.shape[1] == 8, X3.shape
St = null(U5.T)                                        # full stabiliser, 21 -> 12
assert St.shape[1] == 12, St.shape
P = np.eye(21)
for v in list(X3.T):
    w_ = np.zeros(21); w_[:15] = v; P = P - np.outer(w_, w_)
for A in (15, 16, 17):
    e = np.zeros(21); e[A] = 1.0; P = P - np.outer(e, e)
rest = P @ St
u_, s_, _ = np.linalg.svd(rest)
yv = u_[:, 0]                                          # the one remaining direction
tY = np.einsum('a,aij->ij', yv, t)
PP = slice(C.off['P'], C.off['P'] + 8)
ev = np.linalg.eigvalsh(-(tY @ tY)[PP, PP])
tY = tY * (0.5 / math.sqrt(ev.mean()))
t3 = np.einsum('ak,aij->kij', np.vstack([X3, np.zeros((6, 8))]), t)
C3 = -np.einsum('kij,kjl->il', t3, t3); CL = -np.einsum('kij,kjl->il', t[15:18], t[15:18]); CY = -tY @ tY
chk = dict(Y_on_n5=float(np.abs(tY @ n5).max()), su3_on_n5=float(np.abs(t3 @ n5).max()),
           comm_Y_su3=float(max(np.abs(tY @ a - a @ tY).max() for a in t3)),
           C3_eigs=sorted(set(np.round(np.linalg.eigvalsh(C3[:60, :60]), 6).tolist())),
           Y2_eigs_R=sorted(set(np.round(np.linalg.eigvalsh(CY[:60, :60]), 6).tolist())))
print('embedding checks:', chk, flush=True)
def bvec(V):
    """(b1 GUT, b2, b3) of the real subspace with orthonormal columns V (real scalars: b = T/6)"""
    return np.array([0.6 * np.trace(V.T @ CY @ V), np.trace(V.T @ CL @ V) / 3, np.trace(V.T @ C3 @ V) / 8]) / 6.0
# heavy vectors: broken generators; T_i from the adjoint action of the SM generators on them
def vector_T(g):
    gv = np.array([g[{0: '4', 1: 'L', 2: 'R'}[f]] for f in C.factor])
    Mv = (U5 * gv[:, None]) @ (U5 * gv[:, None]).T
    ev, evec = np.linalg.eigh(Mv)
    return ev, evec, gv
# adjoint-action indices of the vector eigenspaces, computed once with W1's matching couplings
ev, evec, gv = vector_T(RG.G0)
vals, cnt = np.unique(np.round(ev[ev > 1e-10 * ev.max()] / ev.max(), 8), return_counts=True)
gen_SM = {'Y': tY, 'L': list(t[15:18]), '3': list(t3)}
def adj_T(vecs):
    """sum over an orthonormal set of broken-generator directions x (coefficients in the canonically normalised basis
    x_A / g_A) of the SM indices: T_i = sum_x sum_{a in G_i} |[t_a, t_x]|^2 / (dim G_i |t_x|^2) in the 21-dim algebra"""
    # work in the coefficient space with the Killing metric of each factor: use the action on the scalar rep and
    # project the commutator back onto the 21 generators with the trace form
    G = np.array([[-np.trace(t[a] @ t[b]) for b in range(21)] for a in range(21)])
    Gi = np.linalg.pinv(G)
    out = np.zeros(3)
    for x in vecs.T:
        tx = np.einsum('a,aij->ij', x, t)
        nx = x @ G @ x
        for i, key in enumerate(('Y', 'L', '3')):
            gens = [gen_SM['Y']] if key == 'Y' else gen_SM[key]
            dimG = len(gens)
            for ta in gens:
                cm = ta @ tx - tx @ ta
                cc = Gi @ np.array([-np.trace(t[b] @ cm) for b in range(21)])
                out[i] += (cc @ G @ cc) / nx / (dimG if key != 'Y' else 1)
    out[0] *= 0.6
    return out
Tvec = {}
for vv, cc in zip(vals, cnt):
    sel = np.where(np.abs(ev / ev.max() - vv) < 1e-6)[0]
    vecs = evec[:, sel]                                    # field-space directions (canonical metric)
    Tvec[int(cc)] = adj_T(vecs / np.linalg.norm(vecs, axis=0))
print('vector multiplets (multiplicity: T1, T2, T3 per multiplet, summed over its real fields):',
      {k: np.round(v, 6).tolist() for k, v in Tvec.items()}, '(expected LQ 6: (1.6, 0, 1); W_R 2: (1.2, 0, 0); Z\' 1: 0)', flush=True)

# ---------------------------------------------------------------- spectrum and m_R(own)
Pidx = list(range(C.off['P'], C.off['P'] + 8))
def spectrum(c, g, v):
    M2 = v * v * np.tensordot(c, E.H5, axes=1)
    Gs = U5.T
    u, s, _ = np.linalg.svd(Gs, full_matrices=False)
    Gb = u[:, s > 1e-9 * s.max()]
    rem = np.concatenate([Gb, n5[:, None], np.eye(n)[:, Pidx]], axis=1)
    q, _ = np.linalg.qr(rem)
    Pc = np.eye(n) - q @ q.T
    uu, ss, _ = np.linalg.svd(Pc)
    Bb = uu[:, ss > 0.5]
    w, V = np.linalg.eigh(Bb.T @ M2 @ Bb)
    # clusters of degenerate masses
    cl = []; i = 0
    while i < len(w):
        j = i + 1
        while j < len(w) and abs(w[j] - w[i]) <= 1e-7 * abs(w[i]) + 1e-12 * abs(w).max():
            j += 1
        Vs = Bb @ V[:, i:j]
        cl.append((float(w[i:j].mean()), j - i, bvec(Vs)))
        i = j
    ev_, evec_, gv_ = vector_T(g)
    mv = ev_ * v * v
    vals_, cnt_ = np.unique(np.round(mv[mv > 1e-10 * mv.max()] / mv.max(), 8), return_counts=True)
    m2v = {int(cc): vv * mv.max() for vv, cc in zip(vals_, cnt_)}
    MWR = math.sqrt(m2v[2])
    return cl, m2v, MWR, Gb.shape[1]
def thresholds(cl, m2v, MWR, lnk=0.0):
    D = np.zeros(3)
    for m2, dim, b in cl:
        D += -b / (2 * PI) * (0.5 * math.log(m2 / MWR ** 2) - lnk)
    for mult, Tm in Tvec.items():
        if not np.any(Tm):
            continue
        D += -Tm / (12 * PI) * (1 - 21 * (0.5 * math.log(m2v[mult] / MWR ** 2) - lnk))
    return D
def mR_own(D, sm=SM, lnk=0.0):
    f = lambda tt: (lambda a: (a[0] - D[0]) - 0.6 * (a[1] - D[1]) - 0.4 * (a[2] - D[2]))(ainv(sm, tt))
    tt = brentq(f, math.log(1e12), math.log(1e15), xtol=1e-13)
    a = ainv(sm, tt)
    return dict(MWR=math.exp(tt - lnk), mu=math.exp(tt), g4=math.sqrt(4 * PI / (a[2] - D[2])), gL=math.sqrt(4 * PI / (a[1] - D[1])),
                yt=float(sm.sol(tt)[3]))

SU = {}
def full_point(case, Lb, detail=False):
    if case not in SU:
        SU[case] = E.run_up(RG.fam0_of(*case))
    su = SU[case]
    gw = E.limit_point(su, Lb, 1e4)
    teval = gw['tstar'] if gw['crossing'] else math.log(RG.MR)
    c = gw['c']; g, fam = su.unpack(su.sol(teval))
    cl, m2v, MWR, nG = spectrum(c, g, gw['v'])
    D = thresholds(cl, m2v, MWR)
    o = mR_own(D)
    rec = dict(Lb=Lb, crossing=gw['crossing'], MWR=gw['MWR'], mR_own=o['MWR'], ratio=o['MWR'] / RG.MR, rho=gw['MWR'] / o['MWR'],
               nG=nG, smin=min(x[0] for x in cl) / MWR ** 2, smax=max(x[0] for x in cl) / MWR ** 2,
               scalon=math.sqrt(8 * gw['B']) * gw['v'] / MWR, rLQ=math.sqrt(m2v[6]) / MWR, rZp=math.sqrt(m2v[1]) / MWR,
               bsum=sum(x[2] * 1 for x in cl).tolist() if False else np.sum([x[2] for x in cl], axis=0).tolist())
    # own band: u_spec (couplings run to mu = v) and u_match (kappa = 1/2, 2)
    tv = min(max(math.log(gw['v']), gw['sd'].t[-1]), gw['sd'].t[0])
    cv = gw['sd'].sol(tv); gvv, _ = su.unpack(su.sol(tv))
    clv, m2vv, MWRv, _ = spectrum(cv, gvv, gw['v'])
    u_spec = abs(math.log(mR_own(thresholds(clv, m2vv, MWRv))['MWR'] / o['MWR']))
    u_match = max(abs(math.log(mR_own(thresholds(cl, m2v, MWR, math.log(k)), lnk=math.log(k))['MWR'] / o['MWR'])) for k in (0.5, 2.0))
    rec.update(u_spec=u_spec, u_match=u_match, u=u_spec + u_match)
    # self-consistent rematch at mu_m = m_R(own)
    mu_m = o['mu']
    su_m = E.run_up(RG.fam0_of(case[0], case[1], y3=o['yt']), g0={'4': o['g4'], 'L': o['gL'], 'R': o['gL']}, mlow=mu_m)
    gw2 = E.limit_point(su_m, Lb, 1e4, t_match=math.log(mu_m))
    rec.update(crossing_re=gw2['crossing'], MWR_re=gw2['MWR'], rho_re=gw2['MWR'] / o['MWR'], mustar_re=gw2.get('mustar'),
               B_re=gw2['B'], mu_m=mu_m)
    return rec

GLC = RG.NOTES / 'gl_mechanisms_2026-11-06' / 'glc'
glc = json.load(open(GLC / 'c3_out' / 'c3_all.json'))
def glc_pt(case, Lb):
    best = None
    for p in glc['points']:
        if tuple(p['case']) == case and abs(p['Lb'] / Lb - 1) < 1e-3:
            best = p
    return best
out = {}
for case, Lc, Lsc in (((1e-5, 'H'), 9.824818e15, 7.094320e15), ((0.5681, 'D'), 1.178710e16, 8.584879e15)):
    print(f'\ncase {case}', flush=True)
    for lab, Lb in (('centre', Lc), ('Lambda_b^sc (GL-C)', Lsc)):
        r = full_point(case, Lb)
        gp = glc_pt(case, Lb)
        ref = f"GL-C m_R(own) {gp['mR_own']:.5e}, rho' {gp['rho_re']:.4f}, u {gp['u']:.4f}" if gp else 'GL-C: see R8'
        print(f"  {lab}: Lb {Lb:.5e}: M_WR {r['MWR']:.5e} (crossing {r['crossing']}); m_R(own) {r['mR_own']:.5e} = {r['ratio']:.4f} m_R; "
              f"rho {r['rho']:.4f}; rho' {r['rho_re']:.5f} (crossing after rematch {r['crossing_re']}); u {r['u']:.4f} "
              f"(spec {r['u_spec']:.4f}, match {r['u_match']:.4f}); [{ref}]", flush=True)
        print(f"     spectrum: heavy scalars {math.sqrt(r['smin']):.3f}-{math.sqrt(r['smax']):.3f} M_WR, scalon {r['scalon']:.3f}, "
              f"LQ {r['rLQ']:.4f}, Z' {r['rZp']:.4f} M_WR; Goldstones {r['nG']}; b-sum of heavy Delta states {np.round(r['bsum'], 4).tolist()}", flush=True)
        out[f'{case}|{lab}'] = r
    # the crossing edge after the rematch: bisection on crossing_re
    lo, hi = math.log(Lsc), math.log(Lc)
    assert not full_point(case, math.exp(lo))['crossing_re'] and full_point(case, math.exp(hi))['crossing_re']
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if full_point(case, math.exp(mid))['crossing_re']:
            hi = mid
        else:
            lo = mid
        if hi - lo < 2e-6:
            break
    r = full_point(case, math.exp(hi))
    rl = full_point(case, math.exp(lo))
    print(f"  rematched crossing edge (mu*' = mu_m): Lb {math.exp(hi):.5e}: rho' {r['rho_re']:.5f} (crossing {r['crossing_re']}, mu*' "
          f"{r['mustar_re']:.5e} vs mu_m {r['mu_m']:.5e}); just below: rho' {rl['rho_re']:.5f} (crossing {rl['crossing_re']}); "
          f"u {r['u']:.4f}; |ln rho'| = {abs(math.log(r['rho_re'])):.4f} -> {'INSIDE' if abs(math.log(r['rho_re'])) <= r['u'] else 'outside'} the own band; "
          f"M1 lower edge of C1 (matching at m_R): see GL-C R2; {time.time() - t0:.0f} s", flush=True)
    out[f'{case}|edge'] = r
json.dump(out, open(pathlib.Path(__file__).resolve().parent / 'ref_c3_output.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s')
