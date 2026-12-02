"""dt3a_run.py -- T3 stage A of the frozen protocol RESULTS_2026-09-25_T3A_principles_for_n.md (prefix 4e998f61...59f9):
principles that could fix n = y_nu^2/y_t^2 before M_t and M_h are seen. Nothing here calls Test M's solver or outputs
M_t or M_h.

(a1) the Clebsch structure on H_F; (a2) the Dabrowski-Sitarz Hodge condition on the reading-A D_F (Euclidean form
D_E = chi_- D_L, with and without the Majorana block, algebras A_PS and A_SM); (i) the asymptotic-safety fixed-point
relations; (ii) the first-order equalizer as a function of the admixture r; (iii) n_btau = (y_tau/y_b)^2 at m_R.

Usage (Codex 3.12 runtime, PYTHONIOENCODING=utf-8):  python dt3a_run.py > ../results/dt3a_run_runN_output.txt
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T3A', imports=['pt_engine.py', 'jl_common.py', 'dt_fin.py'])
import math, json, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
import pt_engine as E

say = D.say
T0 = time.time()
rec = dict(controls={})
ZETA3 = 1.2020569031595942

# ======================================================================================================================
# (i) the asymptotic-safety relations (analytic; checked numerically)
# ======================================================================================================================
say('\n================ (i) asymptotic-safety fixed-point relations ================')


def fp_solve(G, Fy, mode):
    """interacting fixed points of the one-loop PS Yukawa system with a universal gravity term -f_y y:
    (9/2)T + N = G + Fy ; 3T + (5/2)N + F/2 = G + Fy ; 4F + 2N = G + Fy  (mode 'all')."""
    A = np.array([[4.5, 1.0, 0.0], [3.0, 2.5, 0.5], [0.0, 2.0, 4.0]])
    b = np.full(3, G + Fy)
    T, N, F = np.linalg.solve(A, b)
    return T, N, F


rows = []
for G in (2.0, 3.7, 5.0):
    for Fy in (-3.0, -1.0, 0.5):
        T, N, F = fp_solve(G, Fy, 'all')
        rows.append((G, Fy, T, N / T, F / T))
        say('  G = %.2f, 16pi^2 f_y = %+.2f: T* = %.5f, N*/T* = %.12f, F*/T* = %.12f' % (G, Fy, T, N / T, F / T))
ratios = np.array([[r[3], r[4]] for r in rows])
ok_i = bool(np.max(np.abs(ratios[:, 0] - 15 / 22)) < 1e-12 and np.max(np.abs(ratios[:, 1] - 21 / 22)) < 1e-12)
say('  n_k = 15/22 = %.12f and F/T = 21/22 = %.12f at every (G, f_y): %s' % (15 / 22, 21 / 22, ok_i))
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
yk = MP['central']['y_ktr']
Tk, Nk, Fk = yk[3] ** 2, yk[4] ** 2, yk[5] ** 2
Gk = 45 / 4 * yk[0] ** 2 + 9 / 4 * yk[1] ** 2 + 9 / 4 * yk[2] ** 2
fy_M = (4.5 * Tk + Nk - Gk)
say('  Test M central at k_tr: T = %.5f, N = %.5f, F = %.5f, G = %.5f -> implied 16pi^2 f_y (top at a FP) = %+.4f '
    '(f_y = %+.5f); Test M has n_k = %.4f and F/(3T) = %.4f, so the (i-b) relation n_k = 1 - F/(3T) = %+.4f there'
    % (Tk, Nk, Fk, Gk, fy_M, fy_M * E.K1, Nk / Tk, Fk / (3 * Tk), 1 - Fk / (3 * Tk)))
# the SM analogue at the reduced Planck mass
c = E.buttazzo_couplings(E.INPUTS['Mt'], E.INPUTS['Mh'], E.INPUTS['alphas'], E.INPUTS['MW'])
sm = E.integrate(E.sm_rhs, math.log(E.INPUTS['Mt']), math.log(E.MPL_RED), [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']],
                 args=(3, False))
g1, g2, g3, yt, lam = sm.y[:, -1]
fy_SM = 4.5 * yt ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2 - 17 / 20 * g1 ** 2
say('  SM at M_Pl_red (3 loops): y_t = %.5f, g3 = %.5f, g2 = %.5f, g1 = %.5f -> 16pi^2 f_y for a top fixed point = %+.4f '
    '(f_y = %+.5f)' % (yt, g3, g2, g1, fy_SM, fy_SM * E.K1))
rec['i'] = dict(check_ratios=ok_i, n_k=15 / 22, F_over_T=21 / 22, implied_fy_testM=fy_M * E.K1, implied_fy_SM=fy_SM * E.K1,
                testM_relation_value=1 - Fk / (3 * Tk), label_ia='FIXES n_k = 15/22 +- 0.05 (and F/T = 21/22)',
                label_ib='FIXES by the condition n_k = 1 - F/(3T) at k_tr with the neutrino target')

# ======================================================================================================================
# (iii) n_btau: y_tau / y_b at m_R under a common admixture
# ======================================================================================================================
say('\n================ (iii) y_tau / y_b at m_R ================')


def qcd_coeffs(nf):
    b0 = (11 - 2 * nf / 3) / 4
    b1 = (102 - 38 * nf / 3) / 16
    b2 = (2857 / 2 - 5033 * nf / 18 + 325 * nf ** 2 / 54) / 64
    g0 = 1.0
    g1 = (202 / 3 - 20 * nf / 9) / 16
    g2 = (1249 + (-2216 / 27 - 160 * ZETA3 / 3) * nf - 140 * nf ** 2 / 81) / 64
    return (b0, b1, b2), (g0, g1, g2)


def run_qcd(a0, lnmu2_0, lnmu2_1, loops, nf=5):
    """a = alpha_s/pi and ln m from lnmu2_0 to lnmu2_1 (ln mu^2)."""
    (b0, b1, b2), (g0, g1, g2) = qcd_coeffs(nf)
    bb = [b0, b1, b2][:loops]
    gg = [g0, g1, g2][:loops]

    def rhs(L, y):
        a = y[0]
        da = -sum(bk * a ** (k + 2) for k, bk in enumerate(bb))
        dlnm = -sum(gk * a ** (k + 1) for k, gk in enumerate(gg))
        return [da, dlnm]
    s = solve_ivp(rhs, (lnmu2_0, lnmu2_1), [a0, 0.0], method='DOP853', rtol=1e-12, atol=1e-14)
    return s.y[0, -1], s.y[1, -1]


def mb_at(mu, mbmb, alphas_MZ, loops):
    """MS-bar m_b(mu) from m_b(m_b), 5 flavours, alpha_s(M_Z)."""
    MZ = E.INPUTS['MZ']
    a_mb, _ = run_qcd(alphas_MZ / math.pi, 2 * math.log(MZ), 2 * math.log(mbmb), loops)
    a_mu, dlnm = run_qcd(a_mb, 2 * math.log(mbmb), 2 * math.log(mu), loops)
    return mbmb * math.exp(dlnm), a_mb * math.pi


MBMB, MTAU_MZ, MTAU_POLE = 4.183, 1.74624, 1.77693
ALPHA_EM_MZ = 1 / 127.95


def n_btau(mbmb=MBMB, alphas=E.INPUTS['alphas'], loops=3, mR=4.431e13, mtau_fac=1.0, log=None):
    Mt = E.INPUTS['Mt']
    mbMZ, a_mb = mb_at(E.INPUTS['MZ'], mbmb, alphas, loops)
    mbMt, _ = mb_at(Mt, mbmb, alphas, loops)
    mtauMt = MTAU_MZ * mtau_fac * math.exp(-3 * ALPHA_EM_MZ / (2 * math.pi) * math.log(Mt / E.INPUTS['MZ']))
    v = E.V_EW
    yb0, ytau0 = math.sqrt(2) * mbMt / v, math.sqrt(2) * mtauMt / v
    cc = E.buttazzo_couplings(Mt, E.INPUTS['Mh'], alphas, E.INPUTS['MW'])
    s = E.integrate(E.sm_rhs, math.log(Mt), math.log(mR), [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam'], yb0, ytau0],
                    args=(2, False, True))
    yb, ytau = s.y[5, -1], s.y[6, -1]
    out = dict(mb_MZ=mbMZ, alphas_mb=a_mb, mb_Mt=mbMt, mtau_Mt=mtauMt, ratio_Mt=mtauMt / mbMt, yb_mR=yb, ytau_mR=ytau,
               ratio_mR=ytau / yb, n=(ytau / yb) ** 2)
    if log:
        log('  m_b(m_b) %.4f, alpha_s(M_Z) %.4f, QCD %d loops, m_R %.3e, m_tau x %.2f: m_b(M_Z) = %.4f, alpha_s(m_b) = %.4f, '
            'm_b(M_t) = %.4f, m_tau(M_t) = %.5f ; y_tau/y_b: %.4f at M_t -> %.4f at m_R ; n_btau = %.4f'
            % (mbmb, alphas, loops, mR, mtau_fac, mbMZ, a_mb, mbMt, mtauMt, out['ratio_Mt'], out['ratio_mR'], out['n']))
    return out


cen = n_btau(log=say)
# K-A3
ka3 = dict(mb_MZ=cen['mb_MZ'], alphas_mb=cen['alphas_mb'],
           ok=bool(abs(cen['mb_MZ'] - 2.86) < 0.05 and abs(cen['alphas_mb'] - 0.225) < 0.005))
rec['controls']['K-A3'] = ka3
say('K-A3: m_b(M_Z) = %.4f (literature 2.86), alpha_s(m_b) = %.4f (0.225) -> %s'
    % (cen['mb_MZ'], cen['alphas_mb'], 'PASS' if ka3['ok'] else 'FAIL'))
# m_tau cross-check against the pole mass (one-loop QED): m(m) = M (1 - alpha/pi), then QED running to M_Z
a_em0 = 1 / 137.036
mtau_mt = MTAU_POLE * (1 - a_em0 / math.pi)
mtau_MZ_est = mtau_mt * (E.INPUTS['MZ'] / MTAU_POLE) ** (-3 * a_em0 / (2 * math.pi))
say('  m_tau cross-check: one-loop QED from the pole mass gives m_tau(M_Z) ~ %.5f GeV (input 1.74624)' % mtau_MZ_est)
var = {}
for (lab, kw) in (('mb+', dict(mbmb=MBMB + 0.007)), ('mb-', dict(mbmb=MBMB - 0.007)),
                  ('as+', dict(alphas=E.INPUTS['alphas'] + 0.0009)), ('as-', dict(alphas=E.INPUTS['alphas'] - 0.0009)),
                  ('qcd2', dict(loops=2)), ('qcd1', dict(loops=1)), ('mRx3', dict(mR=3 * 4.431e13)),
                  ('mR/3', dict(mR=4.431e13 / 3)), ('mtau+1%', dict(mtau_fac=1.01)), ('mtau-1%', dict(mtau_fac=0.99))):
    var[lab] = n_btau(log=say, **kw)
dn = max(abs(v['n'] - cen['n']) for v in var.values())
say('(iii) n_btau = %.4f +- %.4f (largest shift: %s) ; r = (1 - sqrt n)/(3 + sqrt n) = %+.5f'
    % (cen['n'], dn, max(var, key=lambda k: abs(var[k]['n'] - cen['n'])),
       (1 - math.sqrt(cen['n'])) / (3 + math.sqrt(cen['n']))))
rec['iii'] = dict(central=cen, variants=var, n=cen['n'], dn=dn, label='FIXES n_btau = %.4f +- %.4f' % (cen['n'], dn))

# ======================================================================================================================
# the finite geometry: (a1) Clebsch, (a2) Hodge, (ii) equalizer
# ======================================================================================================================
say('\nloading the reading-A finite geometry (fst_check2/3 print their own lines) ...')
import dt_fin as FN
F3 = FN.F3
N = FN.N
say('loaded, %.0f s since start' % (time.time() - T0))

# (a1) Clebsch
Z1 = FN.dirac(np.eye(4), 0, 0)
Z15 = FN.dirac(np.diag([1, 1, 1, -3.0]), 0, 0)
ent = lambda Z, I: complex(FN.psiL(I, 0).conj() @ Z @ FN.psiR(I, 0))
cl1 = ent(Z1, 3) / ent(Z1, 0)
cl15 = ent(Z15, 3) / ent(Z15, 0)
ka1 = dict(ratio_122=cl1, ratio_15=cl15, ok=bool(abs(cl1 - 1) < 1e-12 and abs(cl15 + 3) < 1e-12))
rec['controls']['K-A1'] = ka1
say('K-A1: lepton/quark Dirac entry ratio: (1,2,2) %s, (15,2,2)_{B-L} %s -> %s'
    % (np.round(cl1, 12), np.round(cl15, 12), 'PASS' if ka1['ok'] else 'FAIL'))
rs = {}
for (lab, n) in (('n*', MP['central']['n']), ('n_k', MP['central']['n_k'])):
    sq = math.sqrt(n)
    rs[lab] = dict(n=n, r_plus=(1 - sq) / (3 + sq), r_minus=(1 + sq) / (3 - sq))
    say('  %s = %.5f: r = %+.5f (y_nu/y_t = +sqrt n) or r = %+.5f (y_nu/y_t = -sqrt n)'
        % (lab, n, rs[lab]['r_plus'], rs[lab]['r_minus']))
rec['a1'] = rs

# the algebras
piA = list(F3.piA)                                           # 40 real basis elements of pi_CC(A_F)
opp = F3.opp if hasattr(F3, 'opp') else FN.F['F2'].opp
piAo = [opp(b) for b in piA]


def equalizer_basis(Dm):
    rows = []
    for a in piA:
        Da = Dm @ a - a @ Dm
        rows.append(np.concatenate([(Da @ bo - bo @ Da).ravel() for bo in piAo]))
    Mx = np.array(rows).T
    Mr = np.vstack([Mx.real, Mx.imag])
    # thin SVD (run 1 used scipy null_space, whose full-matrices SVD of an 81920 x 40 matrix overflows LAPACK indexing)
    u_, s_, vt_ = np.linalg.svd(Mr, full_matrices=False)
    rank = int(np.sum(s_ > 1e-9 * max(1.0, s_[0])))
    return vt_[rank:].T                                     # 40 x k real coefficient vectors


# K-A4: fst_check3's equalizer dimensions
l_rank2 = F3.l_rank2
D_rank2 = F3.majorana_on(l_rank2)
ka4 = dict(segre=equalizer_basis(F3.D_maj).shape[1], rank2=equalizer_basis(D_rank2).shape[1],
           dirac=equalizer_basis(F3.D_dir).shape[1])
ka4['ok'] = bool(ka4['segre'] == 24 and ka4['rank2'] == 13 and ka4['dirac'] == 40)
rec['controls']['K-A4'] = ka4
say('K-A4: equalizer dims Segre %d (24), rank two %d (13), Dirac only %d (40) -> %s'
    % (ka4['segre'], ka4['rank2'], ka4['dirac'], 'PASS' if ka4['ok'] else 'FAIL'))
XSM = equalizer_basis(F3.D_maj)
ASM = [sum(x[k] * piA[k] for k in range(40)) for x in XSM.T]
APS = piA


def DF_of(ru, rd, f, yu=1.0, yd=0.37):
    DL = yu * FN.dirac(np.diag([1 + ru, 1 + ru, 1 + ru, 1 - 3 * ru]), 0, 0) \
        + yd * FN.dirac(np.diag([1 + rd, 1 + rd, 1 + rd, 1 - 3 * rd]), 1, 1) + f * FN.D_MAJ
    return DL, FN.beta @ DL                                   # Krein form and Euclidean form D_E = chi_- D_L


def commutant(gens, tol=1e-9):
    """basis (rows, vec) of {T : [T, g] = 0 for all g} via the null space of sum_g ad_g^+ ad_g."""
    n = N
    I = np.eye(n)
    M = np.zeros((n * n, n * n), complex)
    A1 = np.zeros((n, n), complex)
    A2 = np.zeros((n, n), complex)
    for g in gens:
        A1 += g.conj().T @ g
        A2 += np.conj(g) @ g.T
        M -= np.kron(g.conj().T, g.T) + np.kron(g, np.conj(g))
    M += np.kron(A1, I) + np.kron(I, A2)
    M = (M + M.conj().T) / 2
    w, V = np.linalg.eigh(M)
    k = int(np.sum(w < tol * max(1.0, w[-1])))
    return V[:, :k].T                                         # rows: vec(T) (row-major), orthonormal


def span_rank(rows, tol=1e-8):
    if len(rows) == 0:
        return 0
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


def hodge(Dm, Abasis):
    """Cl_D(A)' = J Cl_D(A) J^-1 ? For a *-closed generating set, Cl = S'' and Cl' = S'."""
    S = list(Abasis) + [Dm @ a - a @ Dm for a in Abasis]
    Sp = commutant(S)                                         # Cl'
    Spp = commutant([r.reshape(N, N) for r in Sp])            # Cl = S''
    JCl = [FN.Jc(r.reshape(N, N)).ravel() for r in Spp]
    dS, dC = Sp.shape[0], Spp.shape[0]
    both = span_rank(list(Sp) + JCl)
    ok = (dS == dC) and both == dS
    return ok, dS, dC


# the reference D_F must satisfy the order-one type identities used in the control? (recorded only)
grid = [-1.0, -0.5, -0.3, -0.0584, 0.0, 0.2, 1 / 3, 0.6, 1.0, 1.2835, 2.0]
say('\n================ (a2) Hodge condition (Euclidean form D_E = chi_- D_L) ================')
hod = []
t1 = time.time()
for alg_name, Ab in (('A_SM', ASM), ('A_PS', APS)):
    for f in (0.0, 0.7):
        allowed = []
        for ru in grid:
            for rd in grid:
                DL, DE = DF_of(ru, rd, f)
                ok, dS, dC = hodge(DE, Ab)
                hod.append(dict(alg=alg_name, f=f, ru=ru, rd=rd, holds=ok, dim_comm=dS, dim_alg=dC))
                if ok:
                    allowed.append((ru, rd))
        say('  %s, f = %.1f: Hodge holds at %d of %d grid points' % (alg_name, f, len(allowed), len(grid) ** 2))
say('  (%.0f s)' % (time.time() - t1))


def holds(alg, f, ru, rd):
    return [h for h in hod if h['alg'] == alg and h['f'] == f and h['ru'] == ru and h['rd'] == rd][0]['holds']


bad = {-1.0, 0.0, 1 / 3, 1.0}
ds_pred = lambda ru, rd: (ru not in bad) and (rd not in bad)
ctrl = all(holds('A_SM', 0.0, ru, rd) == ds_pred(ru, rd) for ru in grid for rd in grid)
rec['controls']['K-A2'] = dict(ok=bool(ctrl))
say('K-A2 (DS control: A_SM, f = 0 holds iff r_u, r_d not in {-1, 0, 1/3, 1}): %s' % ('PASS' if ctrl else 'FAIL'))
for alg in ('A_SM', 'A_PS'):
    for f in (0.0, 0.7):
        tab = ['%+6.3f: ' % ru + ''.join('+' if holds(alg, f, ru, rd) else '.' for rd in grid) for ru in grid]
        say('  %s f = %.1f (rows r_u, columns r_d = %s):' % (alg, f, ' '.join('%.3g' % x for x in grid)))
        for t in tab:
            say('     ' + t)
maj_changes = sum(1 for ru in grid for rd in grid if holds('A_SM', 0.0, ru, rd) != holds('A_SM', 0.7, ru, rd))
n1_excluded = all(not holds(a, f, 0.0, rd) for a in ('A_SM', 'A_PS') for f in (0.0, 0.7) for rd in grid) and \
    all(not holds(a, f, 1.0, rd) for a in ('A_SM', 'A_PS') for f in (0.0, 0.7) for rd in grid)
say('  the Majorana block changes the A_SM result at %d of %d grid points ; n = 1 (r_u in {0, 1}) excluded everywhere: %s'
    % (maj_changes, len(grid) ** 2, n1_excluded))
dims = sorted(set((h['alg'], h['f'], h['dim_comm'], h['dim_alg']) for h in hod))
say('  (commutant, algebra) dimensions seen: %s' % dims)
rec['a2'] = dict(rows=hod, majorana_changes=maj_changes, n1_excluded=n1_excluded, dims=dims)

# (ii) the equalizer as a function of r
say('\n================ (ii) first-order equalizer against the admixture r ================')
eq = []
for f in (0.0, 0.7):
    for mode in ('rd=ru', 'rd=0'):
        line = []
        for ru in grid:
            rd = ru if mode == 'rd=ru' else 0.0
            DL, DE = DF_of(ru, rd, f)
            k = equalizer_basis(DL).shape[1]
            eq.append(dict(f=f, mode=mode, ru=ru, rd=rd, dim=k))
            line.append(k)
        say('  f = %.1f, %s: equalizer dims over r_u = %s: %s' % (f, mode, [round(x, 4) for x in grid], line))
rec['ii'] = dict(rows=eq)

say('\n================ labels (protocol section 2) ================')
say('(i-a) FIXES n_k = 15/22 = %.5f +- 0.05 at k_tr (and F/T = 21/22)' % (15 / 22))
say('(i-b) FIXES by the condition n_k = 1 - F/(3T) at k_tr with m_nu3 = 0.050 eV (solved in stage B)')
say('(ii) see the equalizer and Hodge tables above; the label is written in the results')
say('(iii) FIXES n_btau = %.4f +- %.4f' % (cen['n'], dn))
D.save_json('dt3a_run.json', rec)
say('\nSUMMARY T3A: controls %s ; time %.0f s' % ({k: v.get('ok') for k, v in rec['controls'].items()}, time.time() - T0))
