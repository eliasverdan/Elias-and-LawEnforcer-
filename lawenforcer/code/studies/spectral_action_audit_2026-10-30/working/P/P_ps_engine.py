"""
Auditor P: independent Pati-Salam (SU(4) x SU(2)_L x SU(2)_R) + SM engine, written from scratch.

Reduced coupling set (as the record's protocols state it, A.1 of RESULTS_2026-09-24_predictive_tests.md):
  PS: g4, gL, gR, yt, ynu, f, lh, lhs, ls   with V4 = (lh h^4 + 2 lhs h^2 s^2 + ls s^4)/4,
      L_Y = -yt q h~ t - ynu l h~ N - (f/2) s N N + h.c.
One-loop scalar/Yukawa betas derived by the auditor from 16pi^2 dV/dt = (1/2) STr M^4 + anomalous dims
(see P_report.txt for the derivation); two-loop gauge from the general Machacek-Vaughn formula, coded here
for an arbitrary list of multiplets and checked against the SM coefficient table (control).
SM phase: P_sm_rge.beta_sm (2-loop default; 3-loop optional).
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve, brentq
import P_sm_rge as SM

K = 1.0 / (16.0 * math.pi ** 2)
PI = math.pi

# ---------------------------------------------------------------- general gauge coefficients
# irreps: name -> (dim, Dynkin index T, Casimir C2)
REPS = {
    'SU4': {'1': (1, 0, 0), '4': (4, 0.5, 15 / 8), '4b': (4, 0.5, 15 / 8), '6': (6, 1.0, 5 / 2),
            '10': (10, 3.0, 9 / 2), '15': (15, 4.0, 4.0)},
    'SU3': {'1': (1, 0, 0), '3': (3, 0.5, 4 / 3), '3b': (3, 0.5, 4 / 3)},
    'SU2': {'1': (1, 0, 0), '2': (2, 0.5, 3 / 4), '3': (3, 2.0, 2.0)},
}
CADJ = {'SU4': 4.0, 'SU3': 3.0, 'SU2': 2.0, 'U1': 0.0}


def rep_data(group, r):
    if group == 'U1':          # r = hypercharge Y; GUT normalisation 3/5 Y^2
        return (1, 0.6 * r * r, 0.6 * r * r)
    return REPS[group][r]


def gauge_coeffs(groups, fermions, scalars):
    """groups: list of group names; fermions: list of (reps tuple, multiplicity) of Weyl multiplets;
    scalars: list of (reps tuple, multiplicity) of COMPLEX multiplets (use 0.5 for a real multiplet).
    b_a  = -11/3 C(G_a) + 2/3 sum_F S_a(F) + 1/3 sum_S S_a(S)
    b_ab = delta_ab [-34/3 C(G_a)^2] + sum_F S_a(F)[2 C_b(F) + delta_ab 10/3 C(G_a)]
                                     + sum_S S_a(S)[4 C_b(S) + delta_ab 2/3 C(G_a)]"""
    n = len(groups)
    b = np.array([-11.0 / 3.0 * CADJ[g] for g in groups])
    B = np.diag([-34.0 / 3.0 * CADJ[g] ** 2 for g in groups])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for reps, mult in lst:
            data = [rep_data(groups[a], reps[a]) for a in range(n)]
            dims = [d[0] for d in data]
            for a in range(n):
                Sa = data[a][1] * np.prod([dims[c] for c in range(n) if c != a])
                if kind == 'F':
                    b[a] += mult * 2.0 / 3.0 * Sa
                    B[a, a] += mult * 10.0 / 3.0 * CADJ[groups[a]] * Sa
                    for c in range(n):
                        B[a, c] += mult * 2.0 * data[c][2] * Sa
                else:
                    b[a] += mult * 1.0 / 3.0 * Sa
                    B[a, a] += mult * 2.0 / 3.0 * CADJ[groups[a]] * Sa
                    for c in range(n):
                        B[a, c] += mult * 4.0 * data[c][2] * Sa
    return b, B


def sm_control():
    """Control: the general code must give the SM (41/10, -19/6, -7) and the SM 2-loop matrix."""
    g = ['U1', 'SU2', 'SU3']
    fam = [((1 / 6, '2', '3'), 1), ((-2 / 3, '1', '3b'), 1), ((1 / 3, '1', '3b'), 1),
           ((-1 / 2, '2', '1'), 1), ((1.0, '1', '1'), 1)]
    ferm = [(r, 3 * m) for r, m in fam]
    scal = [((1 / 2, '2', '1'), 1)]
    return gauge_coeffs(g, ferm, scal)


PS = ['SU4', 'SU2', 'SU2']
FERM_PS = [(('4', '2', '1'), 3), (('4b', '1', '2'), 3)]
CONTENT = {
    'composite': [(('1', '2', '2'), 1), (('4', '1', '2'), 1)],
    'LRT': [(('1', '2', '2'), 1), (('4', '1', '2'), 1), (('4', '2', '1'), 1), (('1', '1', '3'), 0.5),
            (('1', '3', '1'), 0.5)],
    'LR0': [(('1', '2', '2'), 1), (('4', '1', '2'), 1), (('4', '2', '1'), 1)],
}
COEF = {k: gauge_coeffs(PS, FERM_PS, v) for k, v in CONTENT.items()}

# s = radial mode of Delta in (4,1,2): C2(s) = 15/8 g4^2 + 3/4 gR^2; vector masses from <Delta_nu> = s/sqrt2:
# W_R^+- : gR^2 s^2/4 (x2), leptoquarks g4^2 s^2/4 (x6), Z': s^2 (gR^2/4 + 3 g4^2/8)  ->  box coefficients below.


def ps_beta(t, y, coef, gauge_loops=2, has_s=True, has_N=True):
    g4, gL, gR, yt, yn, f, lh, lhs, ls = y
    if not has_N:
        yn = 0.0
    if not (has_N and has_s):
        f = 0.0
    if not has_s:
        lhs = 0.0
        ls = 0.0
    G4, GL, GR, T, N, F = g4 * g4, gL * gL, gR * gR, yt * yt, yn * yn, f * f
    b, B = coef
    Gv = np.array([G4, GL, GR])
    dg = K * b * np.array([g4, gL, gR]) ** 3
    if gauge_loops >= 2:
        yuk = 1.5 * T + 0.5 * N
        dg = dg + K * K * np.array([g4, gL, gR]) ** 3 * (B @ Gv - yuk)
    gq = 45.0 / 4.0 * G4 + 9.0 / 4.0 * GL + 9.0 / 4.0 * GR
    dyt = K * yt * (4.5 * T + N - gq)
    dyn = K * yn * (2.5 * N + 3.0 * T + 0.5 * F - gq) if has_N else 0.0
    df = K * f * (4.0 * F + 2.0 * N - 45.0 / 4.0 * G4 - 4.5 * GR) if (has_N and has_s) else 0.0
    C2h = 0.75 * (GL + GR)
    C2s = 15.0 / 8.0 * G4 + 0.75 * GR
    boxh = 3.0 / 8.0 * (2 * GL * GL + 2 * GR * GR + (GL + GR) ** 2)
    dlh = K * (24 * lh * lh + 2 * lhs * lhs + 4 * lh * (3 * T + N) - 12 * lh * C2h - 6 * T * T - 2 * N * N + boxh)
    if has_s:
        dlhs = K * (lhs * (12 * lh + 8 * lhs + 6 * ls) + lhs * (6 * T + 2 * N + 2 * F) - 6 * lhs * (C2h + C2s)
                    - 4 * F * N + 9.0 / 8.0 * GR * GR)
        dls = K * (18 * ls * ls + 8 * lhs * lhs + 4 * F * ls - 12 * C2s * ls - 4 * F * F
                   + 99.0 / 32.0 * G4 * G4 + 9.0 / 8.0 * G4 * GR + 9.0 / 8.0 * GR * GR)
    else:
        dlhs = dls = 0.0
    return [dg[0], dg[1], dg[2], dyt, dyn, df, dlh, dlhs, dls]


def ivp(fun, t0, t1, y0, args=(), dense=False):
    s = solve_ivp(fun, (t0, t1), list(y0), args=args, method='DOP853', rtol=1e-10, atol=1e-12,
                  dense_output=dense)
    if not s.success:
        raise RuntimeError(s.message)
    return s


def match(yps):
    """Tree matching at the PS scale: 1/g1^2 = (3/5)/gR^2 + (2/5)/g4^2, g2 = gL, g3 = g4; yt continuous;
    lambda = lh - lhs^2/ls (singlet removed)."""
    g4, gL, gR, yt = yps[0], yps[1], yps[2], yps[3]
    g1 = 1.0 / math.sqrt(0.6 / gR ** 2 + 0.4 / g4 ** 2)
    lam = yps[6] - yps[7] ** 2 / yps[8]
    return [g1, gL, g4, yt, lam]


# ---------------------------------------------------------------- inputs (PDG 2024 as in the protocols)
MT_IN, MH_IN, AS_IN, MW_IN, MZ_IN = 172.57, 125.20, 0.1180, 80.3692, 91.1880
MPL_RED = 2.435e18


def targets(Mt=MT_IN, a3=AS_IN):
    c = SM.couplings_at_mt(Mt=Mt, Mh=MH_IN, a3=a3, MW=MW_IN)
    return np.array([4 * PI / c[0] ** 2, 4 * PI / c[1] ** 2, 4 * PI / c[2] ** 2])


def invert(lam, yt, a3=AS_IN):
    """Inverse of Buttazzo (55), (57)."""
    Mt = 173.34 + (yt - 0.93690 + 0.00042 * (a3 - 0.1184) / 0.0007) / 0.00556
    Mh = 125.15 + (lam - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206
    return Mh, Mt


def bc_spectral(g, n, gS=None):
    """Test A boundary relations at Lambda (protocol A.1).  gS: spectral g (finite-Higgs hybrid), default g."""
    if gS is None:
        gS = g
    yt = 2 * gS / math.sqrt(3 + n)
    return [yt, math.sqrt(n) * yt, 2 * gS,
            4 * gS * gS * (3 + n * n) / (3 + n) ** 2, 8 * gS * gS * n / (3 + n), 8 * gS * gS]


def down(tL, gauge_L, yuk_quart_L, tR, content='composite', gauge_loops=2, sm_loops=2, t_end=None,
         dense=False):
    """Run PS from tL to tR (all fields), match, SM to t_end (default ln MT_IN)."""
    y0 = list(gauge_L) + list(yuk_quart_L)
    ps = ivp(ps_beta, tL, tR, y0, args=(COEF[content], gauge_loops), dense=dense)
    yps = ps.y[:, -1]
    ysm0 = match(yps)
    if t_end is None:
        t_end = math.log(MT_IN)
    sm = solve_ivp(lambda t, y: SM.beta_sm(t, y, sm_loops), (tR, t_end), ysm0, method='DOP853', rtol=1e-10,
                   atol=1e-12, dense_output=dense)
    return ps, yps, sm


# ---------------------------------------------------------------- Test A
def testA_residual(x, n, content='composite', gauge_loops=2, sm_loops=2, tgt=None, mt_eval=MT_IN):
    tR, u, aU = x
    g = math.sqrt(4 * PI / aU)
    ps, yps, sm = down(tR + u, [g, g, g], bc_spectral(g, n), tR, content, gauge_loops, sm_loops,
                       t_end=math.log(mt_eval))
    gs = sm.y[:3, -1]
    return 4 * PI / gs ** 2 - (targets() if tgt is None else tgt)


def one_loop_guess(content='composite'):
    a = targets()
    bsm = np.array([41 / 10, -19 / 6, -7.0])
    b4, bL, bR = COEF[content][0]
    t0 = math.log(MT_IN)
    # unknowns s = ln(mR/Mt), u = ln(Lambda/mR), aU :
    # a3 - b3 s/2pi - b4 u/2pi = aU ; a2 - b2 s/2pi - bL u/2pi = aU ;
    # (5/3 a1 - 2/3 a3) - (5/3 b1 - 2/3 b3) s/2pi - bR u/2pi = aU
    M = np.array([[bsm[2], b4, 2 * PI], [bsm[1], bL, 2 * PI],
                  [5 / 3 * bsm[0] - 2 / 3 * bsm[2], bR, 2 * PI]]) / (2 * PI)
    rhs = np.array([a[2], a[1], 5 / 3 * a[0] - 2 / 3 * a[2]])
    s, u, aU = np.linalg.solve(M, rhs)
    return np.array([t0 + s, u, aU])


def evaluate_A(n, guess=None, content='composite', gauge_loops=2, sm_loops=2):
    def res(x):
        return testA_residual(x, n, content, gauge_loops, sm_loops)
    if guess is None:
        guess = one_loop_guess(content)
    x = fsolve(res, guess, xtol=1e-13)
    r = res(x)
    if np.max(np.abs(r)) > 1e-7:
        raise RuntimeError('gauge fit failed n=%g res=%s' % (n, r))
    tR, u, aU = x
    g = math.sqrt(4 * PI / aU)
    ps, yps, sm = down(tR + u, [g, g, g], bc_spectral(g, n), tR, content, gauge_loops, sm_loops,
                       t_end=math.log(MZ_IN), dense=True)
    yM = sm.sol(math.log(MT_IN))
    Mh, Mt = invert(yM[4], yM[3])
    # self-consistent reading: couplings at mu = Mt_pred
    def scf(M):
        yy = sm.sol(math.log(M))
        return invert(yy[4], yy[3])[1] - M
    Msc = brentq(scf, 140.0, 230.0, xtol=1e-10)
    yy = sm.sol(math.log(Msc))
    Mh_sc, Mt_sc = invert(yy[4], yy[3])
    return dict(n=n, x=x, mR=math.exp(tR), Lam=math.exp(tR + u), g=g, yt_Mt=yM[3], lam_Mt=yM[4], Mh=Mh, Mt=Mt,
                Mh_sc=Mh_sc, Mt_sc=Mt_sc, lam_mR=yps[6] - yps[7] ** 2 / yps[8], yps=yps,
                yL=bc_spectral(g, n))
