"""Referee W5C, supporting numbers for items 1, 3, 4, 5 (own code).
(a) Split of the Stueckelberg (Feynman-'t Hooft) result: the engine of ref_uvpoles.py with the V-phi blocks of the
    background vertices removed (no mixing). Expected from the constant-field argument in the report:
    c(no mixing) - c(NH) = 2 - g_m (the phi F^2-type terms), c(full) - c(no mixing) = -(2 - g_m)^2 (the mixing).
(b) Size of the unitary-gauge pole polynomial c + c6 x + c8 x^2 (per unit T_real, class N; x = p^2/M_b^2 < 0 for
    spacelike p, as in W5C) at mu = 2.5 f, 3.5 f, 4 pi f/sqrt24, 4 pi f, and the frozen O3 counterterm sensitivity:
    with the dimension-6/8 counterterms zeroed at mu_c, F contains -(c6 x + c8 x^2) ln(mu_c/M_b), so moving mu_c from
    M_b to Lambda_U changes F(mu = Lambda_U) by -(c6 x + c8 x^2) ln(Lambda_U/M_b).
(c) The frozen kappa drift (s.5; kappa in [0.8, 1.2] in the script's convention): c and Delta b; the critical c at which
    W4 N3's NDA root reaches M_b = m_R.
(d) O4b edge against c: smallest Lambda_b with a D5 crossing for (1e-5, H), lambda_N = 300, M_b = 8.6312e14, with the
    W5 referee's running (ref_common, read-only), for c = 0, 0.5, 1, 2; compared with 3.5 f and with W6's corrected
    scales 1.357 f and 1.919 f (working/W6_PROTOCOL.txt, corrections D1)."""
import sys, math, json, pathlib, time
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:6.1f} s]', *a, flush=True)
OUT = {}

# ---------------------------------------------------------------- (a)
src = open(HERE / 'ref_uvpoles.py', encoding='utf-8').read()
NS = {'__file__': str(HERE / 'ref_uvpoles.py'), '__name__': 'ref_uvpoles_engine'}
exec(compile(src[:src.index('OUT = {}')], 'ref_uvpoles_engine', 'exec'), NS)
build, qsub, rmat, matmul, scal, tr, pole, trunc = (NS[k] for k in ('build', 'qsub', 'rmat', 'matmul', 'scal', 'tr', 'pole', 'trunc'))
R, r_q3, r_P, r_X, q, pL, ppL, ETA, KMAX, E = (NS[k] for k in ('R', 'r_q3', 'r_P', 'r_X', 'q', 'pL', 'ppL', 'ETA', 'KMAX', 'E'))
def two_point_nomix(gm, a, b):
    Os = build('STUECK', gm, a, b)
    z0 = [0, 0, 0, 0]
    O0 = Os[(0, 0)].applyfunc(lambda z: qsub(z, z0))
    q2 = sum(ETA[m] * q[m]**2 for m in range(4)); D0 = q2 - 1
    N = (sp.simplify(O0.inv()) * D0).applyfunc(sp.cancel)
    Nq = rmat(N); Nqp = rmat(N.applyfunc(lambda z: z.subs({q[m]: q[m] + pL[m] for m in range(4)}, simultaneous=True)))
    dD = 2 * r_q3 * r_P - r_P**2
    Y = R.zero; term = r_X
    for n in range(KMAX + 1):
        Y = trunc(Y + term); term = trunc(term * (-dD) * r_X)
    Gq, Gqp = scal(Nq, r_X), scal(Nqp, Y)
    O2 = Os.get((1, 1), sp.zeros(5, 5)).applyfunc(lambda z: qsub(z, z0))
    O1a = Os.get((1, 0), sp.zeros(5, 5)).applyfunc(lambda z: qsub(z, pL))
    O1b = Os.get((0, 1), sp.zeros(5, 5)).applyfunc(lambda z: qsub(z, ppL))
    O1b = O1b.applyfunc(lambda z: z.subs({q[m]: q[m] + pL[m] for m in range(4)}, simultaneous=True))
    for M_ in (O1a, O1b, O2):                      # remove the V-phi blocks (mixing)
        for i in range(4):
            M_[i, 4] = 0; M_[4, i] = 0
    T1 = tr(matmul(Gq, rmat(O2))); T2 = tr(matmul(matmul(matmul(Gq, rmat(O1b)), Gqp), rmat(O1a)))
    p1, p2 = pole(T1), pole(T2)
    return {k: sp.expand(p1.get(k, 0) - p2.get(k, 0)) for k in set(p1) | set(p2)}
sc = NS['two_point']('SCALAR', 0, E['1'], E['1'])[2]
OUT['a'] = {}
for gv in (sp.Integer(0), sp.Integer(1), sp.Integer(2), sp.Integer(3)):
    r = two_point_nomix(gv, E['1'], E['1'])
    cn = sp.Rational(-1, 6) * (r.get(2, 0) - 2 * sc) / sc            # two ghosts
    nh = gv**2 - sp.Rational(1, 2); full = 3 * gv - sp.Rational(5, 2)
    log(f'(a) g_m = {gv}: c(no mixing) = {cn}; minus NH = {cn - nh} (expected 2 - g_m = {2 - gv}); '
        f'full minus no-mixing = {full - cn} (expected -(2 - g_m)^2 = {-(2 - gv)**2})')
    OUT['a'][str(gv)] = dict(c_nomix=str(cn), phi_terms=str(cn - nh), mixing=str(full - cn))

# ---------------------------------------------------------------- (b)
Mb = 8.6312e14; gU = 0.55552; f = math.sqrt(2) * Mb / gU
c, c6, c8 = -2.5, 5 / 12, -1 / 24
OUT['b'] = {}
for nm, mu in (('2.5 f (W6 hard, pre-referee)', math.sqrt(2 * math.pi) * f), ('3.5 f (frozen soft)', 3.5 * f),
               ('4 pi f/sqrt24', 4 * math.pi * f / math.sqrt(24)), ('4 pi f', 4 * math.pi * f),
               ('1.919 f (W6 corrected soft)', 1.919 * f), ('1.357 f (W6 corrected hard)', 1.357 * f)):
    x = -(mu / Mb)**2; P = c + c6 * x + c8 * x * x
    dF = -(c6 * x + c8 * x * x) * math.log(mu / Mb)
    log(f'(b) mu = {nm:30s} = {mu:.4e}: mu/M_b = {mu / Mb:6.3f}, x = {x:9.2f}; c = {c}, c6 x = {c6 * x:9.2f}, '
        f'c8 x^2 = {c8 * x * x:10.2f}; total {P:10.2f} ({abs(P / c):6.1f} x |c|); '
        f'O3 counterterm shift (mu_c: M_b -> mu) of F(mu): {dF:9.1f} against c ln(mu/M_b) = {c * math.log(mu / Mb):6.2f}')
    OUT['b'][nm] = dict(mu=mu, x=x, c6x=c6 * x, c8x2=c8 * x * x, total=P, dF_ct=dF, c_log=c * math.log(mu / Mb))
# indicative one-loop size, SU(2)_L, unitary gauge, mu_c = M_b: a term P ln(mu/M_b) in F changes 1/g^2 by
# 2 T P ln/(16 pi^2), i.e. g^2 by the relative amount g^2 T |P| ln(mu/M_b)/(8 pi^2). Shown for P = c8 x^2 alone and for
# the whole pole polynomial (log-enhanced terms only; finite parts not included).
gL2 = 0.31; T = 6
for nm in ('1.357 f (W6 corrected hard)', '1.919 f (W6 corrected soft)', '2.5 f (W6 hard, pre-referee)', '3.5 f (frozen soft)'):
    v = OUT['b'][nm]; lg = math.log(v['mu'] / Mb); k = gL2 * T / (8 * math.pi**2)
    log(f'(b) indicative relative one-loop size at {nm:30s}: dimension-4 |c| ln = {k * abs(c) * lg:.3f}; '
        f'x^2 term {k * abs(v["c8x2"]) * lg:.2f}; whole pole polynomial {k * abs(v["total"]) * lg:.2f} '
        f'(g_L^2 = {gL2}, T_L = {T})')
    OUT['b'][nm]['indicative'] = dict(dim4=k * abs(c) * lg, x2=k * abs(v['c8x2']) * lg, total=k * abs(v['total']) * lg)

# ---------------------------------------------------------------- (c)
OUT['c'] = {}
for k in (0.8, 1.0, 1.2):
    cc = (1 - 6 * k) / 2
    log(f'(c) kappa = {k}: g_m = {1 - k:+.1f}, c = {cc:+.2f}, Delta b = {[round(cc * t, 2) for t in (4, 6, 6)]}')
    OUT['c'][str(k)] = cc
MR, G0, YT = 4.518000e13, np.array([0.568090, 0.540755, 0.540755]), 0.458480
KK = 16 * math.pi**2
b = np.array([14 / 3, -11 / 3, -11 / 3])
B = np.array([[1759 / 6, 153 / 2, 153 / 2], [765 / 2, 584 / 3, 3.0], [765 / 2, 3.0, 584 / 3]])
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    return np.array([*(-b * g**3 / KK + g**3 * (B @ g2 - 4.0 * yt * yt) / KK**2),
                     yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK])
sol = solve_ivp(rhs, (math.log(MR), math.log(3e16)), [*G0, YT], method='Radau', rtol=1e-11, atol=1e-14, dense_output=True)
def mis_at(Mb_, cc, nda=True):
    g4, gL, gR = sol.sol(math.log(Mb_))[:3]; g = math.sqrt(0.5 * (g4**2 + gL**2)); ff = math.sqrt(2) * Mb_ / g
    Lam = 4 * math.pi * ff / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb_)
    ba = b[:2] + cc * np.array([4.0, 6.0])
    return (4 * math.pi / g4**2 + ba[0] / (2 * math.pi) * L) - (4 * math.pi / gL**2 + ba[1] / (2 * math.pi) * L)
ccrit = brentq(lambda cc: mis_at(MR, cc), -4, -1)
log(f'(c) W4 N3, NDA cutoff: the root reaches M_b = m_R at c = {ccrit:.4f} (kappa = {(1 - 2 * ccrit) / 6:.4f}); '
    f'for c below this there is no root in [m_R, M_U]')
OUT['c']['c_crit_NDA'] = ccrit

# ---------------------------------------------------------------- (d)
sys.path.insert(0, str(ROOT / 'working' / 'referee_w5'))
import ref_common as rc
T_REAL = np.array([4.0, 6.0, 6.0])
def crosses(cc, Lb, case=(1e-5, 'H')):
    up = rc.UpRun(rc.f0_of(*case), Mb=Mb, db=cc * T_REAL, loops=1, t_end=math.log(3e16))
    return rc.flow(up, Lb, 300.0, facs=(1.0,))['crossing']
def edge(cc, lo=4.0e15, hi=2.0e16):
    assert not crosses(cc, lo) and crosses(cc, hi)
    for _ in range(16):
        mid = math.sqrt(lo * hi)
        if crosses(cc, mid): hi = mid
        else: lo = mid
    return hi
OUT['d'] = {}
for cc in (-2.5, -0.5, 0.0, 0.5, 1.0, 2.0):
    Ls = edge(cc)
    log(f'(d) c = {cc:+.1f}: edge Lambda_b* = {Ls:.4e} = {Ls / f:.3f} f; /3.5 f = {Ls / (3.5 * f):.3f}; '
        f'/1.919 f = {Ls / (1.919 * f):.3f}; /1.357 f = {Ls / (1.357 * f):.3f}')
    OUT['d'][str(cc)] = Ls
json.dump(OUT, open(HERE / 'ref_extras_output.json', 'w'), indent=1, default=str)
log('done')
