"""V1_p1_pole.py -- verifier V1, item 1 (finding P-1).

Independent check of the pole-mass readout. Own two-loop SM RGEs (written from the standard MS-bar results, the
Buttazzo et al. 1307.3536 app. B conventions: V = lambda (H^dag H)^2, m_h^2 = 2 lambda v^2, gY non-GUT). Nothing is
imported from the record or from the auditors.

Steps
 (a) Benchmark: Buttazzo's central MS-bar couplings at mu = M_t = 173.34 GeV, run to 1.22e19 GeV; compare with their
     eq. (61) (3-loop values; a 2-loop run should land within ~0.001 in y_t and ~0.002 in lambda).
     CONTROL: the same run with the sign of the -8 g3^2 term in beta_yt flipped must miss y_t(MPl) badly.
 (b) For each test that uses the engine's fixed-scale reading, reconstruct y_t and lambda at mu = 172.57 GeV from the
     reported (M_t^fixed, M_h = 125.20) by Buttazzo (55), (57) (this is exactly what the record's inversion inverts),
     take g_i(172.57) from Buttazzo (58)-(60) at the measured inputs (the record's gauge-fit targets), run up with
     own RGEs and solve the self-consistent condition y_t(mu = M) = fit57(M); then lambda(mu = M) -> M_h^sc.
     CONTROL 1: solving with the coupling frozen at mu = 172.57 must return M_t^fixed (identity).
     CONTROL 2: flipped g3 sign in beta_yt must fail to reproduce the record's own Mt_sc (181.268) within 0.05 GeV.
 (c) Refit of n* to M_h = 125.20 (what the frozen protocols require): linear estimate along the n-line with the slope
     dM_t/dM_h read from the record's own n-scans (cited per test).
"""
import math, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi
K = 1.0 / (16 * PI ** 2)

def beta(t, y, loops=2, flip_g3=False):
    gY, g2, g3, yt, lam = y
    gY2, g22, g32, yt2 = gY * gY, g2 * g2, g3 * g3, yt * yt
    s3 = -1.0 if flip_g3 else 1.0
    # one loop
    bgY = 41.0 / 6.0 * gY ** 3
    bg2 = -19.0 / 6.0 * g2 ** 3
    bg3 = -7.0 * g3 ** 3
    byt = yt * (4.5 * yt2 - 17.0 / 12.0 * gY2 - 9.0 / 4.0 * g22 - s3 * 8.0 * g32)
    blam = (24 * lam ** 2 + 12 * lam * yt2 - 6 * yt2 ** 2 - 3 * lam * (3 * g22 + gY2)
            + 3.0 / 8.0 * (2 * g22 ** 2 + (g22 + gY2) ** 2))
    out = np.array([bgY, bg2, bg3, byt, blam]) * K
    if loops >= 2:
        b2gY = gY ** 3 * (199.0 / 18.0 * gY2 + 4.5 * g22 + 44.0 / 3.0 * g32 - 17.0 / 6.0 * yt2)
        b2g2 = g2 ** 3 * (1.5 * gY2 + 35.0 / 6.0 * g22 + 12.0 * g32 - 1.5 * yt2)
        b2g3 = g3 ** 3 * (11.0 / 6.0 * gY2 + 4.5 * g22 - 26.0 * g32 - 2.0 * yt2)
        b2yt = yt * (-12 * yt2 ** 2 + yt2 * (131.0 / 16.0 * gY2 + 225.0 / 16.0 * g22 + 36 * g32 - 12 * lam)
                     + 6 * lam ** 2 - 108 * g32 ** 2 - 23.0 / 4.0 * g22 ** 2 + 1187.0 / 216.0 * gY2 ** 2
                     + 9 * g22 * g32 + 19.0 / 9.0 * gY2 * g32 - 0.75 * g22 * gY2)
        b2lam = (-312 * lam ** 3 - 144 * lam ** 2 * yt2 - 3 * lam * yt2 ** 2 + 30 * yt2 ** 3
                 - 32 * g32 * yt2 ** 2 + 80 * g32 * lam * yt2 + lam ** 2 * (108 * g22 + 36 * gY2)
                 + lam * yt2 * (45.0 / 2.0 * g22 + 85.0 / 6.0 * gY2) - 8.0 / 3.0 * gY2 * yt2 ** 2
                 - 73.0 / 8.0 * g22 ** 2 * lam + 39.0 / 4.0 * g22 * gY2 * lam + 629.0 / 24.0 * gY2 ** 2 * lam
                 + yt2 * (-9.0 / 4.0 * g22 ** 2 + 21.0 / 2.0 * g22 * gY2 - 19.0 / 4.0 * gY2 ** 2)
                 + 305.0 / 16.0 * g22 ** 3 - 289.0 / 48.0 * g22 ** 2 * gY2 - 559.0 / 48.0 * g22 * gY2 ** 2
                 - 379.0 / 48.0 * gY2 ** 3)
        out = out + np.array([b2gY, b2g2, b2g3, b2yt, b2lam]) * K * K
    return out

def run(y0, mu0, mu1, loops=2, flip_g3=False):
    s = solve_ivp(beta, (math.log(mu0), math.log(mu1)), y0, args=(loops, flip_g3), rtol=1e-11, atol=1e-13,
                  method='DOP853')
    return s.y[:, -1]

# Buttazzo et al. eqs. (55), (57)-(60) (MS-bar at mu = M_t, M_t the pole mass)
def fit_lam(Mt, Mh): return 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34)
def fit_yt(Mt, als): return 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
def fit_g2(Mt, MW): return 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
def fit_gY(Mt, MW): return 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
def fit_g3(Mt, als): return 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)

ALS, MW, MT_IN, MH_T = 0.1180, 80.3692, 172.57, 125.20

def say(*a):
    print(*a, flush=True)

say('V1_p1_pole.py  (verifier V1, 30 Oct 2026)')
say('=' * 100)
# ---------------------------------------------------------------- (a) benchmark against Buttazzo (61)
y0 = [0.35830, 0.64779, 1.1666, 0.93690, 0.12604]
B61 = dict(g1=0.6154, g2=0.5055, g3=0.4873, yt=0.3825, lam=-0.0143)
for lab, kw in [('2-loop', dict(loops=2)), ('1-loop', dict(loops=1)), ('CONTROL flipped g3 in beta_yt', dict(loops=2, flip_g3=True))]:
    yP = run(y0, 173.34, 1.22e19, **kw)
    g1 = math.sqrt(5.0 / 3.0) * yP[0]
    say('(a) %-32s g1 %.4f g2 %.4f g3 %.4f yt %.4f lam %+.4f   | Buttazzo(61): %.4f %.4f %.4f %.4f %+.4f'
        % (lab, g1, yP[1], yP[2], yP[3], yP[4], B61['g1'], B61['g2'], B61['g3'], B61['yt'], B61['lam']))
    ok = abs(yP[3] - B61['yt']) < 0.002 and abs(yP[4] - B61['lam']) < 0.003 and abs(g1 - B61['g1']) < 0.001
    say('    within (yt 0.002, lam 0.003, g1 0.001) of (61): %s' % ok)

# ---------------------------------------------------------------- (b) self-consistent readout
gin = [fit_gY(MT_IN, MW), fit_g2(MT_IN, MW), fit_g3(MT_IN, ALS)]
say('')
say('(b) g_i(172.57) from Buttazzo (58)-(60) at the measured inputs: gY %.5f g2 %.5f g3 %.5f' % tuple(gin))

def sc_readout(Mt_fixed, Mh_fixed=MH_T, flip_g3=False, frozen=False):
    # invert what the record inverted: y_t(172.57) = fit57(Mt_fixed), lambda(172.57) = fit55(Mt_fixed, Mh_fixed)
    yt0 = fit_yt(Mt_fixed, ALS)
    lam0 = fit_lam(Mt_fixed, Mh_fixed)
    y0 = gin + [yt0, lam0]
    def coup(M):
        return np.array(y0) if frozen else run(y0, MT_IN, M, flip_g3=flip_g3)
    h = lambda M: coup(M)[3] - fit_yt(M, ALS)
    M = brentq(h, 150.0, 230.0, xtol=1e-10)
    lamM = coup(M)[4]
    Mh = 125.15 + (lamM - 0.12604 + 0.00004 * (M - 173.34)) / 0.00206
    return M, Mh, yt0, lam0

# (test, M_t^fixed as quoted, record's own Mt_sc / Mh_sc at fixed n* if it exists, slope dMt/dMh along n with source)
TESTS = [
    ('Test A (central)', 181.7402275, (181.26848, 124.57944), (0.1078, 'pt_A_run_run2 scan n=1.9 -> 2.0')),
    ('C.1 (central)', 176.848, None, (0.311, 'pt_C_run_run2 scan n=2.5 -> 2.6')),
    ('hybrid best (1/a, phi=1)', 186.1993414, (185.50896, 124.17591), (0.1077, 'hfh_run.json HT a[7] scan n=2.0 -> 2.25')),
    ('LR.3 content LR', 182.190, None, (0.108, 'Test A slope (same pipeline, n* ~ 2.0)')),
    ('LR.3 content LR0', 181.861, None, (0.108, 'Test A slope')),
    ('J.4 central (not on P list)', 182.120, None, (0.108, 'Test A slope')),
]
say('')
say('%-30s %9s | %9s %9s | %9s %9s | %8s | %10s | %s' % ('test', 'Mt_fixed', 'Mt_sc', 'Mh_sc', 'rec Mt_sc', 'rec Mh_sc',
                                                        'dMt', 'Mt_sc,refit', 'ratio dMt/(Mt_fixed-172.57)'))
res = {}
for (lab, Mf, rec, (slope, src)) in TESTS:
    M, Mh, yt0, lam0 = sc_readout(Mf)
    Mref = M + slope * (MH_T - Mh)
    res[lab] = (M, Mh, Mref)
    rs = ('%9.3f %9.3f' % rec) if rec else '%9s %9s' % ('-', '-')
    say('%-30s %9.3f | %9.3f %9.3f | %s | %+8.3f | %10.3f | %.4f   [slope %.4f from %s]'
        % (lab, Mf, M, Mh, rs, M - Mf, Mref, (Mf - M) / (Mf - MT_IN), slope, src))

say('')
say('Record non-verdict X_sc (n* refit with the self-consistent reading): Test A 181.331, C.1 176.701 '
    '(results/pt_A_run_run2_output.txt l.86; pt_C_run_run2_output.txt l.72)')
say('Own refit estimates:  Test A %.3f   C.1 %.3f   hybrid %.3f   LR.3(LR) %.3f   J.4 %.3f'
    % (res['Test A (central)'][2], res['C.1 (central)'][2], res['hybrid best (1/a, phi=1)'][2],
       res['LR.3 content LR'][2], res['J.4 central (not on P list)'][2]))

# controls
say('')
M1 = sc_readout(181.7402275, frozen=True)[0]
say('CONTROL 1 (coupling frozen at mu = 172.57, i.e. the engine fixed reading): M = %.4f  (must equal 181.7402): %s'
    % (M1, abs(M1 - 181.7402275) < 1e-4))
M2 = sc_readout(181.7402275, flip_g3=True)[0]
say('CONTROL 2 (flipped g3 sign in beta_yt): Mt_sc = %.3f against record 181.268 -> reproduces within 0.05: %s '
    '(must be False)' % (M2, abs(M2 - 181.26848) < 0.05))
M3 = sc_readout(181.7402275)[0]
say('CHECK (correct betas): Mt_sc = %.3f against record 181.268 -> within 0.02: %s' % (M3, abs(M3 - 181.26848) < 0.02))

# Test M / T4.C: already self-consistent (pl_common.solve_Q iterates Mt_in = M_t^pred). Size of the convention if the
# fixed reading HAD been used: start from the self-consistent point y_t(173.528) = fit57(173.528) and read at 172.57.
say('')
for lab, Msc in [('Test M central', 173.5277), ('T4.C (k_tr = M_Pl)', 174.0194)]:
    yt_sc = fit_yt(Msc, ALS)
    lam_sc = fit_lam(Msc, MH_T)
    g_sc = [fit_gY(Msc, MW), fit_g2(Msc, MW), fit_g3(Msc, ALS)]   # solve_Q evaluates the targets at M_t^pred too
    yd = run(g_sc + [yt_sc, lam_sc], Msc, MT_IN)
    Mfix = 173.34 + (yd[3] - 0.93690 + 0.00042 * (ALS - 0.1184) / 0.0007) / 0.00556
    say('%-20s self-consistent %.4f; a fixed-scale (172.57) reading of the same trajectory would give %.4f (%+.3f GeV)'
        % (lab, Msc, Mfix, Mfix - Msc))
say('Test M window: |173.528 - 172.57| = 0.958 <= 2*0.29 + 0.721 = 1.301 (PASS); Delta_th 0.721 <= 1 (SHARP). '
    'Margin 0.343 GeV.')
