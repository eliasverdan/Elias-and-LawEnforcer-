"""hgl_scan.py -- Test HG-L (3 Nov 2026): can a strict-K2 heterotic string reach the level sets at which the Kostant
channels that select D5 at tree level are allowed? (BP sec. 9.3: the heterotic gate's residue "level sets beyond
k4 <= 5".)
Protocol: ../PROTOCOL.txt (sha256 in ../FREEZE.txt; checked at start). Run from this folder with a Python that has
numpy and scipy:
    python hgl_scan.py > hgl_scan_output.txt          controls, then the test
    python hgl_scan.py --controls-only               controls only (the pre-freeze run)
Verbatim blocks, checked byte for byte at start (KH-0):
  ENGINE-SM = lines 10-126 of notes/obstruction_audit_2026-10-28/working/U_work/two_step_line_2loop.py, the record's
              two-loop SM engine as gap 5 used it (itself lines 13-134 of kk_repair_2026-09-27/working/
              quotient_running.py);
  ENGINE-PS = lines 219-330 of scripts/pt_engine.py, the committed 24 Sep engine: the PS tables, the general two-loop
              gauge coefficients ps_gauge_coeffs() and the PS beta functions ps_rhs().
Everything else is new (3 Nov 2026).
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import sys, math, hashlib, pathlib, time
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent.parent
SRC_SM = NOTES / 'obstruction_audit_2026-10-28' / 'working' / 'U_work' / 'two_step_line_2loop.py'
SRC_PS = NOTES.parent / 'scripts' / 'pt_engine.py'
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = '526806b70ad8c60ec3520cbbdf8b7aa90b6c219b60e1094182b9cc4ec2074eb7'
CONTROLS_ONLY = '--controls-only' in sys.argv
T_START = time.time()


def sha256(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


print('TEST HG-L (hgl_scan.py), started %s' % time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)
print('python %s | numpy %s' % (sys.version.split()[0], np.__version__))
print('sha256 PROTOCOL.txt            %s' % sha256(PROTO))
print('sha256 hgl_scan.py             %s' % sha256(__file__))
print('sha256 two_step_line_2loop.py  %s' % sha256(SRC_SM))
print('sha256 pt_engine.py            %s' % sha256(SRC_PS))
if not CONTROLS_ONLY and sha256(PROTO) != PROTO_SHA:
    print('ABORT: PROTOCOL.txt does not match the frozen hash in FREEZE.txt; the test is not run.')
    sys.exit(2)

# >>> ENGINE-SM
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

MBAR = 2.435e18
K1 = 1.0 / (16 * math.pi ** 2)
# ---------------------------------------------------------------- SM inputs (engine formulae)
Mt, Mh, als, MW = 172.57, 125.20, 0.1180, 80.3692
yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
g1_0 = math.sqrt(5 / 3) * gY0
say('SM MS-bar at mu = M_t = %.2f: g1 %.5f g2 %.5f g3 %.5f yt %.5f ; alpha^-1 = %.3f %.3f %.3f'
    % (Mt, g1_0, g2_0, g3_0, yt0, 4 * math.pi / g1_0 ** 2, 4 * math.pi / g2_0 ** 2, 4 * math.pi / g3_0 ** 2))

# ---------------------------------------------------------------- general gauge coefficients
REP = {  # (dim, T, C2) per factor type
    'SU3': {'1': (1, 0, 0), '3': (3, .5, 4 / 3), '3b': (3, .5, 4 / 3), '6': (6, 2.5, 10 / 3), '8': (8, 3, 3)},
    'SU2': {'1': (1, 0, 0), '2': (2, .5, .75), '3': (3, 2, 2)},
}
CG = {'SU3': 3.0, 'SU2': 2.0, 'U1': 0.0}
def coeffs(factors, fermions, scalars):
    """factors: list of types ('SU3','SU2','U1'); fermions/scalars: list of (reps tuple, mult) with U1 entries = charge.
    fermions = left-handed Weyl; scalars = complex (use mult 0.5 for a real multiplet)."""
    n = len(factors)
    b = np.array([-11 / 3 * CG[f] for f in factors])
    B = np.diag([-34 / 3 * CG[f] ** 2 for f in factors])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for reps, mult in lst:
            data = []
            for f, r in zip(factors, reps):
                data.append((1, r * r, r * r) if f == 'U1' else REP[f][r])
            dims = [d[0] for d in data]
            S2 = [data[a][1] * np.prod([dims[c] for c in range(n) if c != a]) for a in range(n)]
            C2 = [d[2] for d in data]
            for a in range(n):
                if kind == 'F':
                    b[a] += mult * 2 / 3 * S2[a]
                    B[a, a] += mult * (2 * C2[a] + 10 / 3 * CG[factors[a]]) * S2[a]
                else:
                    b[a] += mult * 1 / 3 * S2[a]
                    B[a, a] += mult * (4 * C2[a] + 2 / 3 * CG[factors[a]]) * S2[a]
                for c in range(n):
                    if c != a:
                        B[a, c] += mult * (2.0 if kind == 'F' else 4.0) * C2[c] * S2[a]
    return b, B

# SM validation
s35 = math.sqrt(3 / 5)
SMF = ['U1', 'SU2', 'SU3']
SM_FERM = [((s35 / 6, '2', '3'), 3), ((-s35 * 2 / 3, '1', '3b'), 3), ((s35 / 3, '1', '3b'), 3),
           ((-s35 / 2, '2', '1'), 3), ((s35, '1', '1'), 3)]
SM_SCAL = [((s35 / 2, '2', '1'), 1)]
bSM, BSM = coeffs(SMF, SM_FERM, SM_SCAL)
BSM_ref = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
say('SM validation: b =', np.round(bSM, 6), ' max|B - ref| =', float(np.max(np.abs(BSM - BSM_ref))))
assert np.allclose(bSM, [41 / 10, -19 / 6, -7]) and np.allclose(BSM, BSM_ref)

# ---------------------------------------------------------------- LR contents (factors SU3, SU2L, SU2R, U1~)
LRF = ['SU3', 'SU2', 'SU2', 'U1']
qt = lambda bl: math.sqrt(3 / 8) * bl      # SU(4)-normalised B-L charge
LR_FERM = [(('3', '2', '1', qt(1 / 3)), 3), (('3b', '1', '2', qt(-1 / 3)), 3),
           (('1', '2', '1', qt(-1)), 3), (('1', '1', '2', qt(1)), 3)]
PHI = (('1', '2', '2', 0.0), 1)
CONTENTS = {
    'LR-Delta (Phi + Delta_R + Delta_L)': [PHI, (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1)],
    'LR-chiT  (Phi + chi_R + chi_L + T_R + T_L; = Test M LRT projected by W_B)':
        [PHI, (('1', '1', '2', qt(-1)), 1), (('1', '2', '1', qt(-1)), 1), (('1', '1', '3', 0.0), 0.5), (('1', '3', '1', 0.0), 0.5)],
    'LR-chi   (Phi + chi_R + chi_L)': [PHI, (('1', '1', '2', qt(-1)), 1), (('1', '2', '1', qt(-1)), 1)],
    'LR-DeltaR only (Phi + Delta_R; parity-asymmetric)': [PHI, (('1', '1', '3', qt(2)), 1)],
    'LR-Delta + (8,2,2) octet bidoublet (from the Phi/C3 tower, if light)':
        [PHI, (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1), (('8', '2', '2', 0.0), 1)],
}
for k, v in CONTENTS.items():
    b, B = coeffs(LRF, LR_FERM, v)
    CONTENTS[k] = dict(sc=v, b=b, B=B)
    say('%-70s b = %s' % (k[:70], np.round(b, 4)))

# ---------------------------------------------------------------- RGEs
YUK2_SM = np.array([17 / 10, 3 / 2, 2.0])            # two-loop y_t^2 feedback (U1, SU2, SU3)
YUK2_LR = np.array([2.0, 1.5, 1.5, 0.5])             # top-only estimate (SU3, SU2L, SU2R, U1~); see report
def sm_rhs(t, y, loops=2):
    g = y[:3]; yt = y[3]; G2 = g * g
    dg = g * G2 * (K1 * bSM + (K1 * K1 * (BSM @ G2 - YUK2_SM * yt * yt) if loops == 2 else 0))
    dyt = K1 * yt * (4.5 * yt * yt - 17 / 20 * G2[0] - 9 / 4 * G2[1] - 8 * G2[2])
    return list(dg) + [dyt]
def lr_rhs(t, y, C, loops=2):
    g = y[:4]; yt = y[4]; G2 = g * g
    dg = g * G2 * (K1 * C['b'] + (K1 * K1 * (C['B'] @ G2 - YUK2_LR * yt * yt) if loops == 2 else 0))
    dyt = K1 * yt * (4.5 * yt * yt - 8 * G2[0] - 9 / 4 * G2[1] - 9 / 4 * G2[2] - 1 / 4 * G2[3])
    return list(dg) + [dyt]
OPT = dict(rtol=1e-10, atol=1e-12, method='DOP853')
def run_sm(mu1, loops=2):
    s = solve_ivp(sm_rhs, (math.log(Mt), math.log(mu1)), [g1_0, g2_0, g3_0, yt0], args=(loops,), **OPT)
    return s.y[:, -1]
def to_lr(ysm):
    g1, g2, g3, yt = ysm
    a1i, a2i = 4 * math.pi / g1 ** 2, 4 * math.pi / g2 ** 2
    ati = 2.5 * a1i - 1.5 * a2i          # alpha1^-1 = 3/5 alphaR^-1 + 2/5 alpha~^-1, alphaR = alpha2
    return [g3, g2, g2, math.sqrt(4 * math.pi / ati), yt]
def lr_path(mR, C, mu_max, loops=2):
    y0 = to_lr(run_sm(mR, loops))
    s = solve_ivp(lr_rhs, (math.log(mR), math.log(mu_max)), y0, args=(C, loops), dense_output=True, **OPT)
    return s
def crossing(mR, C, loops=2, delta=0.0, mu_max=1e20):
    """scale where alpha3^-1 - alpha~^-1 = delta (delta = threshold offset at the matching scale)."""
    s = lr_path(mR, C, mu_max, loops)
    f = lambda L: 4 * math.pi / s.sol(L)[0] ** 2 - 4 * math.pi / s.sol(L)[3] ** 2 - delta
    Ls = np.linspace(math.log(mR), math.log(mu_max), 400)
    v = [f(L) for L in Ls]
    for i in range(len(Ls) - 1):
        if v[i] * v[i + 1] <= 0:
            L = brentq(f, Ls[i], Ls[i + 1], xtol=1e-12)
            return math.exp(L), s.sol(L)
    return None, None

# <<< ENGINE-SM
LR_CONTENTS = CONTENTS            # the SM block's G_3221 contents; the PS block below rebinds CONTENTS
# >>> ENGINE-PS
SU4R = {'1': (1, 0.0, 0.0), '4': (4, 0.5, 15.0 / 8.0), '4b': (4, 0.5, 15.0 / 8.0), '6': (6, 1.0, 2.5),
        '10': (10, 3.0, 4.5), '15': (15, 4.0, 4.0)}          # (dim, Dynkin index T, Casimir C2)
SU2R = {'1': (1, 0.0, 0.0), '2': (2, 0.5, 0.75), '3': (3, 2.0, 2.0)}
CG_PS = (4.0, 2.0, 2.0)                                     # C2(adjoint) of SU(4), SU(2)_L, SU(2)_R


def ps_gauge_coeffs(fermions, scalars):
    """General one- and two-loop gauge coefficients for SU(4)xSU(2)_LxSU(2)_R.
    fermions: list of (r4, rL, rR, multiplicity) of left-handed Weyl multiplets; scalars: complex multiplets.
      b_a  = -11/3 C2(G_a) + 2/3 sum_F S2_a(F) + 1/3 sum_S S2_a(S)
      b_aa = -34/3 C2(G_a)^2 + sum_F (2 C2_a(F) + 10/3 C2(G_a)) S2_a(F) + sum_S (4 C2_a(S) + 2/3 C2(G_a)) S2_a(S)
      b_ab = sum_F 2 C2_b(F) S2_a(F) + sum_S 4 C2_b(S) S2_a(S)   (a != b)
    with S2_a(R) = T(R_a) * prod_{b != a} dim(R_b)."""
    b = np.array([-11.0 / 3.0 * c for c in CG_PS])
    bab = np.diag([-34.0 / 3.0 * c * c for c in CG_PS])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for (r4, rL, rR, mult) in lst:
            data = (SU4R[r4], SU2R[rL], SU2R[rR])
            dims = [d[0] for d in data]
            S2 = [data[a][1] * np.prod([dims[c] for c in range(3) if c != a]) for a in range(3)]
            C2 = [d[2] for d in data]
            for a in range(3):
                if kind == 'F':
                    b[a] += mult * 2.0 / 3.0 * S2[a]
                    bab[a, a] += mult * (2 * C2[a] + 10.0 / 3.0 * CG_PS[a]) * S2[a]
                else:
                    b[a] += mult * 1.0 / 3.0 * S2[a]
                    bab[a, a] += mult * (4 * C2[a] + 2.0 / 3.0 * CG_PS[a]) * S2[a]
                for c in range(3):
                    if c != a:
                        bab[a, c] += mult * (2.0 if kind == 'F' else 4.0) * C2[c] * S2[a]
    return b, bab


FERMIONS_PS = [('4', '2', '1', 3), ('4b', '1', '2', 3)]
CONTENTS = {
    # primary: complex bidoublet + Delta in (4,1,2) complex; s = radial nu_R-line mode of Delta; m_R = gR w/2
    'composite': dict(scalars=[('1', '2', '2', 1), ('4', '1', '2', 1)], s_rep=('4', '1', '2'), cW=0.5,
                      # C2(s) = c4s g4^2 + cRs gR^2 ; gauge boxes 16pi^2 dlam_s ~ a44 g4^4 + a4R g4^2 gR^2 + aRR gR^4 ;
                      # 16pi^2 dlam_hs ~ hRR gR^4  (hand-derived from the vector mass matrices; checked in K3)
                      c4s=15.0 / 8.0, cRs=0.75, a44=99.0 / 32.0, a4R=9.0 / 8.0, aRR=9.0 / 8.0, hRR=9.0 / 8.0),
    # secondary (A.5): complex bidoublet + H = (10,1,3) + (6,1,1) complex; s = radial nu_R nu_R mode of (10,1,3);
    # m_R = gR w/sqrt(2)
    'general': dict(scalars=[('1', '2', '2', 1), ('10', '1', '3', 1), ('6', '1', '1', 1)], s_rep=('10', '1', '3'),
                    cW=1.0 / math.sqrt(2.0),
                    c4s=4.5, cRs=2.0, a44=45.0 / 2.0, a4R=18.0, aRR=9.0, hRR=3.0),
}
for _k, _c in CONTENTS.items():
    _c['b'], _c['bab'] = ps_gauge_coeffs(FERMIONS_PS, _c['scalars'])

# Two-loop Yukawa coefficient in each PS factor: (1/d(G_a)) Tr[C2_a(F) sum Y Y+] = 3/2 y_t^2 + 1/2 y_nu^2 (a=4,L,R).
PS_YUK2 = (1.5, 0.5)
B_SM1 = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])


def ps_rhs(t, y, P):
    """PS-phase beta functions.  y = [g4, gL, gR, y_t, y_nu, f, lam_h, lam_hs, lam_s].
    P: dict with keys gl (gauge loops 1/2), content dict, has_s, has_N, yuk2_f (bool, non-protocol option).
    One-loop (16pi^2 x):
      beta_yt  = yt [9/2 yt^2 + ynu^2 - (45/4 g4^2 + 9/4 gL^2 + 9/4 gR^2)]
      beta_ynu = ynu[5/2 ynu^2 + 3 yt^2 + 1/2 f^2 - (45/4 g4^2 + 9/4 gL^2 + 9/4 gR^2)]
      beta_f   = f  [4 f^2 + 2 ynu^2 - (45/4 g4^2 + 9/2 gR^2)]
      beta_lh  = 24 lh^2 + 2 lhs^2 + lh(12 yt^2 + 4 ynu^2 - 9 gL^2 - 9 gR^2) - 6 yt^4 - 2 ynu^4
                 + 3/8 [2 gL^4 + 2 gR^4 + (gL^2 + gR^2)^2]
      beta_lhs = lhs[12 lh + 6 ls + 8 lhs + 6 yt^2 + 2 ynu^2 + 2 f^2 - 6 C2(h) - 6 C2(s)] - 4 f^2 ynu^2 + hRR gR^4
      beta_ls  = 18 ls^2 + 8 lhs^2 + ls(4 f^2 - 12 C2(s)) - 4 f^4 + a44 g4^4 + a4R g4^2 gR^2 + aRR gR^4
      C2(h) = 3/4 (gL^2 + gR^2);  C2(s) = c4s g4^2 + cRs gR^2."""
    g4, gL, gR, yt, yn, f, lh, lhs, ls = y[0], y[1], y[2], y[3], y[4], y[5], y[6], y[7], y[8]
    C = P['content']
    has_s, has_N = P['has_s'], P['has_N']
    if not has_N:
        yn = 0.0
    if not (has_s and has_N):
        f = 0.0
    if not has_s:
        lhs = ls = 0.0
    G4, GL, GR = g4 * g4, gL * gL, gR * gR
    T, Nn, F = yt * yt, yn * yn, f * f
    b, B = C['b'], C['bab']
    if P['gl'] >= 2:
        Y2 = PS_YUK2[0] * T + PS_YUK2[1] * Nn
        Yf = (F / 8.0, 0.0, F / 4.0) if P.get('yuk2_f', False) else (0.0, 0.0, 0.0)
        two = [K1 * K1 * (B[a][0] * G4 + B[a][1] * GL + B[a][2] * GR - Y2 - Yf[a]) for a in range(3)]
    else:
        two = [0.0, 0.0, 0.0]
    dg4 = g4 * G4 * (K1 * b[0] + two[0])
    dgL = gL * GL * (K1 * b[1] + two[1])
    dgR = gR * GR * (K1 * b[2] + two[2])
    gq = 45.0 / 4.0 * G4 + 9.0 / 4.0 * GL + 9.0 / 4.0 * GR
    dyt = K1 * yt * (4.5 * T + Nn - gq)
    dyn = K1 * yn * (2.5 * Nn + 3.0 * T + 0.5 * F - gq) if has_N else 0.0
    df = K1 * f * (4.0 * F + 2.0 * Nn - 45.0 / 4.0 * G4 - 4.5 * GR) if (has_s and has_N) else 0.0
    C2h = 0.75 * (GL + GR)
    C2s = C['c4s'] * G4 + C['cRs'] * GR
    box_h = 3.0 / 8.0 * (2 * GL * GL + 2 * GR * GR + (GL + GR) ** 2)
    dlh = K1 * (24 * lh * lh + 2 * lhs * lhs + lh * (12 * T + 4 * Nn - 9 * GL - 9 * GR) - 6 * T * T - 2 * Nn * Nn + box_h)
    if has_s:
        dlhs = K1 * (lhs * (12 * lh + 6 * ls + 8 * lhs + 6 * T + 2 * Nn + 2 * F - 6 * C2h - 6 * C2s)
                     - 4 * F * Nn + C['hRR'] * GR * GR)
        dls = K1 * (18 * ls * ls + 8 * lhs * lhs + ls * (4 * F - 12 * C2s) - 4 * F * F
                    + C['a44'] * G4 * G4 + C['a4R'] * G4 * GR + C['aRR'] * GR * GR)
    else:
        dlhs = dls = 0.0
    if has_s and P.get('scalar_loops', 'reduced') == 'O16':
        # NON-VERDICT alternative: O(4) x O(16) completion V = lh|h_u|^4 + 2 lhs|h_u|^2 D+D + ls (D+D)^2,
        # i.e. all 16 real components of Delta in the scalar loops: 2 lhs^2 -> 32 lhs^2, 6 ls -> 36 ls, 18 ls^2 -> 48 ls^2
        dlh += K1 * 30 * lhs * lhs
        dlhs += K1 * 30 * ls * lhs
        dls += K1 * 30 * ls * ls
    if P.get('freeze_quartics', False):
        dlh = dlhs = dls = 0.0
    return [dg4, dgL, dgR, dyt, dyn, df, dlh, dlhs, dls]
# <<< ENGINE-PS
PT_CONTENTS = CONTENTS

# ================================================================ END OF ENGINES; Test HG-L code (new, 3 Nov 2026)
SU4R.update({'10b': (10, 3.0, 4.5), '20p': (20, 8.0, 6.0), '35': (35, 28.0, 12.0), '35b': (35, 28.0, 12.0),
             '45': (45, 24.0, 8.0), '45b': (45, 24.0, 8.0), '84': (84, 56.0, 10.0)})
SU2R.update({'5': (5, 10.0, 6.0)})

AI = lambda g: 4 * math.pi / g ** 2
KAP = 5.27e17                          # GeV: M_s = KAP g_s (Kaplunovsky 1988), as gap 5
TOL_LOG, GS_MAX = 0.3, 1.5             # PROTOCOL sec. 4.4 (gap 5's window and cap)
MU_MAX = 1e21                          # GeV: top of the root search
MU_CAP = 10 ** TOL_LOG * KAP * GS_MAX  # 1.577e18 GeV: the highest window scale at the cap (sec. 4.6)
KMAX = 99                              # PROTOCOL sec. 2.2
KASYM = 31                             # PROTOCOL sec. 4.7
BUDGET = Fr(22)


def ff(x, n=4):
    return ('%.' + str(n) + 'f') % float(x)


def sets_str(lst):
    return ', '.join('(%d;%d,%d)' % (a, b, b) for a, b in lst)


# ---------------------------------------------------------------- exact group theory
GM4 = ((Fr(3, 4), Fr(1, 2), Fr(1, 4)), (Fr(1, 2), Fr(1), Fr(1, 2)), (Fr(1, 4), Fr(1, 2), Fr(3, 4)))


def ip4(l, m):
    return sum(l[i] * GM4[i][j] * m[j] for i in range(3) for j in range(3))


def c2_4(l):
    """SU(4) Casimir (lambda, lambda + 2 rho)/2, normalised so that C2(4) = 15/8 and C2(adjoint) = 4."""
    return (ip4(l, l) + 2 * ip4(l, (1, 1, 1))) / 2


def dim_4(l):
    a, b, c = l
    return (a + 1) * (b + 1) * (c + 1) * (a + b + 2) * (b + c + 2) * (a + b + c + 3) // 12


def t_4(l):
    return Fr(dim_4(l)) * c2_4(l) / 15


HW4 = {'1': (0, 0, 0), '4': (1, 0, 0), '4b': (0, 0, 1), '6': (0, 1, 0), '10': (2, 0, 0), '10b': (0, 0, 2),
       '15': (1, 0, 1), '20': (1, 1, 0), '20b': (0, 1, 1), '20p': (0, 2, 0), '20pp': (3, 0, 0), '20ppb': (0, 0, 3),
       '35': (4, 0, 0), '35b': (0, 0, 4), '36': (2, 0, 1), '36b': (1, 0, 2), '45': (2, 1, 0), '45b': (0, 1, 2),
       '84': (2, 0, 2)}
J0, JH, J1, J2 = Fr(0), Fr(1, 2), Fr(1), Fr(2)


def t_2(j):
    return j * (j + 1) * (2 * j + 1) / 3


def h_sug(r4, jL, jR, k4, kL, kR):
    return c2_4(HW4[r4]) / (k4 + 4) + jL * (jL + 1) / Fr(kL + 2) + jR * (jR + 1) / Fr(kR + 2)


def integrable(r4, jL, jR, k4, kL, kR):
    return sum(HW4[r4]) <= k4 and 2 * jL <= kL and 2 * jR <= kR


def c_sug_4(k):
    return Fr(15 * k, k + 4)


def c_sug_2(k):
    return Fr(3 * k, k + 2)


def strict_k2(k4, kL, kR):
    return k4 % 2 == 1 and (kL + kR) % 4 == 2


KOSTANT = [("(20',1,5)", '20p', J0, J2), ('(35,1,1)', '35', J0, J0), ('(45,1,3)', '45', J0, J1)]
CARRIERS = [('(10,1,3)', '10', J0, J1), ('(10b,3,1)', '10b', J1, J0), ('(10b,1,3)', '10b', J0, J1),
            ('(1,2,2)', '1', JH, JH), ('(4,2,1)', '4', JH, J0), ('(4b,1,2)', '4b', J0, JH)]
DDBAR = [('(%s,1,%d)' % (r, int(2 * j + 1)), r, J0, j) for r in ('1', '15', '84') for j in (J0, J1, J2)]


def s_pass(k4, k):
    return all(h_sug(r, a, b, k4, k, k) <= 1 and integrable(r, a, b, k4, k, k) for _, r, a, b in KOSTANT)


# ---------------------------------------------------------------- PART A: (S)
def part_A():
    print()
    print('PART A -- (S): the Kostant channels against the Sugawara bound; LR-symmetric strict-K2 sets, k4, k <= %d'
          % KMAX)
    sets_k2, S = [], []
    for k4 in range(1, KMAX + 1):
        for k in range(1, KMAX + 1):
            if strict_k2(k4, k, k):
                sets_k2.append((k4, k))
                if s_pass(k4, k):
                    S.append((k4, k))
    odd = all(a % 2 == 1 and b % 2 == 1 for a, b in sets_k2)
    print('  strict-K2 LR-symmetric sets in range: %d (all with k4 and k odd: %s); passing (S): %d'
          % (len(sets_k2), odd, len(S)))
    carr = all(h_sug(r, a, b, k4, k, k) <= 1 for (k4, k) in S for _, r, a, b in CARRIERS)
    print('  carriers (10,1,3), (10b,3,1), (10b,1,3), (1,2,2), (4,2,1), (4b,1,2) have h <= 1 at every (S) set: %s' % carr)
    kmin = {}
    for k4, k in S:
        kmin[k] = min(kmin.get(k, 10 ** 9), k4)
    print('  least k4 at each k: ' + ', '.join('k=%d: %d' % (k, kmin[k]) for k in sorted(kmin)[:8]) +
          '; for every k >= 11 in range: %s' % sorted({kmin[k] for k in kmin if k >= 11}))
    pareto = sorted(s for s in S if not any(t != s and t[0] <= s[0] and t[1] <= s[1] for t in S))
    print('  Pareto-minimal (S) sets: ' + sets_str(pareto))
    hgr = [(11, 9), (9, 11), (15, 7)]
    small = sorted(S, key=lambda s: (s[0] + 2 * s[1], s))[:8]
    print("  HG referee's first sets (11;9,9), (9;11,11), (15;7,7) pass (S): %s; smallest by k4 + 2k: %s"
          % (all(s in S for s in hgr), sets_str(small)))
    print('  at the Pareto-minimal sets (exact weights; slack = 1 - max Kostant h):')
    for k4, k in pareto:
        ws = [(n, h_sug(r, a, b, k4, k, k)) for n, r, a, b in KOSTANT]
        print('    (%d;%d,%d): ' % (k4, k, k) + '; '.join('%s %s = %s' % (n, w, ff(w)) for n, w in ws) +
              ' | slack %s' % (1 - max(w for _, w in ws)))
        dd = [(n, h_sug(r, a, b, k4, k, k)) for n, r, a, b in DDBAR]
        print('        Delta-Dbar channels not excluded: ' + ', '.join('%s %s' % (n, ff(w, 3)) for n, w in dd if w <= 1) +
              ' | excluded: ' + (', '.join(n for n, w in dd if w > 1) or 'none'))
        cs = [(n, h_sug(r, a, b, k4, k, k)) for n, r, a, b in CARRIERS]
        print('        carriers: ' + ', '.join('%s %s' % (n, ff(w, 3)) for n, w in cs))
    return S, pareto


# ---------------------------------------------------------------- PART B: (C)
CH4 = {1: (Fr(3), 'SU(4)_1'), 2: (Fr(5), 'SU(6)_1/C'), 3: (Fr(9), '3xSU(4)_1'), 4: (Fr(10), '2xSU(6)_1')}
CH2 = {1: (Fr(1), 'SU(2)_1'), 2: (Fr(3, 2), 'SO(3)_1'), 3: (Fr(3), '3xSU(2)_1'), 4: (Fr(2), 'SU(3)_1/C'),
       8: (Fr(4), '2xSU(3)_1')}


def minplus(single, K=KMAX):
    """Diagonal breaking (HLC family H): least total cost of blocks whose levels sum to n."""
    cost, last = [Fr(0)] + [None] * K, [None] * (K + 1)
    for n in range(1, K + 1):
        for l in sorted(single):
            c = single[l][0]
            if l <= n and cost[n - l] is not None and (cost[n] is None or cost[n - l] + c < cost[n]):
                cost[n], last[n] = cost[n - l] + c, l
    return cost, last


def blocks(single, last, n):
    out = []
    while n > 0:
        l = last[n]
        out.append('%s[%d]' % (single[l][1], l))
        n -= l
    return ' + '.join(out)


def lemmaF_singles(K=KMAX):
    """Lemma F's classical fixed-algebra blocks (PROTOCOL sec. 3.2 (b)-(d)) and E6, E7, E8 for SU(4) (sec. 3.2 (e))."""
    s4, s2 = {}, {}

    def put(d, l, c, lab):
        c = Fr(c)
        if 1 <= l <= K and (l not in d or c < d[l][0]):
            d[l] = (c, lab)
    for m in range(1, K + 1):
        put(s4, m, 4 * m - 1, 'A:su(4)x1_%d' % m)
        put(s4, 2 * m, 6 * m - 1, 'A:so(6)x1_%d' % m)
        put(s4, m, 3 * m, 'D:so(6)x1_%d' % m)
        put(s4, m, 4 * m, 'D:u(4)x1_%d' % m)
        put(s2, m, 2 * m - 1, 'A:su(2)x1_%d' % m)
        put(s2, 4 * m, 3 * m - 1, 'A:so(3)x1_%d' % m)
        put(s2, 2 * m, Fr(3 * m, 2), 'D:so(3)x1_%d' % m)
        put(s2, m, 2 * m, 'D:u(2),sp(1)x1_%d' % m)
    put(s2, 3, 4, 'D4-triality')
    for l, c, lab in ((1, 6, 'E6'), (2, 6, 'E6'), (1, 7, 'E7'), (2, 7, 'E7'), (1, 8, 'E8'), (2, 8, 'E8')):
        put(s4, l, c, lab)
    return s4, s2


def reach(blks, dmax, tcap):
    """dim -> set of total T over multisets of blocks (dim, T) of that total dimension, T <= tcap."""
    R = [set() for _ in range(dmax + 1)]
    R[0].add(Fr(0))
    for bd, bt in blks:
        for d in range(bd, dmax + 1):
            for t in list(R[d - bd]):
                if t + bt <= tcap:
                    R[d].add(t + bt)
    return R


def ca_singles(K=KMAX):
    """C-A: single-block embeddings into simple level-one WZW algebras (PROTOCOL sec. 3.3). Returns, for SU(4) and
    SU(2), dicts level -> (least c, label, conformal?) and the classical conformal levels found."""
    t4 = {r: t_4(HW4[r]) for r in HW4}
    su4 = [(dim_4(HW4[r]), t4[r]) for r in ('1', '4', '6', '10', '15', '20', '20p', '20pp')]
    so4 = [(1, Fr(0)), (6, t4['6']), (15, t4['15']), (20, t4['20p']), (8, 2 * t4['4']), (20, 2 * t4['10']),
           (40, 2 * t4['20']), (40, 2 * t4['20pp'])]
    sp4 = [(2, Fr(0)), (8, 2 * t4['4']), (12, 2 * t4['6']), (20, 2 * t4['10'])]
    js = [Fr(n, 2) for n in range(0, 44)]
    su2 = [(int(2 * j + 1), t_2(j)) for j in js if 2 * j + 1 <= 23]
    so2 = ([(int(2 * j + 1), t_2(j)) for j in js if j.denominator == 1 and 2 * j + 1 <= 44] +
           [(int(4 * j + 2), 2 * t_2(j)) for j in js if j.denominator == 2 and 4 * j + 2 <= 44])
    sp2 = ([(int(2 * j + 1), t_2(j)) for j in js if j.denominator == 2 and 2 * j + 1 <= 24] +
           [(int(4 * j + 2), 2 * t_2(j)) for j in js if j.denominator == 1 and j > 0 and 4 * j + 2 <= 24])
    res = {}
    for G, (sub, sob, spb, csug) in (('SU4', (su4, so4, sp4, c_sug_4)), ('SU2', (su2, so2, sp2, c_sug_2))):
        single = {}

        def put(l, c, lab):
            if l.denominator != 1:
                return
            l = int(l)
            if 1 <= l <= K and (l not in single or c < single[l][0]):
                single[l] = (c, lab, c == csug(l))
        R = reach(sub, 23, Fr(K, 2))
        for n in range(2, 24):
            for t in R[n]:
                if t > 0:
                    put(2 * t, Fr(n - 1), 'SU(%d)_1' % n)
        R = reach(sob, 44, Fr(K))
        for n in range(3, 45):
            for t in R[n]:
                if t > 0:
                    put(t, Fr(n, 2), 'SO(%d)_1' % n)
        R = reach(spb, 24, Fr(K, 2))
        for n2 in range(2, 25, 2):
            n = n2 // 2
            for t in R[n2]:
                if t > 0:
                    put(2 * t, Fr(n * (2 * n + 1), n + 2), 'Sp(%d)_1' % n2)
        conf_classical = sorted(l for l in single if single[l][2])
        if G == 'SU4':
            for H, c, idx in (('E6_1', Fr(6), (1, 2)), ('E7_1', Fr(7), (1, 2)), ('E8_1', Fr(8), (1, 2, 4)),
                              ('F4_1', Fr(26, 5), (1,))):
                for l in idx:
                    put(Fr(l), c, H)
        else:
            for l in (1, 3, 4, 28):
                put(Fr(l), Fr(14, 5), 'G2_1')
        res[G] = (single, conf_classical)
    return res


def part_B(S):
    print()
    print('PART B -- (C): least parent central charge c_par of SU(4)_k4 x SU(2)_k x SU(2)_k per construction class')
    cH4, lH4 = minplus(CH4)
    cH2, lH2 = minplus(CH2)
    f4, f2 = lemmaF_singles()
    cF4, _ = minplus(f4)
    cF2, _ = minplus(f2)
    same4 = all(cF4[n] == cH4[n] for n in range(1, KMAX + 1))
    same2 = all(cF2[n] == cH2[n] for n in range(1, KMAX + 1))
    odd_formula = all(cH4[n] == Fr(5, 2) * n + Fr(1, 2) for n in range(1, KMAX + 1, 2))
    print('  C-F (Lemma F, classical blocks): SU(4) costs equal C-H at every level <= %d: %s; SU(2): %s' % (KMAX, same4, same2))
    print('  C-H SU(4)_k4 cost = (5/2) k4 + 1/2 at every odd k4 <= %d: %s' % (KMAX, odd_formula))
    ca = ca_singles()
    sA4, conf4 = ca['SU4']
    sA2, conf2 = ca['SU2']
    cA4, lA4 = minplus(sA4)
    cA2, lA2 = minplus(sA2)
    sE4 = {l: v for l, v in sA4.items() if v[2]}
    sE2 = {l: v for l, v in sA2.items() if v[2]}
    cE4, lE4 = minplus(sE4)
    cE2, lE2 = minplus(sE2)
    print('  C-A conformal single blocks: SU(4) at %s; SU(2) (classical H) at %s; with G2_1: SU(2) at %s'
          % (', '.join('%d %s' % (l, sA4[l][1]) for l in conf4),
             ', '.join('%d %s' % (l, sA2[l][1]) for l in conf2),
             ', '.join('%d %s' % (l, sE2[l][1]) for l in sorted(sE2))))
    print('  C-A least single-block costs, SU(4) levels 1-16: ' +
          ', '.join('%d:%s(%s)' % (l, sA4[l][0], sA4[l][1]) for l in range(1, 17) if l in sA4))
    print('  C-A diagonal costs, SU(4)_k4 at k4 = 9, 11, 13, 15: %s' %
          ', '.join('%s [%s]' % (cA4[n], blocks(sA4, lA4, n)) for n in (9, 11, 13, 15)))
    cheapA2 = [(k, cA2[k]) for k in range(1, KMAX + 1, 2) if cA2[k] <= Fr(9, 2)]
    print('  C-A odd SU(2) levels with cost <= 9/2: ' + ', '.join('%d:%s' % kc for kc in cheapA2))
    rows = []
    for k4, k in S:
        cs = c_sug_4(k4) + 2 * c_sug_2(k)
        h = cH4[k4] + 2 * cH2[k]
        fb = cF4[k4] + 2 * c_sug_2(k)
        a = cA4[k4] + 2 * cA2[k]
        e = cE4[k4] + 2 * cE2[k]
        rows.append((k4, k, cs, h, fb, a, e))
    n_pass = lambda i: sum(1 for r in rows if r[i] <= BUDGET)
    print('  (S) sets passing (C): C-I (c(G_k) <= 22) %d of %d; C-H %d; C-F bound %d; C-A %d; C-E %d'
          % (n_pass(2), len(rows), n_pass(3), n_pass(4), n_pass(5), n_pass(6)))
    print('  least c_par over the (S) sets: C-H %s at %s; C-F bound %s at %s; C-A %s at %s; max c(G_k) %s'
          % tuple([min(r[3] for r in rows), sets_str([min(rows, key=lambda r: r[3])[:2]]),
                   min(r[4] for r in rows), sets_str([min(rows, key=lambda r: r[4])[:2]]),
                   min(r[5] for r in rows), sets_str([min(rows, key=lambda r: r[5])[:2]]),
                   ff(max(r[2] for r in rows), 3)]))
    print('  every (S) set passing C-A or C-E, with its cheapest realisation:')
    for k4, k, cs, h, fb, a, e in rows:
        if a <= BUDGET or e <= BUDGET:
            print('    (%d;%d,%d): c(G_k) %s; C-H %s; C-F >= %s; C-A %s = SU(4) [%s] + 2 x SU(2) [%s]; C-E %s (%s)'
                  % (k4, k, k, ff(cs, 3), h, ff(fb, 2), a, blocks(sA4, lA4, k4), blocks(sA2, lA2, k), e,
                     'pass' if e <= BUDGET else 'fail'))
    print('  the smallest (S) sets by k4 + 2k (c(G_k) | C-H | C-F bound | C-A | C-E):')
    for k4, k, cs, h, fb, a, e in sorted(rows, key=lambda r: (r[0] + 2 * r[1], r[:2]))[:10]:
        print('    (%d;%d,%d): %s | %s | %s | %s | %s' % (k4, k, k, ff(cs, 3), h, ff(fb, 2), a, e))
    cstat = {(r[0], r[1]): dict(H=r[3] <= BUDGET, F=r[4] <= BUDGET, A=r[5] <= BUDGET, E=r[6] <= BUDGET) for r in rows}
    return dict(cH4=cH4, cH2=cH2, conf4=conf4, conf2=conf2, sE2=sE2, sA2=sA2, cstat=cstat)


# ---------------------------------------------------------------- PART C: (G)
def ps_content(scalars):
    b, bab = ps_gauge_coeffs(FERMIONS_PS, scalars)
    return dict(scalars=scalars, b=b, bab=bab, c4s=0.0, cRs=0.0, a44=0.0, a4R=0.0, aRR=0.0, hRR=0.0)


PHI, DR, DL = ('1', '2', '2', 1), ('10', '1', '3', 1), ('10b', '3', '1', 1)
DBR, DBL = ('10b', '1', '3', 1), ('10', '3', '1', 1)
XFIELDS = [('20p', '1', '5', 1), ('20p', '5', '1', 1), ('35', '1', '1', 2), ('45', '1', '3', 1), ('45b', '1', '3', 1),
           ('45', '3', '1', 1), ('45b', '3', '1', 1)]
CONT = {'G-min': ps_content([PHI, DR, DL]),
        'G-conj': ps_content([PHI, DR, DL, DBR, DBL]),
        'G-X': ps_content([PHI, DR, DL, DBR, DBL] + XFIELDS),
        'G-asym': ps_content([PHI, DR]),
        'B-fam': ps_content([])}
COMPOSITE = [('1', '2', '2', 1), ('4', '1', '2', 1)]
TLR_LR = ps_content(COMPOSITE + [('15', '1', '1', 0.5), ('1', '1', '3', 0.5), ('4', '2', '1', 1), ('1', '3', '1', 0.5)])
TLR_LR0 = ps_content(COMPOSITE + [('4', '2', '1', 1)])


def P_RUN(C):
    return dict(gl=2, content=C, has_s=False, has_N=False, freeze_quartics=True)


def match_up(ysm):
    """SM -> PS at m_R, tree level (PTE match_ps_to_sm inverted): g4 = g3, gL = g2, 1/gR^2 = (5/3)/g1^2 - (2/3)/g3^2."""
    g1, g2, g3, yt = ysm
    return [g3, g2, 1.0 / math.sqrt((5.0 / 3.0) / g1 ** 2 - (2.0 / 3.0) / g3 ** 2), yt]


def find_mr0():
    f = lambda L: (lambda y: AI(y[2]) - AI(y[1]))(match_up(run_sm(math.exp(L), loops=2)))
    return math.exp(brentq(f, math.log(1e10), math.log(1e16), xtol=1e-13))


def _strong(t, y, P):
    return min(AI(y[0]), AI(y[1]), AI(y[2])) - 1.0


_strong.terminal = True


def ps_path(mR, C, mu_max=MU_MAX):
    y0 = match_up(run_sm(mR, loops=2)) + [0.0] * 5
    return solve_ivp(ps_rhs, (math.log(mR), math.log(mu_max)), y0, args=(P_RUN(C),), dense_output=True,
                     events=_strong, **OPT)


def path_grid(s, n=2400):
    Ls = np.linspace(s.t[0], s.t[-1], n)
    Y = s.sol(Ls)
    return Ls, AI(Y[0]), AI(Y[1])


def roots(s, grid, k4, k):
    """Every root of a4/k4 - aL/k on the path s (PROTOCOL sec. 4.7), from a precomputed path_grid."""
    Ls, A4, AL = grid
    F = A4 / k4 - AL / k
    f = lambda L: AI(s.sol(L)[0]) / k4 - AI(s.sol(L)[1]) / k
    out = []
    for i in range(len(Ls) - 1):
        if F[i] == 0.0:
            out.append(Ls[i])
        elif F[i] * F[i + 1] < 0:
            out.append(brentq(f, Ls[i], Ls[i + 1], xtol=1e-12))
    return out


def point(k4, k, L, y, mR):
    a4, aL, aR = AI(y[0]), AI(y[1]), AI(y[2])
    gs = math.sqrt(4 * math.pi * k / aL)
    Ms = KAP * gs
    mism = math.log10(math.exp(L) / Ms)
    return dict(k4=k4, k=k, mu=math.exp(L), mR=mR, a4=a4, aL=aL, aR=aR, gs=gs, Ms=Ms, mism=mism,
                win=(abs(mism) <= TOL_LOG and gs <= GS_MAX and math.exp(L) > mR))


def cflag(cstat, k4, k):
    c = cstat.get((k4, k))
    return 'C: H %s F %s A %s E %s' % tuple('y' if c[x] else 'n' for x in 'HFAE') if c else 'C: (not an (S) set)'


def report_points(name, pts, cstat, nshow=12):
    win = [p for p in pts if p['win']]
    print('  %s: %d roots for (S) sets; window points at the cap: %s' %
          (name, len(pts), ', '.join('(%d;%d,%d) g_s %.3f %+0.3f' % (p['k4'], p['k'], p['k'], p['gs'], p['mism'])
                                     for p in win) or 'NONE'))
    ins = [p for p in pts if abs(p['mism']) <= TOL_LOG and p['mu'] > p['mR']]
    if ins:
        p = min(ins, key=lambda q: q['gs'])
        print('    flip 1, least cap admitting a window point (tolerance 0.3): g_s %.4f at (%d;%d,%d), mu %.3e, '
              'log10 %+0.3f [%s]' % (p['gs'], p['k4'], p['k'], p['k'], p['mu'], p['mism'], cflag(cstat, p['k4'], p['k'])))
    else:
        print('    flip 1: no root lies within tolerance 0.3 at any g_s')
    cap = [p for p in pts if p['gs'] <= GS_MAX]
    if cap:
        p = min(cap, key=lambda q: abs(q['mism']))
        print('    flip 2, least tolerance admitting a point at g_s <= 1.5: %.3f decades at (%d;%d,%d), mu %.3e, g_s %.3f'
              ' [%s]' % (abs(p['mism']), p['k4'], p['k'], p['k'], p['mu'], p['gs'], cflag(cstat, p['k4'], p['k'])))
    else:
        print('    flip 2: no root has g_s <= 1.5 at any tolerance')
    print('    nearest roots by |log10(mu/M_s)| (levels, mu, M_s, log10, g_s, 1/a4, 1/aL):')
    for p in sorted(pts, key=lambda q: (abs(q['mism']), q['gs']))[:nshow]:
        print('      (%2d;%2d,%2d) mu %.3e  M_s %.3e  %+0.3f  g_s %.3f  1/a4 %.2f  1/aL %.2f %s'
              % (p['k4'], p['k'], p['k'], p['mu'], p['Ms'], p['mism'], p['gs'], p['a4'], p['aL'],
                 '<- WINDOW' if p['win'] else ''))
    return win


def asym_cross(mR, C):
    """G-asym: the first scale above mR where aL = aR, with (L, 1/a4, 1/aL) there; None if none below MU_MAX."""
    s = ps_path(mR, C)
    Ls = np.linspace(s.t[0], s.t[-1], 1200)
    Y = s.sol(Ls)
    D = AI(Y[2]) - AI(Y[1])
    if D[0] <= 0:                     # m_R >= m_R0: aR <= aL at m_R and the gap only grows, so no crossing above
        return None
    for i in range(len(Ls) - 1):
        if D[i] * D[i + 1] <= 0:
            g = lambda L: AI(s.sol(L)[2]) - AI(s.sol(L)[1])
            L = brentq(g, Ls[i], Ls[i + 1], xtol=1e-12) if D[i] * D[i + 1] < 0 else Ls[i + 1]
            y = s.sol(L)
            return L, AI(y[0]), AI(y[1]), y
    return None


def part_C(S, cst, MR0):
    print()
    print('PART C -- (G): tree-level matching a4/k4 = aL/k at mu on the record\'s two-loop running; window |log10(mu/M_s)|'
          ' <= %.1f, g_s <= %.1f, M_s = %.3g g_s GeV' % (TOL_LOG, GS_MAX, KAP))
    for name in ('G-min', 'G-conj', 'G-X', 'G-asym', 'B-fam'):
        print('  %-7s b = %s' % (name, np.round(CONT[name]['b'], 4)))
    print('  m_R0 = %.4e GeV (gL = gR on the SM data)' % MR0)
    win_all = {}
    for name in ('G-min', 'G-conj', 'G-X'):
        s = ps_path(MR0, CONT[name])
        end = math.exp(s.t[-1])
        grid_s = path_grid(s)
        pts = []
        for (k4, k) in S:
            for L in roots(s, grid_s, k4, k):
                pts.append(point(k4, k, L, s.sol(L), MR0))
        print()
        print('  content %s: path from m_R0 to %.3e GeV%s' % (name, end, ' (stopped: some 1/alpha reached 1)'
                                                               if s.status == 1 else ''))
        win_all[name] = report_points(name, pts, cst)
    # G-asym (two-dimensional)
    print()
    t0 = time.time()
    C = CONT['G-asym']
    grid = np.linspace(math.log(1e4), math.log(MR0 * 0.999), 48)
    vals = [asym_cross(math.exp(L), C) for L in grid]
    nval = sum(v is not None for v in vals)
    sets = [s for s in S if s[0] <= KASYM and s[1] <= KASYM]
    pts = []
    for (k4, k) in sets:
        F = [None if v is None else v[1] / k4 - v[2] / k for v in vals]
        for i in range(len(grid) - 1):
            if F[i] is None or F[i + 1] is None or F[i] * F[i + 1] > 0:
                continue
            try:
                g = lambda L: (lambda v: v[1] / k4 - v[2] / k)(asym_cross(math.exp(L), C))
                Lm = brentq(g, grid[i], grid[i + 1], xtol=1e-9)
                v = asym_cross(math.exp(Lm), C)
                pts.append(point(k4, k, v[0], v[3], math.exp(Lm)))
            except Exception as exc:
                print('    G-asym root at (%d;%d,%d) between grid points %d-%d not refined: %r' % (k4, k, k, i, i + 1, exc))
    print('  content G-asym (sensitivity; m_R free, mu where aL = aR; %d of %d m_R grid points have a crossing; '
          '%d (S) sets with k4, k <= %d; %.0f s):' % (nval, len(grid), len(sets), KASYM, time.time() - t0))
    report_points('G-asym', pts, cst, nshow=8)
    if pts:
        print('    G-asym m_R at the nearest roots: ' + ', '.join('(%d;%d,%d) %.2e' % (p['k4'], p['k'], p['k'], p['mR'])
                                                            for p in sorted(pts, key=lambda q: abs(q['mism']))[:6]))
    # bound check (sec. 4.6)
    print()
    print('  bound check (sec. 4.6), content B-fam (families only), at MU_CAP = %.4e GeV:' % MU_CAP)
    rows = []
    for mR in (200.0, 1e4, 1e8, 1e12, MR0):
        s = ps_path(mR, CONT['B-fam'], mu_max=MU_CAP)
        y = s.sol(math.log(MU_CAP))
        rows.append((mR, AI(y[0]), AI(y[1])))
        print('    m_R %.3e: 1/a4 %.3f, 1/aL %.3f' % (mR, AI(y[0]), AI(y[1])))
    ysm = run_sm(MU_CAP, loops=2)
    print('    SM only up to MU_CAP: 1/a3 %.3f, 1/a2 %.3f' % (AI(ysm[2]), AI(ysm[1])))
    a4max = max([r[1] for r in rows] + [AI(ysm[2])])
    aLmax = max([r[2] for r in rows] + [AI(ysm[1])])
    need_L9 = 4 * math.pi * 9 / GS_MAX ** 2
    need_415 = 4 * math.pi * 15 / GS_MAX ** 2
    okL, ok4 = aLmax < need_L9, a4max < need_415
    print('    max 1/aL %.3f < %.3f needed by the cap at k = 9 (so g_s >= %.4f at k >= 9): %s'
          % (aLmax, need_L9, math.sqrt(4 * math.pi * 9 / aLmax), okL))
    print('    max 1/a4 %.3f < %.3f needed at k4 >= 15 (k = 7; k = 5 needs %.1f): %s'
          % (a4max, need_415, 4 * math.pi * 39 / GS_MAX ** 2, ok4))
    return win_all, okL and ok4


# ---------------------------------------------------------------- controls
def controls():
    print()
    print('CONTROLS')
    ok = True
    me = pathlib.Path(__file__).read_bytes().split(b'\n')

    def block(tag):
        i, j = me.index(b'# >>> ' + tag), me.index(b'# <<< ' + tag)
        return me[i + 1:j]
    k0 = (block(b'ENGINE-SM') == SRC_SM.read_bytes().split(b'\n')[9:126] and
          block(b'ENGINE-PS') == SRC_PS.read_bytes().split(b'\n')[218:330])
    print('[%s] KH-0 ENGINE-SM = two_step_line_2loop.py l.10-126 and ENGINE-PS = pt_engine.py l.219-330, byte for byte'
          % ('PASS' if k0 else 'FAIL'))
    ok &= k0
    print('[PASS] KH-1 SM engine validation (b and B of the SM, asserted at import)')
    MR0 = find_mr0()
    g = match_up(run_sm(MR0, loops=2))
    k2 = abs(MR0 / 4.518e13 - 1) < 0.03 and abs(g[1] - 0.540744) < 2e-3
    print('[%s] KH-2 m_R0 = %.4e GeV, gL = gR = %.6f there (TLR LR.3: 4.518e13, 0.540744; tol 3 %%, 2e-3)'
          % ('PASS' if k2 else 'FAIL', MR0, g[1]))
    ok &= k2
    tab = all(abs(SU4R[r][0] - dim_4(HW4[r])) < 1e-12 and abs(SU4R[r][1] - float(t_4(HW4[r]))) < 1e-12 and
              abs(SU4R[r][2] - float(c2_4(HW4[r]))) < 1e-12 for r in SU4R)
    tab &= all(abs(SU2R[r][0] - (2 * j + 1)) < 1e-12 and abs(SU2R[r][1] - float(t_2(j))) < 1e-12 and
               abs(SU2R[r][2] - float(j * (j + 1))) < 1e-12 for r, j in (('1', J0), ('2', JH), ('3', J1), ('5', J2)))
    b, B = CONT['G-min']['b'], CONT['G-min']['bab']
    k3 = (tab and np.allclose(b, [-14 / 3, 11 / 3, 11 / 3], atol=1e-9) and abs(B[0, 0] - 1759 / 6) < 1e-9 and
          abs(B[0, 1] - 153 / 2) < 1e-9 and abs(B[0, 2] - 153 / 2) < 1e-9)
    print('[%s] KH-3 SU4R/SU2R entries = exact (dim, T, C2) (%d + 4 entries); G-min b = %s, B_44 = %.6f (1759/6), '
          'B_4L = %.4f, B_4R = %.4f (153/2)' % ('PASS' if k3 else 'FAIL', len(SU4R), np.round(b, 6), B[0, 0], B[0, 1],
                                               B[0, 2]))
    ok &= k3
    k4ok = True
    for lab, C, lam0, g0 in (('LR', TLR_LR, 1.345e15, 0.53447), ('LR0', TLR_LR0, 1.138e15, 0.53368)):
        s = ps_path(MR0, C, mu_max=1e18)
        f = lambda L: AI(s.sol(L)[0]) - AI(s.sol(L)[1])
        Ls = np.linspace(s.t[0], s.t[-1], 2000)
        F = [f(L) for L in Ls]
        i = next(i for i in range(len(Ls) - 1) if F[i] * F[i + 1] < 0)
        L = brentq(f, Ls[i], Ls[i + 1], xtol=1e-12)
        gg = s.sol(L)[0]
        good = abs(math.exp(L) / lam0 - 1) < 0.10 and abs(gg / g0 - 1) < 0.005
        k4ok &= good
        print('     KH-4 %s: g4 = gL = gR at %.4e GeV with g = %.5f (TLR: %.3e, %.5f) %s'
              % (lab, math.exp(L), gg, lam0, g0, 'ok' if good else 'OUT OF TOLERANCE'))
    print('[%s] KH-4 TLR LR.3 equal-coupling points (tol 10 %% in Lambda, 0.5 %% in g)' % ('PASS' if k4ok else 'FAIL'))
    ok &= k4ok
    w = [h_sug(r, a, bb, 5, 5, 5) for _, r, a, bb in KOSTANT] + [h_sug('10', J0, J1, 5, 5, 5)]
    six = [(3, 9), (3, 11), (3, 13), (5, 7), (5, 5), (3, 7)]
    rng = [(min(h_sug(r, a, bb, k4, k, k) for k4, k in six), max(h_sug(r, a, bb, k4, k, k) for k4, k in six))
           for _, r, a, bb in KOSTANT]
    k5 = (w == [Fr(32, 21), Fr(4, 3), Fr(74, 63), Fr(11, 14)] and
          rng == [(Fr(44, 35), Fr(32, 21)), (Fr(4, 3), Fr(12, 7)), (Fr(10, 9), Fr(86, 63))])
    print('[%s] KH-5 weights at (5;5,5): %s; ranges over HLC\'s six rows: %s' %
          ('PASS' if k5 else 'FAIL', ', '.join(str(x) for x in w), ', '.join('%s-%s' % r for r in rng)))
    ok &= k5
    cH4, _ = minplus(CH4)
    cH2, _ = minplus(CH2)
    hlc = {(3, 9): 18, (3, 11): 21, (3, 13): 22, (5, 7): 22, (5, 5): 19, (3, 7): 17, (3, 5): 14, (5, 3): 18, (3, 3): 13}
    got = {s: cH4[s[0]] + 2 * cH2[s[1]] for s in hlc}
    k6 = all(got[s] == hlc[s] for s in hlc)
    print('[%s] KH-6 C-H parent c at HLC R6\'s nine rows: %s' % ('PASS' if k6 else 'FAIL',
                                                                 ', '.join('(%d;%d,%d) %s' % (a, b_, b_, got[(a, b_)])
                                                                           for a, b_ in hlc)))
    ok &= k6
    ca = ca_singles()
    s4, conf4 = ca['SU4']
    s2, conf2 = ca['SU2']
    k7 = (conf4 == [1, 2, 4, 6, 8] and conf2 == [1, 2, 4, 10] and s2[28][2] and s2[28][1] == 'G2_1')
    print('[%s] KH-7 conformal single blocks: SU(4) at %s, SU(2) (classical) at %s, SU(2)_28 in %s conformal: %s'
          % ('PASS' if k7 else 'FAIL', conf4, conf2, s2[28][1], s2[28][2]))
    ok &= k7
    k8 = True
    for name in ('G-min', 'G-conj'):
        s = ps_path(MR0, CONT[name])
        Y = s.sol(np.linspace(s.t[0], s.t[-1], 400))
        dev = float(np.max(np.abs(AI(Y[2]) - AI(Y[1]))))
        k8 &= dev < 1e-8
        print('     KH-8 %s: max |aR - aL| along the path %.2e' % (name, dev))
    print('[%s] KH-8 left-right symmetry of the decisive contents' % ('PASS' if k8 else 'FAIL'))
    ok &= k8
    return ok, MR0


if __name__ == '__main__':
    ok, MR0 = controls()
    if not ok:
        print('VERDICT: HGL-ERROR (a control failed)')
    elif CONTROLS_ONLY:
        print('(controls only; the test was not run)')
    else:
        S, pareto = part_A()
        cinfo = part_B(S)
        win_all, bound_ok = part_C(S, cinfo['cstat'], MR0)
        dec = win_all['G-min'] + win_all['G-conj']
        print()
        print('SUMMARY')
        print('  (S) sets with k4, k <= %d: %d; Pareto-minimal: %s' % (KMAX, len(S), sets_str(pareto)))
        print('  window points at g_s <= %.1f in the decisive contents G-min, G-conj: %s' %
              (GS_MAX, ', '.join('(%d;%d,%d)' % (p['k4'], p['k'], p['k']) for p in dec) or 'NONE'))
        print('  sec. 4.6 bound at two loops on B-fam: %s' % ('holds' if bound_ok else 'FAILS'))
        if dec:
            print('VERDICT: HGL-MB candidate(s) -- LEAD needs a named construction forcing the X fields (REPORT)')
        else:
            print('VERDICT: HGL-DEAD' + ('' if bound_ok else ' (for k4, k <= %d only: the sec. 4.6 bound failed)' % KMAX))
    print('run time %.0f s' % (time.time() - T_START))
