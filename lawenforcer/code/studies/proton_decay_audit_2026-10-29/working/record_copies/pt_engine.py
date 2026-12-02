"""pt_engine.py -- shared renormalisation-group engine for the frozen predictive tests A and C.

Protocol: RESULTS_2026-09-24_predictive_tests.md (sections 0, A, C, D).  Every script that imports this module must
call startup(__file__) first; it recomputes the sha256 of the frozen prefix, prints it and aborts on mismatch.

CONVENTIONS (stated once, used everywhere)
- t = ln(mu/GeV); every beta function below is dX/dt.  MS-bar throughout.
- SM phase: g1 = sqrt(5/3) gY (GUT normalisation), g2, g3, y_t, lambda with V = -m^2|H|^2/2 + lambda |H|^4.
  SM RGEs: Buttazzo et al., JHEP 12 (2013) 089, app. B, eqs. (96)-(103), written there as d(g^2)/d ln mu^2 etc.
  Conversion used here: dg/dt = [dg^2/dln mu^2]/g ; dy_t/dt = [dy_t^2/dln mu^2]/y_t ; dlambda/dt = 2 [dlambda/dln mu^2].
- PS phase (SU(4) x SU(2)_L x SU(2)_R): g4, gL, gR, y_t, y_nu, f, lam_h, lam_hs, lam_s with
     V4 = (lam_h h^4 + 2 lam_hs h^2 s^2 + lam_s s^4)/4   (h, s canonically normalised real fields; |h_u|^2 = h^2/2),
     L_Y = -y_t (Q_L h_u~ t_R) - y_nu (L_L h_u~ N) - f s N N / 2 + h.c.   (M_N = f w, <s> = w).
  So lam_h equals the SM lambda of the light doublet (lambda |H|^4 = lam_h h^4/4).
- Gauge contributions of the scalars use their full PS multiplets: h in (1,2,2), s in (4,1,2) [secondary model:
  s in (10,1,3)].  Scalar-loop and Yukawa-loop contributions use the reduced field set of the protocol
  (h_u complex SU(2)_L doublet, s one real field, y_t, y_nu, f).  See the report for the derivation and checks.

One-loop general formulas (Machacek-Vaughn / Luo-Wang-Xiao hep-ph/0211440), real scalars phi_a, Weyl fermions,
V = lambda_abcd phi^4/4!, L = -(1/2) Y^a_ij psi_i psi_j phi_a:
  16pi^2 beta_abcd = Lambda2 - 8 kappa H + 3 A + LambdaY - 3 LambdaS   (kappa = 1/2)
  16pi^2 beta_Y^a  = 1/2 [Y2(F)^T Y^a + Y^a Y2(F)] + 2 Y^b Y^a+ Y^b + Y^b Re Tr(Y^b+ Y^a) - 3 [C2(F)^T Y^a + Y^a C2(F)]
Two-loop gauge (general product group; SM-normalised check in the controls):
  dg_a/dt = g_a^3/(16pi^2) b_a + g_a^3/(16pi^2)^2 [ sum_b b_ab g_b^2 - (1/d(G_a)) Tr( C2_a(F) sum_b Y^b Y^b+ ) ].
"""
import sys, pathlib, hashlib, json, math, time
HERE = pathlib.Path(__file__).resolve().parent
pass  # AUDIT COPY: scripts/_deps not put on sys.path (python 3.11 uses the system numpy/scipy)
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import root, brentq

ROOT = HERE.parent
RESULTS = ROOT / 'results'
PROTO = ROOT / 'RESULTS_2026-09-24_predictive_tests.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = '6d106cca5e7200e1b4d12f935cba4a6e525da9da4d2ee31b926265f08836413f'
PI = math.pi
K1 = 1.0 / (16 * PI * PI)


# ----------------------------------------------------------------------------------------------------------------
# 0. start-up: frozen-prefix hash
# ----------------------------------------------------------------------------------------------------------------
def protocol_hash():
    data = PROTO.read_bytes()
    i = data.index(MARKER)
    return hashlib.sha256(data[:i + len(MARKER)]).hexdigest()


def startup(script_file):
    h = protocol_hash()
    print('frozen_prefix_sha256 =', h, flush=True)
    if h != EXPECTED_SHA:
        print('ABORT: frozen prefix hash differs from', EXPECTED_SHA, flush=True)
        sys.exit(2)
    print('frozen_prefix_check = PASS', flush=True)
    for f in (script_file, __file__):
        p = pathlib.Path(f).resolve()
        print('source_sha256', p.name, '=', hashlib.sha256(p.read_bytes()).hexdigest(), flush=True)
    print('python', sys.version.split()[0], 'numpy', np.__version__, flush=True)
    print('run_started', time.strftime('%Y-%m-%d %H:%M:%S'), flush=True)
    return h


# ----------------------------------------------------------------------------------------------------------------
# 1. inputs (protocol section 0)
# ----------------------------------------------------------------------------------------------------------------
INPUTS = dict(Mt=172.57, sMt=0.29, Mh=125.20, sMh=0.11, alphas=0.1180, salphas=0.0009,
              MW=80.3692, sMW=0.0133, MZ=91.1880, v=246.22)
MPL = 1.22e19          # Planck mass used by Buttazzo et al. (61) and by C.0
MPL_RED = 2.435e18     # reduced Planck mass (C.1, C.2)
V_EW = 246.22


def buttazzo_couplings(Mt, Mh, alphas, MW, dlam=0.0, dyt=0.0):
    """Buttazzo et al. eqs. (55), (57)-(60): MS-bar couplings at mu = M_t (pole).  dlam, dyt: theory shifts (V6)."""
    lam = 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34) + dlam
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (alphas - 0.1184) / 0.0007 + dyt
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (alphas - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return dict(lam=lam, yt=yt, g1=math.sqrt(5.0 / 3.0) * gY, g2=g2, g3=g3, gY=gY)


def invert_pole(lam, yt, alphas, dlam=0.0, dyt=0.0):
    """Joint inversion of (55) and (57): given MS-bar (lambda, y_t) at mu = M_t, return (M_h, M_t) pole."""
    Mt = 173.34 + (yt - 0.93690 + 0.00042 * (alphas - 0.1184) / 0.0007 - dyt) / 0.00556
    Mh = 125.15 + (lam - 0.12604 + 0.00004 * (Mt - 173.34) - dlam) / 0.00206
    return Mh, Mt


def buttazzo_61(Mt, Mh, alphas, MW):
    """Buttazzo et al. eqs. (61a)-(61e): SM couplings at M_Pl = 1.22e19 GeV."""
    return dict(g1=0.6154 + 0.0003 * (Mt - 173.34) - 0.0006 * (MW - 80.384) / 0.014,
                g2=0.5055,
                g3=0.4873 + 0.0002 * (alphas - 0.1184) / 0.0007,
                yt=0.3825 + 0.0051 * (Mt - 173.34) - 0.0021 * (alphas - 0.1184) / 0.0007,
                lam=-0.0143 - 0.0066 * (Mt - 173.34) + 0.0018 * (alphas - 0.1184) / 0.0007 + 0.0029 * (Mh - 125.15))


def buttazzo_64(Mt, alphas):
    """Buttazzo et al. eq. (64): absolute-stability bound on M_h (central value; +-0.3 GeV theory)."""
    return 129.6 + 2.0 * (Mt - 173.34) - 0.5 * (alphas - 0.1184) / 0.0007


# ----------------------------------------------------------------------------------------------------------------
# 2. SM renormalisation group equations, Buttazzo et al. app. B (1, 2, 3 loops; 4-loop QCD optional)
# ----------------------------------------------------------------------------------------------------------------
def sm_beta_sq(G1, G2, G3, T, L, B=0.0, TA=0.0, loops=2, qcd4=False):
    """Returns d/d ln mu^2 of (g1^2, g2^2, g3^2, y_t^2, lambda, y_b^2, y_tau^2).  G = g^2, T = y_t^2 etc."""
    a = K1
    dG1 = G1 * G1 * a * (41.0 / 10.0)
    dG2 = G2 * G2 * a * (-19.0 / 6.0)
    dG3 = G3 * G3 * a * (-7.0)
    dL = a * (L * (12 * L + 6 * T + 6 * B + 2 * TA - 9 * G2 / 2 - 9 * G1 / 10) - 3 * T * T - 3 * B * B - TA * TA
              + 9 * G2 * G2 / 16 + 27 * G1 * G1 / 400 + 9 * G2 * G1 / 40)
    dT = T * a * (9 * T / 2 + 3 * B / 2 + TA - 8 * G3 - 9 * G2 / 4 - 17 * G1 / 20)
    dB = B * a * (3 * T / 2 + 9 * B / 2 + TA - 8 * G3 - 9 * G2 / 4 - G1 / 4)
    dTA = TA * a * (3 * T + 3 * B + 5 * TA / 2 - 9 * G2 / 4 - 9 * G1 / 4)
    if loops >= 2:
        a2 = a * a
        dG1 += G1 * G1 * a2 * (44 * G3 / 5 + 27 * G2 / 10 + 199 * G1 / 50 - 17 * T / 10 - B / 2 - 3 * TA / 2)
        dG2 += G2 * G2 * a2 * (12 * G3 + 35 * G2 / 6 + 9 * G1 / 10 - 3 * T / 2 - 3 * B / 2 - TA / 2)
        dG3 += G3 * G3 * a2 * (-26 * G3 + 9 * G2 / 2 + 11 * G1 / 10 - 2 * T - 2 * B)
        dL += a2 * (L * L * (-156 * L - 72 * T - 72 * B - 24 * TA + 54 * G2 + 54 * G1 / 5)
                    + L * T * (-3 * T / 2 - 21 * B + 40 * G3 + 45 * G2 / 4 + 17 * G1 / 4)
                    + L * B * (-3 * B / 2 + 40 * G3 + 45 * G2 / 4 + 5 * G1 / 4)
                    + L * TA * (-TA / 2 + 15 * G2 / 4 + 15 * G1 / 4)
                    + L * (-73 * G2 * G2 / 16 + 1887 * G1 * G1 / 400 + 117 * G2 * G1 / 40)
                    + T * T * (15 * T - 3 * B - 16 * G3 - 4 * G1 / 5)
                    + T * (-9 * G2 * G2 / 8 - 171 * G1 * G1 / 200 + 63 * G2 * G1 / 20)
                    + B * B * (-3 * T + 15 * B - 16 * G3 + 2 * G1 / 5)
                    + B * (-9 * G2 * G2 / 8 + 9 * G1 * G1 / 40 + 27 * G2 * G1 / 20)
                    + TA * TA * (5 * TA - 6 * G1 / 5)
                    + TA * (-3 * G2 * G2 / 8 - 9 * G1 * G1 / 8 + 33 * G2 * G1 / 20)
                    + 305 * G2 ** 3 / 32 - 3411 * G1 ** 3 / 4000 - 289 * G2 * G2 * G1 / 160 - 1677 * G2 * G1 * G1 / 800)
        dT += T * a2 * (T * (-12 * T - 11 * B / 4 - 9 * TA / 4 - 12 * L + 36 * G3 + 225 * G2 / 16 + 393 * G1 / 80)
                        + B * (-B / 4 + 5 * TA / 4 + 4 * G3 + 99 * G2 / 16 + 7 * G1 / 80)
                        + TA * (-9 * TA / 4 + 15 * G2 / 8 + 15 * G1 / 8)
                        + 6 * L * L - 108 * G3 * G3 - 23 * G2 * G2 / 4 + 1187 * G1 * G1 / 600
                        + 9 * G3 * G2 + 19 * G3 * G1 / 15 - 9 * G2 * G1 / 20)
        dB += B * a2 * (T * (-T / 4 - 11 * B / 4 + 5 * TA / 4 + 4 * G3 + 99 * G2 / 16 + 91 * G1 / 80)
                        + B * (-12 * B - 9 * TA / 4 - 12 * L + 36 * G3 + 225 * G2 / 16 + 237 * G1 / 80)
                        + TA * (-9 * TA / 4 + 15 * G2 / 8 + 15 * G1 / 8)
                        + 6 * L * L - 108 * G3 * G3 - 23 * G2 * G2 / 4 - 127 * G1 * G1 / 600
                        + 9 * G3 * G2 + 31 * G3 * G1 / 15 - 27 * G2 * G1 / 20)
        dTA += TA * a2 * (6 * L * L - 23 * G2 * G2 / 4 + 1371 * G1 * G1 / 200 + 27 * G2 * G1 / 20
                          + T * (-27 * T / 4 + 3 * B / 2 - 27 * TA / 4 + 20 * G3 + 45 * G2 / 8 + 17 * G1 / 8)
                          + B * (-27 * B / 4 - 27 * TA / 4 + 20 * G3 + 45 * G2 / 8 + 5 * G1 / 8)
                          + TA * (-3 * TA - 12 * L + 165 * G2 / 16 + 537 * G1 / 80))
    if loops >= 3:
        a3 = a * a * a
        dG1 += G1 * G1 * a3 * (T * (189 * T / 16 - 29 * G3 / 5 - 471 * G2 / 32 - 2827 * G1 / 800)
                               + L * (-9 * L / 5 + 9 * G2 / 10 + 27 * G1 / 50)
                               + 297 * G3 * G3 / 5 + 789 * G2 * G2 / 64 - 388613 * G1 * G1 / 24000
                               - 3 * G3 * G2 / 5 - 137 * G3 * G1 / 75 + 123 * G2 * G1 / 160)
        dG2 += G2 * G2 * a3 * (T * (147 * T / 16 - 7 * G3 - 729 * G2 / 32 - 593 * G1 / 160)
                               + L * (-3 * L + 3 * G2 / 2 + 3 * G1 / 10)
                               + 81 * G3 * G3 + 324953 * G2 * G2 / 1728 - 5597 * G1 * G1 / 1600
                               + 39 * G3 * G2 - G3 * G1 / 5 + 873 * G2 * G1 / 160)
        dG3 += G3 * G3 * a3 * (T * (15 * T - 40 * G3 - 93 * G2 / 8 - 101 * G1 / 40)
                               + 65 * G3 * G3 / 2 + 109 * G2 * G2 / 8 - 523 * G1 * G1 / 120
                               + 21 * G3 * G2 + 77 * G3 * G1 / 15 - 3 * G2 * G1 / 40)
        dL += a3 * (L ** 3 * (6011.35 * L + 873 * T - 387.452 * G2 - 77.490 * G1)
                    + L * L * T * (1768.26 * T + 160.77 * G3 - 359.539 * G2 - 63.869 * G1)
                    + L * L * (-790.28 * G2 * G2 - 185.532 * G1 * G1 - 316.64 * G2 * G1)
                    + L * T * T * (-223.382 * T - 662.866 * G3 - 5.470 * G2 - 21.015 * G1)
                    + L * T * (356.968 * G3 * G3 - 319.664 * G2 * G2 - 74.8599 * G1 * G1 + 15.1443 * G3 * G2
                               + 17.454 * G3 * G1 + 5.615 * G2 * G1)
                    + L * G2 * G2 * (-57.144 * G3 + 865.483 * G2 + 79.638 * G1)
                    + L * G1 * G1 * (-8.381 * G3 + 61.753 * G2 + 28.168 * G1)
                    + T ** 3 * (-243.149 * T + 250.494 * G3 + 74.138 * G2 + 33.930 * G1)
                    + T * T * (-50.201 * G3 * G3 + 15.884 * G2 * G2 + 15.948 * G1 * G1 + 13.349 * G3 * G2
                               + 17.570 * G3 * G1 - 70.356 * G2 * G1)
                    + T * G3 * (16.464 * G2 * G2 + 1.016 * G1 * G1 + 11.386 * G2 * G1)
                    + T * G2 * G2 * (62.500 * G2 + 13.041 * G1)
                    + T * G1 * G1 * (10.627 * G2 + 11.117 * G1)
                    + G3 * (7.536 * G2 ** 3 + 0.663 * G1 ** 3 + 1.507 * G2 * G2 * G1 + 1.105 * G2 * G1 * G1)
                    - 114.091 * G2 ** 4 - 1.508 * G1 ** 4 - 37.889 * G2 ** 3 * G1 + 6.500 * G2 * G2 * G1 * G1
                    - 1.543 * G2 * G1 ** 3)
        dT += T * a3 * (T * T * (58.6028 * T + 198 * L - 157 * G3 - 1593 * G2 / 16 - 2437 * G1 / 80)
                        + L * T * (15 * L / 4 + 16 * G3 - 135 * G2 / 2 - 127 * G1 / 10)
                        + T * (363.764 * G3 * G3 + 16.990 * G2 * G2 - 24.422 * G1 * G1 + 48.370 * G3 * G2
                               + 18.074 * G3 * G1 + 34.829 * G2 * G1)
                        + L * L * (-36 * L + 45 * G2 + 9 * G1)
                        + L * (-171 * G2 * G2 / 16 - 1089 * G1 * G1 / 400 + 117 * G2 * G1 / 40)
                        - 619.35 * G3 ** 3 + 169.829 * G2 ** 3 + 16.099 * G1 ** 3 + 73.654 * G3 * G3 * G2
                        - 15.096 * G3 * G3 * G1 - 21.072 * G3 * G2 * G2 - 22.319 * G3 * G1 * G1
                        - 321 * G3 * G2 * G1 / 20 - 4.743 * G2 * G2 * G1 - 4.442 * G2 * G1 * G1)
    if qcd4:
        dG3 += a ** 4 * G3 ** 5 * (-2472.28)
    return dG1, dG2, dG3, dT, dL, dB, dTA


def sm_rhs(t, y, loops=2, qcd4=False, ybt=False):
    """State y = [g1, g2, g3, y_t, lambda] (+ [y_b, y_tau] if ybt).  Returns dy/dt."""
    g1, g2, g3, yt, lam = y[0], y[1], y[2], y[3], y[4]
    if ybt:
        yb, yta = y[5], y[6]
        B, TA = yb * yb, yta * yta
    else:
        B = TA = 0.0
    dG1, dG2, dG3, dT, dL, dB, dTA = sm_beta_sq(g1 * g1, g2 * g2, g3 * g3, yt * yt, lam, B, TA, loops, qcd4)
    out = [dG1 / g1, dG2 / g2, dG3 / g3, dT / yt, 2.0 * dL]
    if ybt:
        out += [dB / yb, dTA / yta]
    return out


def sm_weinberg_gamma(g2, yt, lam):
    """One-loop SM Weinberg operator: 16pi^2 d ln kappa/dt = -3 g2^2 + 4 lambda + 6 y_t^2 (lambda|H|^4; Antusch et al.)."""
    return K1 * (-3.0 * g2 * g2 + 4.0 * lam + 6.0 * yt * yt)


# ----------------------------------------------------------------------------------------------------------------
# 3. PS content, gauge coefficients (general formula), scalar gauge data
# ----------------------------------------------------------------------------------------------------------------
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


def ps_weinberg_gamma(gL, yt, lh):
    """Prescription for the Weinberg-operator running in the PS segment between M_N and m_R (one loop, SU(2)_L-type
    vertex, light-doublet quartic, top-loop wave function): 16pi^2 d ln kappa/dt = -3 gL^2 + 4 lam_h + 6 y_t^2."""
    return K1 * (-3.0 * gL * gL + 4.0 * lh + 6.0 * yt * yt)


# ----------------------------------------------------------------------------------------------------------------
# 4. matching
# ----------------------------------------------------------------------------------------------------------------
def v7_shifts(g4, gR, content_name='composite'):
    """V7: finite one-loop MS-bar gauge thresholds at mu = m_R (Weinberg-Hall form, BDM 1302.3401 eqs. (21)-(24)):
       Delta(1/g_i^2) = [21 sum_V T_i(V) ln(M_V/mu) - sum_S T_i(S) ln(M_S/mu) - sum_V T_i(V)] / (48 pi^2),
    T_i summed over heavy vector states (adjoint components) and heavy real scalars.  Composite spectrum at mu = m_R:
      W_R^+- (M = m_R): T_1 = 6/5 ; leptoquarks 3+3b (M = (g4/gR) m_R): T_3 = 1, T_1 = 8/5 ; Z' SM singlet.
      Heavy scalars: s (SM singlet), h_d (1,2,+-1/2) at m_R (declared), colour triplet (3,1,-1/3) of Delta at m_R
      (declared; its mass is not fixed by the reduced potential) -> no scalar logs.
    Returns (d1, d2, d3) added to the tree-matched 1/g_i^2 (i = GUT-normalised U(1), SU(2)_L, SU(3))."""
    if content_name != 'composite':
        raise ValueError('V7 implemented for the primary (composite) spectrum only')
    lnX = math.log(g4 / gR)
    d1 = (21.0 * (6.0 / 5.0 * 0.0 + 8.0 / 5.0 * lnX) - (6.0 / 5.0 + 8.0 / 5.0)) / (48 * PI * PI)
    d2 = 0.0
    d3 = (21.0 * 1.0 * lnX - 1.0) / (48 * PI * PI)
    return d1, d2, d3


def match_ps_to_sm(yps, v7=False, content_name='composite'):
    """Tree-level matching: 1/g1^2 = (3/5)/gR^2 + (2/5)/g4^2, g2 = gL, g3 = g4; y_t continuous."""
    g4, gL, gR = yps[0], yps[1], yps[2]
    i1 = 0.6 / (gR * gR) + 0.4 / (g4 * g4)
    i2 = 1.0 / (gL * gL)
    i3 = 1.0 / (g4 * g4)
    if v7:
        d1, d2, d3 = v7_shifts(g4, gR, content_name)
        i1 += d1; i2 += d2; i3 += d3
    return 1.0 / math.sqrt(i1), 1.0 / math.sqrt(i2), 1.0 / math.sqrt(i3)


def heavy_spectrum(g4, gR, lam_s, f, mR, content_name='composite'):
    """Tree-level heavy masses from the canonical kinetic term with Delta_nu = (w+s)/sqrt(2) (composite) or the
    (10,1,3) nu_R nu_R component (general).  Returns dict of masses in GeV."""
    if content_name == 'composite':
        w = 2.0 * mR / gR                      # M_WR = gR w/2
        MX = g4 * w / 2.0                      # 3 complex leptoquarks
        MZp = w * math.sqrt(gR * gR / 4.0 + 3.0 * g4 * g4 / 8.0)
    else:
        w = math.sqrt(2.0) * mR / gR           # M_WR = gR w/sqrt(2)
        MX = g4 * w / math.sqrt(2.0)
        MZp = w * math.sqrt(gR * gR + 1.5 * g4 * g4)
    return dict(w=w, M_WR=gR * w * CONTENTS[content_name]['cW'], M_X=MX, M_Zp=MZp,
                M_s=math.sqrt(2.0 * lam_s) * w if lam_s > 0 else float('nan'), M_N=f * w)


# ----------------------------------------------------------------------------------------------------------------
# 5. integration helpers
# ----------------------------------------------------------------------------------------------------------------
RTOL, ATOL = 1e-11, 1e-13


def integrate(fun, t0, t1, y0, args=(), dense=False, events=None, rtol=RTOL, atol=ATOL, max_step=np.inf):
    sol = solve_ivp(fun, (t0, t1), list(y0), method='DOP853', args=args, rtol=rtol, atol=atol,
                    dense_output=dense, events=events, max_step=max_step)
    if sol.status < 0:
        raise RuntimeError('integration failed: ' + str(sol.message))
    return sol


def blowup_event(limit=50.0):
    def ev(t, y, *args):
        return limit - max(abs(y[6]), abs(y[7]), abs(y[8]), abs(y[3]) * 3, abs(y[4]) * 3, abs(y[5]) * 3)
    ev.terminal = True
    ev.direction = -1
    return ev


# ----------------------------------------------------------------------------------------------------------------
# 6. the model: configuration, down-run, gauge fit, evaluation
# ----------------------------------------------------------------------------------------------------------------
def default_cfg(**kw):
    cfg = dict(content='composite', ps_gl=2, sm_loops=2, qcd4=False, match_c=1.0, v3=False, v7=False,
               alphas=INPUTS['alphas'], Mt_in=INPUTS['Mt'], Mh_in=INPUTS['Mh'], MW=INPUTS['MW'],
               dlam=0.0, dyt=0.0, quartics='spectral', k_tr=MPL_RED, yuk2_f=False)
    cfg.update(kw)
    return cfg


def boundary_at_Lambda(g, n):
    """Spectral boundary conditions at Lambda (protocol A.1)."""
    yt = 2.0 * g / math.sqrt(3.0 + n)
    return [g, g, g, yt, math.sqrt(n) * yt, 2.0 * g,
            4.0 * g * g * (3.0 + n * n) / (3.0 + n) ** 2, 8.0 * g * g * n / (3.0 + n), 8.0 * g * g]


def targets_alpha_inv(cfg):
    c = buttazzo_couplings(cfg['Mt_in'], cfg['Mh_in'], cfg['alphas'], cfg['MW'])
    return np.array([4 * PI / c['g1'] ** 2, 4 * PI / c['g2'] ** 2, 4 * PI / c['g3'] ** 2]), c


def one_loop_guess(ainv, mu0, bsm, bps):
    """Analytic one-loop two-scale fit (as gut_rg.two_scale_fit): returns (ln m_R, ln(Lambda/m_R), alpha_U^-1)."""
    a1, a2, a3 = ainv
    b1, b2, b3 = bsm
    b4, bL, bR = bps
    M = np.array([[-b3 / (2 * PI), -b4 / (2 * PI), -1],
                  [-b2 / (2 * PI), -bL / (2 * PI), -1],
                  [-(5.0 / 3.0) * b1 / (2 * PI) + (2.0 / 3.0) * b3 / (2 * PI), -bR / (2 * PI), -1]])
    rhs = -np.array([a3, a2, (5.0 / 3.0) * a1 - (2.0 / 3.0) * a3])
    t, u, aU = np.linalg.solve(M, rhs)
    return np.array([math.log(mu0) + t, u, aU])


class Trajectory:
    """Container for one complete down-run."""
    pass


def ps_params(cfg, has_s=True, has_N=True):
    return dict(gl=cfg['ps_gl'], content=CONTENTS[cfg['content']], has_s=has_s, has_N=has_N,
                yuk2_f=cfg.get('yuk2_f', False), scalar_loops=cfg.get('scalar_loops', 'reduced'))


def _ps_segment(y0, t0, t1, cfg, has_s, has_N, dense, events=None):
    return integrate(ps_rhs, t0, t1, y0, args=(ps_params(cfg, has_s, has_N),), dense=dense, events=events)


def upper_start(x, n, cfg):
    """Returns (t_start, y_start) for the downward PS run.  Spectral: start at Lambda with the spectral values.
    Planck (C.1): run gauge + Yukawas up from Lambda to k_tr (all fields present), set the quartics to 0 there."""
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    yL = boundary_at_Lambda(g, n)
    if cfg['quartics'] == 'spectral':
        return tL, yL, None
    tk = math.log(cfg['k_tr'])
    # gauge (two-loop) and Yukawa (one-loop) running do not involve the quartics: carry them frozen at zero
    y_up = list(yL); y_up[6] = y_up[7] = y_up[8] = 0.0
    P = ps_params(cfg, True, True); P['freeze_quartics'] = True
    up = integrate(ps_rhs, tL, tk, y_up, args=(P,), dense=False)
    yk = list(up.y[:, -1])
    yk[6] = yk[7] = yk[8] = 0.0
    return tk, yk, up


def ps_state(tr, t):
    """PS state at t on the down-run (t within [t_match, t_start]) and the (has_s, has_N) flags there."""
    for (seg, hs, hn) in tr.segments:
        hi, lo = seg.t[0], seg.t[-1]
        if lo - 1e-9 <= t <= hi + 1e-9:
            return seg.sol(min(max(t, lo), hi)), hs, hn
    raise ValueError('t = %g outside the PS region [%g, %g]' % (t, tr.tm, tr.t_start))


def _crossing(fun, sol, lo, hi):
    """Scale t in [lo, hi] with fun(t) = t - ln M(t) = 0.  Returns (t, flag)."""
    flo, fhi = fun(lo, sol), fun(hi, sol)
    if flo >= 0:
        return lo, 'below_matching_scale'
    if fhi <= 0:
        return hi, 'above_start_scale'
    return brentq(fun, lo, hi, args=(sol,), xtol=1e-12), 'ok'


def down_run(x, n, cfg, t_end=None, dense=False):
    """Complete downward run for unknowns x = (ln m_R, ln(Lambda/m_R), alpha_U^-1) and admixture n.
    PS phase from the start scale (Lambda, or k_tr for C.1) to mu_m = c m_R; tree matching; SM phase to t_end."""
    tR, u, aU = x
    mR = math.exp(tR)
    tm = tR + math.log(cfg['match_c'])
    if t_end is None:
        t_end = math.log(cfg['Mt_in'])
    t0, y0, up = upper_start(x, n, cfg)
    tr = Trajectory()
    tr.x, tr.n, tr.mR, tr.tm, tr.up, tr.t_start, tr.tL = np.array(x), n, mR, tm, up, t0, tR + u
    tr.segments = []
    cW = CONTENTS[cfg['content']]['cW']
    tr.v3 = None
    if not cfg['v3']:
        seg = _ps_segment(y0, t0, tm, cfg, True, True, dense)
        tr.segments.append((seg, True, True))
        yps = list(seg.y[:, -1])
        has_s = True
    else:
        p1 = _ps_segment(y0, t0, tm, cfg, True, True, True)
        gR_mR = p1.sol(tR)[2] if tR >= tm else p1.y[2, -1]
        w = mR / (cW * gR_mR)
        f_s = lambda t, sol: t - math.log(math.sqrt(max(2.0 * sol.sol(t)[8], 1e-300)) * w)
        f_N = lambda t, sol: t - math.log(max(sol.sol(t)[5], 1e-300) * w)
        ts1, fl_s1 = _crossing(f_s, p1, tm, t0)
        tn1, fl_n1 = _crossing(f_N, p1, tm, t0)
        info = dict(w=w)
        if ts1 >= tn1:
            # s first: Schur complement at M_s; the N mass is then frozen at f(M_s) w
            segA = _ps_segment(y0, t0, ts1, cfg, True, True, True)
            yA = list(segA.y[:, -1])
            fN = yA[5]
            yA[6] = yA[6] - yA[7] ** 2 / yA[8]
            yA[5] = 0.0; yA[7] = 0.0; yA[8] = 0.0
            MN = fN * w
            tn = math.log(MN)
            fl_n = 'ok'
            if tn <= tm:
                tn, fl_n = tm, 'below_matching_scale'
            if tn > ts1:
                tn, fl_n = ts1, 'above_s_threshold'
            segB = _ps_segment(yA, ts1, tn, cfg, False, True, True)
            yB = list(segB.y[:, -1])
            ynuN = yB[4]
            yB[4] = 0.0
            tr.segments += [(segA, True, True), (segB, False, True)]
            if tn > tm:
                segC = _ps_segment(yB, tn, tm, cfg, False, False, True)
                tr.segments.append((segC, False, False))
                yps = list(segC.y[:, -1])
            else:
                yps = yB
            info.update(order='s_then_N', t_s=ts1, t_N=tn, M_s=math.exp(ts1), M_N=MN, flag_s=fl_s1, flag_N=fl_n,
                        ynu_MN=ynuN, f_used=fN)
        else:
            # N first: M_N = f(M_N) w; then s with lam_s running without f
            segA = _ps_segment(y0, t0, tn1, cfg, True, True, True)
            yA = list(segA.y[:, -1])
            ynuN, fN = yA[4], yA[5]
            yA[4] = 0.0; yA[5] = 0.0
            segB0 = _ps_segment(yA, tn1, tm, cfg, True, False, True)
            ts2, fl_s = _crossing(f_s, segB0, tm, tn1)
            segB = _ps_segment(yA, tn1, ts2, cfg, True, False, True) if ts2 < tn1 else None
            yB = list(segB.y[:, -1]) if segB is not None else list(yA)
            yB[6] = yB[6] - yB[7] ** 2 / yB[8]
            yB[7] = 0.0; yB[8] = 0.0
            tr.segments.append((segA, True, True))
            if segB is not None:
                tr.segments.append((segB, True, False))
            if ts2 > tm:
                segC = _ps_segment(yB, ts2, tm, cfg, False, False, True)
                tr.segments.append((segC, False, False))
                yps = list(segC.y[:, -1])
            else:
                yps = yB
            info.update(order='N_then_s', t_s=ts2, t_N=tn1, M_s=math.exp(ts2), M_N=math.exp(tn1), flag_s=fl_s,
                        flag_N=fl_n1, ynu_MN=ynuN, f_used=fN)
        has_s = False
        tr.v3 = info
    tr.yps_m = yps
    g1, g2, g3 = match_ps_to_sm(yps, cfg['v7'], cfg['content'])
    lam0 = yps[6] - yps[7] ** 2 / yps[8] if has_s else yps[6]
    tr.lam_match = lam0
    tr.lam_h_match, tr.has_s_match = yps[6], has_s
    ysm0 = [g1, g2, g3, yps[3], lam0]
    sm = integrate(sm_rhs, tm, t_end, ysm0, args=(cfg['sm_loops'], cfg['qcd4']), dense=dense)
    tr.sm = sm
    tr.y_end = sm.y[:, -1]
    return tr


def gauge_residual(x, n, cfg, ainv_t):
    tr = down_run(x, n, cfg)
    g = tr.y_end[:3]
    return 4 * PI / g ** 2 - ainv_t


def gauge_fit(n, cfg, guess=None):
    """Solve g1, g2, g3 (M_t) = Buttazzo values for (ln m_R, ln(Lambda/m_R), alpha_U^-1).  The Yukawa trajectory of
    this n enters the two-loop gauge running, so the fit is self-consistent in y_t (protocol A.2 step 1 iteration)."""
    ainv_t, _ = targets_alpha_inv(cfg)
    if guess is None:
        C = CONTENTS[cfg['content']]
        guess = one_loop_guess(ainv_t, cfg['Mt_in'], B_SM1, C['b'])
    sol = root(gauge_residual, guess, args=(n, cfg, ainv_t), method='hybr', options=dict(xtol=1e-13, maxfev=400))
    res = gauge_residual(sol.x, n, cfg, ainv_t)
    if np.max(np.abs(res)) > 1e-8:
        raise RuntimeError('gauge fit failed for n=%g: %s residual %s' % (n, sol.message, res))
    return sol.x, float(np.max(np.abs(res)))


def evaluate(n, cfg, guess=None, full=False):
    """Gauge fit for this n, then the predictions (M_h, M_t from the inverse Buttazzo formulas at mu = M_t input)."""
    x, gres = gauge_fit(n, cfg, guess)
    out = dict(n=n, x=x, gauge_residual=gres, mR=math.exp(x[0]), Lambda=math.exp(x[0] + x[1]),
               g=math.sqrt(4 * PI / x[2]))
    tMt = math.log(cfg['Mt_in'])
    tr = down_run(x, n, cfg, t_end=math.log(INPUTS['MZ']), dense=True)
    ysm = tr.sm.sol(tMt)
    out['yt_Mt'], out['lam_Mt'] = float(ysm[3]), float(ysm[4])
    out['g_Mt'] = [float(v) for v in ysm[:3]]
    Mh, Mt = invert_pole(ysm[4], ysm[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])
    out['Mh'], out['Mt'] = Mh, Mt
    # alternative (non-verdict): evaluate the MS-bar couplings at the self-consistent scale mu = M_t^pole
    def sc(M):
        yy = tr.sm.sol(math.log(M))
        return invert_pole(yy[4], yy[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])[1] - M
    try:
        Msc = brentq(sc, 150.0, 200.0, xtol=1e-10)
        yy = tr.sm.sol(math.log(Msc))
        out['Mh_sc'], out['Mt_sc'] = invert_pole(yy[4], yy[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])
    except ValueError:
        out['Mh_sc'] = out['Mt_sc'] = float('nan')
    out['Mh_fixed'], out['Mt_fixed'] = Mh, Mt
    if cfg.get('inversion', 'fixed') == 'selfconsistent':      # non-verdict alternative reading
        out['Mh'], out['Mt'] = out['Mh_sc'], out['Mt_sc']
    out['lam_match'] = tr.lam_match
    out['yps_m'] = [float(v) for v in tr.yps_m]
    if full:
        out.update(diagnostics(tr, cfg))
        out['traj'] = tr
    return out


# ----------------------------------------------------------------------------------------------------------------
# 7. diagnostics: spectrum, neutrino mass, stability, perturbativity
# ----------------------------------------------------------------------------------------------------------------
def diagnostics(tr, cfg):
    d = {}
    yps = tr.yps_m
    mR, tR, tm = tr.mR, tr.x[0], tr.tm
    cW = CONTENTS[cfg['content']]['cW']
    # couplings at mu = m_R (PS trajectory if m_R >= mu_m, else at the matching scale)
    if tR >= tm:
        yR, _, _ = ps_state(tr, tR)
    else:
        yR = np.array(yps)
    g4R, gRR = float(yR[0]), float(yR[2])
    w = mR / (cW * gRR)
    ym = tr.segments[0][0].sol(tr.segments[0][0].t[-1])
    first_seg_end = tr.segments[0][0].t[-1]
    if tr.v3 is None:
        lam_s_ref, f_ref = float(yps[8]), float(yps[5])
    else:
        lam_s_ref, f_ref = float(ym[8]), float(tr.v3['f_used'])
    sp = heavy_spectrum(g4R, gRR, lam_s_ref, f_ref, mR, cfg['content'])
    sp['w'] = w
    d['spectrum'] = sp
    d['couplings_at_matching'] = dict(zip(['g4', 'gL', 'gR', 'yt', 'ynu', 'f', 'lam_h', 'lam_hs', 'lam_s'],
                                          [float(v) for v in yps]))
    d['couplings_at_Lambda'] = dict(zip(['g4', 'gL', 'gR', 'yt', 'ynu', 'f', 'lam_h', 'lam_hs', 'lam_s'],
                                        [float(v) for v in ps_state(tr, tr.tL)[0]]))
    # neutrino mass (protocol A.1): m_nu3^min = y_nu(M_N)^2 v^2/(2 M_N) eta_W, eta_W from M_N to M_Z
    tZ = math.log(INPUTS['MZ'])
    g_sm = lambda t: sm_weinberg_gamma(tr.sm.sol(t)[1], tr.sm.sol(t)[3], tr.sm.sol(t)[4])
    def g_ps(t):
        s, hs, hn = ps_state(tr, t)
        return ps_weinberg_gamma(s[1], s[3], s[6])
    I_sm = quad(g_sm, tZ, tm, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
    if tr.v3 is None:
        MN = f_ref * w
        tN = math.log(MN)
        if tN >= tm:
            ynuN = float(ps_state(tr, tN)[0][4]); note = 'M_N >= mu_m: y_nu(M_N) read on the PS trajectory'
            I_ps = quad(g_ps, tm, tN, limit=200, epsabs=1e-13, epsrel=1e-11)[0]
        else:
            ynuN = float(yps[4]); note = 'M_N < mu_m: y_nu and the operator taken at mu_m (flag)'
            I_ps = 0.0
    else:
        MN, tN = tr.v3['M_N'], tr.v3['t_N']
        ynuN = float(tr.v3['ynu_MN']); note = 'V3: N removed at M_N = f w (self-consistent)'
        I_ps = quad(g_ps, tm, tN, limit=200, epsabs=1e-13, epsrel=1e-11)[0] if tN > tm else 0.0
    etaW = math.exp(-(I_sm + I_ps))
    mnu = ynuN ** 2 * V_EW ** 2 / (2.0 * MN) * etaW * 1e9
    d['neutrino'] = dict(M_N=MN, y_nu_MN=ynuN, eta_W=etaW, eta_W_PS_part=math.exp(-I_ps),
                         eta_W_SM_part=math.exp(-I_sm), m_nu3_min_eV=mnu, note=note)
    if tr.v3 is None:
        d['neutrino']['m_nu3_alt_operator_at_mu_m_eV'] = yps[4] ** 2 * V_EW ** 2 / (2.0 * MN) * math.exp(-I_sm) * 1e9
    else:
        d['v3'] = {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in tr.v3.items()}
    # stability and perturbativity on the PS region
    tts, Ys = [], []
    for (seg, hs, hn) in tr.segments:
        tt = np.linspace(seg.t[0], seg.t[-1], 600)
        Y = seg.sol(tt)
        if not hs:
            Y[7] = np.nan; Y[8] = np.nan
        tts.append(tt); Ys.append(Y)
    tt = np.concatenate(tts); Y = np.concatenate(Ys, axis=1)
    if cfg['quartics'] == 'planck':
        # C.1: the quartics vanish at k_tr by construction; boundedness is tested on the open interval below k_tr
        keep = tt < tr.t_start - 1e-9
        d['PS_note'] = 'boundedness evaluated on mu < k_tr (all quartics are 0 at k_tr by the C.1 boundary condition)'
        tt, Y = tt[keep], Y[:, keep]
    lh, lhs, ls = Y[6], Y[7], Y[8]
    with np.errstate(invalid='ignore', divide='ignore'):
        cop = lhs + np.sqrt(np.clip(lh, 0, None) * np.clip(ls, 0, None))
        schur = lh - lhs ** 2 / ls
    d['PS_min_lam_h'] = float(np.nanmin(lh))
    d['PS_min_lam_s'] = float(np.nanmin(ls)) if np.any(np.isfinite(ls)) else float('nan')
    d['PS_min_copositivity'] = float(np.nanmin(cop)) if np.any(np.isfinite(cop)) else float('nan')
    d['PS_min_schur'] = float(np.nanmin(schur)) if np.any(np.isfinite(schur)) else float('nan')
    d['PS_bounded'] = bool(d['PS_min_lam_h'] > 0 and (not np.isfinite(d['PS_min_lam_s']) or
                           (d['PS_min_lam_s'] > 0 and d['PS_min_copositivity'] > 0)))
    d['PS_max_abs_lambda'] = float(np.nanmax(np.abs(Y[6:9])))
    d['PS_max_yukawa'] = float(np.nanmax(np.abs(Y[3:6])))
    d['PS_max_gauge'] = float(np.nanmax(np.abs(Y[0:3])))
    tt2 = np.linspace(tr.sm.t[0], math.log(cfg['Mt_in']), 1200)
    S = tr.sm.sol(tt2)
    d['SM_min_lambda'] = float(S[4].min())
    d['SM_max_abs_lambda'] = float(np.abs(S[4]).max())
    d['SM_max_yt'] = float(S[3].max())
    sgn = np.sign(S[4])
    idx = np.where(np.diff(sgn) != 0)[0]
    crosses = []
    for i in idx:
        f0 = lambda t: tr.sm.sol(t)[4]
        crosses.append(math.exp(brentq(f0, tt2[i + 1], tt2[i])))
    d['SM_lambda_zero_crossings_GeV'] = crosses
    d['perturbative'] = bool(d['PS_max_abs_lambda'] < 4 * PI and d['PS_max_yukawa'] < math.sqrt(4 * PI)
                             and d['SM_max_abs_lambda'] < 4 * PI and d['SM_max_yt'] < math.sqrt(4 * PI))
    return d



# ----------------------------------------------------------------------------------------------------------------
# 8. n-fit
# ----------------------------------------------------------------------------------------------------------------
def scan_n(cfg, ngrid, log=print):
    rows = []
    guess = None
    for n in ngrid:
        r = evaluate(float(n), cfg, guess)
        guess = r['x']
        rows.append(r)
        log('  scan n=%.4f  m_R=%.4e  Lambda=%.4e  g=%.5f  y_t(M_t)=%.6f  lam(M_t)=%.6f  M_h=%.3f  M_t=%.3f  '
            'lam(m_R)=%.5f' % (n, r['mR'], r['Lambda'], r['g'], r['yt_Mt'], r['lam_Mt'], r['Mh'], r['Mt'], r['lam_match']))
    return rows


def fit_n(cfg, target=INPUTS['Mh'], ngrid=None, bracket=None, log=print, guess=None):
    """Find all n in [0,3] with M_h(n) = target.  If bracket is given, search only there (variants)."""
    if bracket is None:
        rows = scan_n(cfg, ngrid if ngrid is not None else np.linspace(0.0, 3.0, 31), log)
        vals = [r['Mh'] - target for r in rows]
        brs = [(rows[i]['n'], rows[i + 1]['n'], rows[i]['x']) for i in range(len(rows) - 1) if vals[i] * vals[i + 1] < 0]
        for i, v in enumerate(vals):
            if v == 0.0:
                brs.append((rows[i]['n'], rows[i]['n'], rows[i]['x']))
    else:
        rows = []
        brs = [bracket]
    roots = []
    for (a, b, gx) in brs:
        cache = {'x': gx}
        def fun(n):
            r = evaluate(n, cfg, cache['x'])
            cache['x'] = r['x']
            return r['Mh'] - target
        nstar = a if a == b else brentq(fun, a, b, xtol=1e-9)
        roots.append(evaluate(nstar, cfg, cache['x'], full=True))
    return roots, rows


# ----------------------------------------------------------------------------------------------------------------
# 9. explicit representation matrices (for the K3 cross-checks)
# ----------------------------------------------------------------------------------------------------------------
def su_gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = a[j, i] = 0.5; out.append(a)
            a = np.zeros((n, n), complex); a[i, j] = -0.5j; a[j, i] = 0.5j; out.append(a)
    for k in range(1, n):
        a = np.zeros((n, n), complex)
        a[np.arange(k), np.arange(k)] = 1.0 / math.sqrt(2 * k * (k + 1)); a[k, k] = -k / math.sqrt(2 * k * (k + 1))
        out.append(a)
    return out


def real_form(t):
    """complex generator t (delta z = i t z, z = (x+iy)/sqrt2) -> real antisymmetric R on (x, y)."""
    return np.block([[-t.imag, -t.real], [t.real, -t.imag]])


def json_default(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, Trajectory):
        return 'trajectory'
    return str(o)


def save_json(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=2, default=json_default), encoding='utf-8')
