"""GL-O: Standard-Model side (two-loop SM running, Buttazzo et al. initial values, inversion for M_h).

The functions in block A are VERBATIM copies from the record's engine
  spectral_route_2026-09/scripts/pt_engine.py (sha256 726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777):
  K1, INPUTS, buttazzo_couplings, invert_pole, buttazzo_61, buttazzo_64, sm_beta_sq, sm_rhs.
They are copied (not imported) because pt_engine.py puts scripts/_deps (a Python 3.12 numpy/scipy) first on sys.path.
glo_controls.py checks the copies against pt_engine.py on random inputs (control C-SM1).

Conventions (pt_engine's): t = ln(mu/GeV); SM couplings [g1 (GUT-normalised), g2, g3, y_t, lambda], V = lambda |H|^4,
M_h^2 = 2 lambda v^2 at tree level; Buttazzo et al., arXiv:1307.3536, eqs. (55), (57)-(60) at mu = M_t, RGEs of its
appendix B (eqs. 96-103).

Block B (new, GL-O): lambda(mu) from lambda(M_t) by the SM RGEs; the inverse problem lambda(mu_m) -> lambda(M_t) -> M_h.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi

# ============================== block A: verbatim copies from pt_engine.py ==============================
K1 = 1.0 / (16 * PI * PI)

INPUTS = dict(Mt=172.57, sMt=0.29, Mh=125.20, sMh=0.11, alphas=0.1180, salphas=0.0009,
              MW=80.3692, sMW=0.0133, MZ=91.1880, v=246.22)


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

# ============================== block B: GL-O helpers (new) ==============================
RTOL, ATOL = 1e-11, 1e-13      # pt_engine's integrator tolerances (DOP853)


def sm_state_at_Mt(Mt=None, Mh=None, alphas=None, MW=None, lam=None):
    """[g1, g2, g3, y_t, lambda] at mu = M_t from Buttazzo's fits; lam overrides lambda(M_t) if given."""
    Mt = INPUTS['Mt'] if Mt is None else Mt
    Mh = INPUTS['Mh'] if Mh is None else Mh
    alphas = INPUTS['alphas'] if alphas is None else alphas
    MW = INPUTS['MW'] if MW is None else MW
    cp = buttazzo_couplings(Mt, Mh, alphas, MW)
    return [cp['g1'], cp['g2'], cp['g3'], cp['yt'], cp['lam'] if lam is None else lam]


def run_sm(y0, mu0, mu1, loops=2, dense=False):
    sol = solve_ivp(lambda t, y: sm_rhs(t, y, loops), (math.log(mu0), math.log(mu1)), list(y0), method='DOP853',
                    rtol=RTOL, atol=ATOL, dense_output=dense)
    if sol.status < 0:
        raise RuntimeError('SM integration failed: ' + str(sol.message))
    return sol


def lam_at(mu, lam_Mt, Mt=None, alphas=None, loops=2):
    """lambda(mu) for a given lambda(M_t), the other couplings from Buttazzo's fits at M_t."""
    Mt = INPUTS['Mt'] if Mt is None else Mt
    y0 = sm_state_at_Mt(Mt=Mt, alphas=alphas, lam=lam_Mt)
    s = run_sm(y0, Mt, mu, loops)
    return float(s.y[4, -1]), s.y[:, -1]


def Mh_from_lambda_match(mu_m, lam_match, Mt=None, alphas=None, loops=2, lam_lo=1e-4, lam_hi=0.6):
    """Solve lambda(M_t) such that lambda_SM(mu_m) = lam_match; return dict with lambda(M_t), M_h (eq. 55 inverted)
    and the tree indicator M_h,tree = sqrt(2 lambda(M_t)) v.  status: 'ok', 'no-ew-vacuum' (needs lambda(M_t) <= lam_lo),
    'above-range' (needs lambda(M_t) > lam_hi)."""
    Mt = INPUTS['Mt'] if Mt is None else Mt
    alphas = INPUTS['alphas'] if alphas is None else alphas
    f = lambda lm: lam_at(mu_m, lm, Mt, alphas, loops)[0] - lam_match
    flo = f(lam_lo)
    if flo > 0:
        return dict(status='no-ew-vacuum', lam_Mt=None, Mh=None, Mh_tree=None, lam_mu_at_lo=flo + lam_match)
    # deviation D1 (GLO_PROTOCOL.txt): lower the bracket's upper end if the running hits a Landau pole there
    while True:
        try:
            fhi = f(lam_hi)
            break
        except RuntimeError:
            if lam_hi * 0.75 < 0.2:
                raise
            lam_hi *= 0.75
    if fhi < 0:
        return dict(status='above-range', lam_Mt=None, Mh=None, Mh_tree=None, lam_mu_at_hi=fhi + lam_match,
                    lam_hi_used=lam_hi)
    lm = brentq(f, lam_lo, lam_hi, xtol=1e-12, rtol=1e-12)
    cp = buttazzo_couplings(Mt, INPUTS['Mh'], alphas, INPUTS['MW'])
    Mh, Mt_back = invert_pole(lm, cp['yt'], alphas)
    return dict(status='ok', lam_Mt=lm, Mh=Mh, Mt_back=Mt_back, Mh_tree=math.sqrt(2 * lm) * INPUTS['v'],
                linear_range_ok=abs(Mh - 125.15) <= 25.0)
