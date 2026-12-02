"""Test THM2: NNLO SM ingredients (PROTOCOL_THM2.txt, frozen 2026-11-26T13:02:20Z, prefix sha256 0d78db82...3acd40).
RGEs transcribed from Buttazzo et al. 1307.3536 v2 app. B (fetched arXiv source), in their form
  d g_i^2 / d ln mu^2, d y^2 / d ln mu^2, d lambda / d ln mu^2   (V = lambda |H|^4, g1 GUT-normalised).
Effective potential lambda_eff from app. C. THM / Check IH code imported read-only."""
import sys
sys.dont_write_bytecode = True
import hashlib, json, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import spence

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
NOTES = ROOT.parent
MARK = b'----- marker: everything above this line is frozen -----'
PREFIX = '0d78db82b34e96de0918e6162577957ae0e5396384805baf849790fc393acd40'
_b = (ROOT / 'PROTOCOL_THM2.txt').read_bytes()
assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == PREFIX, 'PROTOCOL_THM2 prefix changed'

P16 = 1.0 / (16 * math.pi ** 2)
PI2 = math.pi ** 2
YB0, YTAU0 = 0.0155, 0.0100   # [E] at mu = M_t


def Li2(x):
    return spence(1 - x)


# ------------------------------------------------------------------ Buttazzo app. B, loop by loop
def X_terms(g1, g2, g3, yt, lam, yb=0.0, ytau=0.0):
    """returns dict name -> [one-loop, two-loop, three-loop] of the Buttazzo derivative (without 1/(4pi)^{2n}),
    plus 'g3_4' four-loop QCD."""
    a1, a2, a3, t, b, ta, l = g1 * g1, g2 * g2, g3 * g3, yt * yt, yb * yb, ytau * ytau, lam
    o = {}
    # g1^2
    o['g1'] = [a1 * a1 * 41 / 10,
               a1 * a1 * (44 * a3 / 5 + 27 * a2 / 10 + 199 * a1 / 50 - 17 * t / 10 - b / 2 - 3 * ta / 2),
               a1 * a1 * (t * (189 * t / 16 - 29 * a3 / 5 - 471 * a2 / 32 - 2827 * a1 / 800)
                          + l * (-9 * l / 5 + 9 * a2 / 10 + 27 * a1 / 50)
                          + 297 * a3 ** 2 / 5 + 789 * a2 ** 2 / 64 - 388613 * a1 ** 2 / 24000 - 3 * a3 * a2 / 5
                          - 137 * a3 * a1 / 75 + 123 * a2 * a1 / 160)]
    o['g2'] = [a2 * a2 * (-19 / 6),
               a2 * a2 * (12 * a3 + 35 * a2 / 6 + 9 * a1 / 10 - 3 * t / 2 - 3 * b / 2 - ta / 2),
               a2 * a2 * (t * (147 * t / 16 - 7 * a3 - 729 * a2 / 32 - 593 * a1 / 160)
                          + l * (-3 * l + 3 * a2 / 2 + 3 * a1 / 10)
                          + 81 * a3 ** 2 + 324953 * a2 ** 2 / 1728 - 5597 * a1 ** 2 / 1600 + 39 * a3 * a2
                          - a3 * a1 / 5 + 873 * a2 * a1 / 160)]
    o['g3'] = [a3 * a3 * (-7),
               a3 * a3 * (-26 * a3 + 9 * a2 / 2 + 11 * a1 / 10 - 2 * t - 2 * b),
               a3 * a3 * (t * (15 * t - 40 * a3 - 93 * a2 / 8 - 101 * a1 / 40)
                          + 65 * a3 ** 2 / 2 + 109 * a2 ** 2 / 8 - 523 * a1 ** 2 / 120 + 21 * a3 * a2
                          + 77 * a3 * a1 / 15 - 3 * a2 * a1 / 40)]
    o['g3_4'] = -2472.28 * a3 ** 5
    # lambda
    L1 = (l * (12 * l + 6 * t + 6 * b + 2 * ta - 9 * a2 / 2 - 9 * a1 / 10) - 3 * t * t - 3 * b * b - ta * ta
          + 9 * a2 ** 2 / 16 + 27 * a1 ** 2 / 400 + 9 * a2 * a1 / 40)
    L2 = (l * l * (-156 * l - 72 * t - 72 * b - 24 * ta + 54 * a2 + 54 * a1 / 5)
          + l * t * (-3 * t / 2 - 21 * b + 40 * a3 + 45 * a2 / 4 + 17 * a1 / 4)
          + l * b * (-3 * b / 2 + 40 * a3 + 45 * a2 / 4 + 5 * a1 / 4)
          + l * ta * (-ta / 2 + 15 * a2 / 4 + 15 * a1 / 4)
          + l * (-73 * a2 ** 2 / 16 + 1887 * a1 ** 2 / 400 + 117 * a2 * a1 / 40)
          + t * t * (15 * t - 3 * b - 16 * a3 - 4 * a1 / 5)
          + t * (-9 * a2 ** 2 / 8 - 171 * a1 ** 2 / 200 + 63 * a2 * a1 / 20)
          + b * b * (-3 * t + 15 * b - 16 * a3 + 2 * a1 / 5)
          + b * (-9 * a2 ** 2 / 8 + 9 * a1 ** 2 / 40 + 27 * a2 * a1 / 20)
          + ta * ta * (5 * ta - 6 * a1 / 5) + ta * (-3 * a2 ** 2 / 8 - 9 * a1 ** 2 / 8 + 33 * a2 * a1 / 20)
          + 305 * a2 ** 3 / 32 - 3411 * a1 ** 3 / 4000 - 289 * a2 ** 2 * a1 / 160 - 1677 * a2 * a1 ** 2 / 800)
    L3 = (l ** 3 * (6011.35 * l + 873 * t - 387.452 * a2 - 77.490 * a1)
          + l * l * t * (1768.26 * t + 160.77 * a3 - 359.539 * a2 - 63.869 * a1)
          + l * l * (-790.28 * a2 ** 2 - 185.532 * a1 ** 2 - 316.64 * a2 * a1)
          + l * t * t * (-223.382 * t - 662.866 * a3 - 5.470 * a2 - 21.015 * a1)
          + l * t * (356.968 * a3 ** 2 - 319.664 * a2 ** 2 - 74.8599 * a1 ** 2 + 15.1443 * a3 * a2
                     + 17.454 * a3 * a1 + 5.615 * a2 * a1)
          + l * a2 ** 2 * (-57.144 * a3 + 865.483 * a2 + 79.638 * a1)
          + l * a1 ** 2 * (-8.381 * a3 + 61.753 * a2 + 28.168 * a1)
          + t ** 3 * (-243.149 * t + 250.494 * a3 + 74.138 * a2 + 33.930 * a1)
          + t * t * (-50.201 * a3 ** 2 + 15.884 * a2 ** 2 + 15.948 * a1 ** 2 + 13.349 * a3 * a2 + 17.570 * a3 * a1
                     - 70.356 * a2 * a1)
          + t * a3 * (16.464 * a2 ** 2 + 1.016 * a1 ** 2 + 11.386 * a2 * a1)
          + t * a2 ** 2 * (62.500 * a2 + 13.041 * a1)
          + t * a1 ** 2 * (10.627 * a2 + 11.117 * a1)
          + a3 * (7.536 * a2 ** 3 + 0.663 * a1 ** 3 + 1.507 * a2 ** 2 * a1 + 1.105 * a2 * a1 ** 2)
          - 114.091 * a2 ** 4 - 1.508 * a1 ** 4 - 37.889 * a2 ** 3 * a1 + 6.500 * a2 ** 2 * a1 ** 2
          - 1.543 * a2 * a1 ** 3)
    o['lam'] = [L1, L2, L3]
    # y_t^2
    T1 = t * (9 * t / 2 + 3 * b / 2 + ta - 8 * a3 - 9 * a2 / 4 - 17 * a1 / 20)
    T2 = t * (t * (-12 * t - 11 * b / 4 - 9 * ta / 4 - 12 * l + 36 * a3 + 225 * a2 / 16 + 393 * a1 / 80)
              + b * (-b / 4 + 5 * ta / 4 + 4 * a3 + 99 * a2 / 16 + 7 * a1 / 80)
              + ta * (-9 * ta / 4 + 15 * a2 / 8 + 15 * a1 / 8)
              + 6 * l * l - 108 * a3 ** 2 - 23 * a2 ** 2 / 4 + 1187 * a1 ** 2 / 600 + 9 * a3 * a2
              + 19 * a3 * a1 / 15 - 9 * a2 * a1 / 20)
    T3 = t * (t * t * (58.6028 * t + 198 * l - 157 * a3 - 1593 * a2 / 16 - 2437 * a1 / 80)
              + l * t * (15 * l / 4 + 16 * a3 - 135 * a2 / 2 - 127 * a1 / 10)
              + t * (363.764 * a3 ** 2 + 16.990 * a2 ** 2 - 24.422 * a1 ** 2 + 48.370 * a3 * a2 + 18.074 * a3 * a1
                     + 34.829 * a2 * a1)
              + l * l * (-36 * l + 45 * a2 + 9 * a1)
              + l * (-171 * a2 ** 2 / 16 - 1089 * a1 ** 2 / 400 + 117 * a2 * a1 / 40)
              - 619.35 * a3 ** 3 + 169.829 * a2 ** 3 + 16.099 * a1 ** 3 + 73.654 * a3 ** 2 * a2
              - 15.096 * a3 ** 2 * a1 - 21.072 * a3 * a2 ** 2 - 22.319 * a3 * a1 ** 2 - 321 / 20 * a3 * a2 * a1
              - 4.743 * a2 ** 2 * a1 - 4.442 * a2 * a1 ** 2)
    o['yt'] = [T1, T2, T3]
    B1 = b * (3 * t / 2 + 9 * b / 2 + ta - 8 * a3 - 9 * a2 / 4 - a1 / 4)
    B2 = b * (t * (-t / 4 - 11 * b / 4 + 5 * ta / 4 + 4 * a3 + 99 * a2 / 16 + 91 * a1 / 80)
              + b * (-12 * b - 9 * ta / 4 - 12 * l + 36 * a3 + 225 * a2 / 16 + 237 * a1 / 80)
              + ta * (-9 * ta / 4 + 15 * a2 / 8 + 15 * a1 / 8)
              + 6 * l * l - 108 * a3 ** 2 - 23 * a2 ** 2 / 4 - 127 * a1 ** 2 / 600 + 9 * a3 * a2
              + 31 * a3 * a1 / 15 - 27 * a2 * a1 / 20)
    o['yb'] = [B1, B2, 0.0 * B2]
    A1 = ta * (3 * t + 3 * b + 5 * ta / 2 - 9 * a2 / 4 - 9 * a1 / 4)
    A2 = ta * (6 * l * l - 23 * a2 ** 2 / 4 + 1371 * a1 ** 2 / 200 + 27 * a2 * a1 / 20
               + t * (-27 * t / 4 + 3 * b / 2 - 27 * ta / 4 + 20 * a3 + 45 * a2 / 8 + 17 * a1 / 8)
               + b * (-27 * b / 4 - 27 * ta / 4 + 20 * a3 + 45 * a2 / 8 + 5 * a1 / 8)
               + ta * (-3 * ta - 12 * l + 165 * a2 / 16 + 537 * a1 / 80))
    o['ytau'] = [A1, A2, 0.0 * A2]
    return o


def gamma_h(g1, g2, g3, yt, lam, yb=0.0, ytau=0.0, L=3):
    """Higgs field anomalous dimension, Buttazzo app. C (d Gamma / d ln mu)."""
    a1, a2, a3, t, b, ta, l = g1 * g1, g2 * g2, g3 * g3, yt * yt, yb * yb, ytau * ytau, lam
    G1 = 9 * a2 / 4 + 9 * a1 / 20 - 3 * t - 3 * b - ta
    G2 = (t * (-3 * b / 2 - 17 * a1 / 8 - 45 * a2 / 8 - 20 * a3 + 27 * t / 4) - ta * (15 * a1 / 8 + 15 * a2 / 8 - 9 * ta / 4)
          + b * (-5 * a1 / 8 - 45 * a2 / 8 - 20 * a3 + 27 * b / 4) - 1293 * a1 ** 2 / 800 - 27 * a2 * a1 / 80
          + 271 * a2 ** 2 / 32 - 6 * l * l)
    G3 = (-9 * a1 * l * l - 45 * a2 * l * l + 1.07 * a1 ** 2 * l + 3.57 * a2 * a1 * l + 8.92 * a2 ** 2 * l
          + 14.99 * a1 ** 2 * t + 14.13 * a1 * t * t - 13.21 * a2 * a1 * t - 8.73 * a3 * a1 * t + 40.11 * a2 * t * t
          + 79.05 * a3 * t * t + 23.40 * a2 ** 2 * t - 178.48 * a3 ** 2 * t - 7.57 * a2 * a3 * t - 5.26 * a1 ** 3
          + 1.93 * a2 * a1 ** 2 + 4.19 * a3 * a1 ** 2 + 1.81 * a2 ** 2 * a1 - 158.51 * a2 ** 3 + 28.57 * a2 ** 2 * a3
          + 36 * l ** 3 + 135 / 2 * l * l * t - 45.00 * l * t * t - 60.13 * t ** 3)
    out = P16 * G1
    if L >= 2:
        out += P16 ** 2 * G2
    if L >= 3:
        out += P16 ** 3 * G3
    return out


def make_beta(L=3, g3_4=True, with_gamma=False):
    """d/d ln mu of y = [g1, g2, g3, yt, lam, yb, ytau(, Gamma)]."""
    def beta(t_, y):
        g1, g2, g3, yt, lam, yb, ytau = y[:7]
        o = X_terms(g1, g2, g3, yt, lam, yb, ytau)
        X = {}
        for k in ('g1', 'g2', 'g3', 'lam', 'yt', 'yb', 'ytau'):
            X[k] = sum(P16 ** (n + 1) * o[k][n] for n in range(L))
        if g3_4 and L >= 3:
            X['g3'] += P16 ** 4 * o['g3_4']
        d = [X['g1'] / g1, X['g2'] / g2, X['g3'] / g3, X['yt'] / yt, 2 * X['lam'],
             (X['yb'] / yb if yb != 0 else 0.0), (X['ytau'] / ytau if ytau != 0 else 0.0)]
        if with_gamma:
            d.append(gamma_h(g1, g2, g3, yt, lam, yb, ytau, L))
        return d
    return beta


def init(Mt, Mh, als, MW=80.3692, ybt=True, dlam=0.0, dyt=0.0):
    """Buttazzo et al. sec. 3 NNLO fits at mu = M_t (verified against the fetched paper)."""
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007 + dyt
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    lam = 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34) + dlam
    return [math.sqrt(5 / 3) * gY, g2, g3, yt, lam, YB0 if ybt else 0.0, YTAU0 if ybt else 0.0]


def run(Mt, Mh, als, mu1, MW=80.3692, L=3, g3_4=True, ybt=True, dlam=0.0, dyt=0.0, gamma=False, dense=False):
    y0 = init(Mt, Mh, als, MW, ybt, dlam, dyt)
    if gamma:
        y0 = y0 + [0.0]
    return solve_ivp(make_beta(L, g3_4, gamma), (math.log(Mt), math.log(mu1)), y0, method='DOP853', rtol=1e-11,
                     atol=1e-14, dense_output=dense)


# ------------------------------------------------------------------ Buttazzo app. C, lambda_eff
def xi_fun(z):
    z = np.asarray(z, complex)
    s = np.sqrt(z * z - 4 * z)
    w = (z - s) / (2 * z)
    return np.real(s * (2 * np.log(w) ** 2 - np.log(z) ** 2 - 4 * spence(1 - w) + PI2 / 3))


def lam_eff_1(g1, g2, yt, lam, s):
    gY2 = 0.6 * g1 * g1; a2 = g2 * g2; t = yt * yt
    return P16 * (3 * a2 ** 2 / 8 * (np.log(a2 / 4) - 5 / 6 + s)
                  + 3 / 16 * (a2 + gY2) ** 2 * (np.log((a2 + gY2) / 4) - 5 / 6 + s)
                  - 3 * t * t * (np.log(t / 2) - 1.5 + s)
                  + 3 * lam * lam * (4 * np.log(np.abs(lam) + 1e-300) - 6 + 3 * math.log(3) + 4 * s))


def lam_eff_2(g1, g2, g3, yt, s):
    """app. C two-loop term (lambda = 0 approximation); s = 2 Gamma (+ ln h^2/mu^2 off mu = h)."""
    gY2 = 0.6 * g1 * g1; a2 = g2 * g2; a3 = g3 * g3; t = yt * yt
    rW = np.log(a2 / 4) + s; rZ = np.log((a2 + gY2) / 4) + s; rt = np.log(t / 2) + s
    rtW = (rt - rW) * (np.log(np.abs(t / 2 - a2 / 4)) + s)
    g2_4, g2_6, gY4, gY6 = a2 ** 2, a2 ** 3, gY2 ** 2, gY2 ** 3
    v = (8 * a3 * t * t * (3 * rt ** 2 - 8 * rt + 9)
         + 0.5 * t ** 3 * (-6 * rt * rW - 3 * rt ** 2 + 48 * rt - 6 * rtW - 69 - PI2)
         + 3 * t * g2_4 / 16 * (8 * rW + 4 * rZ - 3 * rt ** 2 - 6 * rt * rZ - 12 * rt + 12 * rtW + 15 + 2 * PI2)
         + t * gY4 / 48 * (27 * rt ** 2 - 54 * rt * rZ - 68 * rt - 28 * rZ + 189)
         + t * a2 * gY2 / 8 * (9 * rt ** 2 - 18 * rt * rZ + 4 * rt + 44 * rZ - 57)
         + g2_6 / 192 * (36 * rt * rZ + 54 * rt ** 2 - 414 * rW * rZ + 69 * rW ** 2 + 1264 * rW + 156 * rZ ** 2
                         + 632 * rZ - 144 * rtW - 2067 + 90 * PI2)
         + g2_4 * gY2 / 192 * (12 * rt * rZ - 6 * rt ** 2 - 6 * rW * (53 * rZ + 50) + 213 * rW ** 2
                               + 4 * rZ * (57 * rZ - 91) + 817 + 46 * PI2)
         + a2 * gY4 / 576 * (132 * rt * rZ - 66 * rt ** 2 + 306 * rW * rZ - 153 * rW ** 2 - 36 * rW + 924 * rZ ** 2
                             - 4080 * rZ + 4359 + 218 * PI2)
         + gY6 / 576 * (6 * rZ * (34 * rt + 3 * rW - 470) - 102 * rt ** 2 - 9 * rW ** 2 + 708 * rZ ** 2 + 2883
                        + 206 * PI2)
         + t * t / 6 * (4 * gY2 * (3 * rt ** 2 - 8 * rt + 9) - 9 * a2 * (rt - rW + 1))
         + 0.75 * (g2_6 - 3 * g2_4 * t + 4 * t ** 3) * Li2(a2 / (2 * t))
         + t / 48 * xi_fun((a2 + gY2) / (2 * t)) * (9 * g2_4 - 6 * a2 * gY2 + 17 * gY4
                                                     + 2 * t * (7 * gY2 - 73 * a2 + 64 * g2_4 / (gY2 + a2)))
         + a2 / 64 * xi_fun((a2 + gY2) / a2) * (18 * a2 * gY2 + gY4 - 51 * g2_4 - 48 * g2_6 / (gY2 + a2)))
    return P16 ** 2 * v


def lambda_eff_profile(Mt, Mh, als, MW=80.3692, mu1=1.22e19, L=3, g3_4=True, ybt=True, n=600, lo=1e8):
    s = run(Mt, Mh, als, mu1, MW, L, g3_4, ybt, gamma=True, dense=True)
    ts = np.linspace(math.log(lo), math.log(mu1), n)
    g1, g2, g3, yt, lam, yb, yta, G = s.sol(ts)
    le = np.exp(4 * G) * (lam + lam_eff_1(g1, g2, yt, lam, 2 * G) + lam_eff_2(g1, g2, g3, yt, 2 * G))
    return ts, lam, le, s


def save(p, o):
    pathlib.Path(p).write_text(json.dumps(o, indent=1, default=float), encoding='utf-8')
