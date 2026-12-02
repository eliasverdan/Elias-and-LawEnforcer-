"""
Auditor P (spectral-action audit, 30 Oct 2026): independent SM RG benchmark engine.

Written from scratch (not from the record's engines).  Couplings:
  g1 (GUT normalised, g1^2 = 5/3 gY^2), g2, g3, yt, lam  with  V = -m^2/2 |H|^2 + lam |H|^4
  (so m_h^2 = 2 lam v^2 at tree level; this is the Buttazzo et al. 1307.3536 normalisation).
Beta functions: 1-, 2-loop from the standard SM results (Machacek-Vaughn / Arason et al.),
cross-checked term by term against Buttazzo et al. 1307.3536 App. B, eqs. (96)-(101);
3-loop terms transcribed from the same equations (optional, used only to size truncation).
Bottom/tau Yukawas are neglected.

Run as a script: benchmark against Buttazzo eq. (55)-(61) and a control that must fail.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp

K = 1.0 / (16.0 * math.pi ** 2)

# ---------------------------------------------------------------- inputs (Buttazzo Table 2)
MT_REF = 173.34
MH_REF = 125.15
AS_REF = 0.1184
MW_REF = 80.384
MZ = 91.1876
V_FERMI = 246.21971
MPL = 1.2209e19            # Buttazzo's M_Pl ~ 1.2e19 GeV (non-reduced)
MPL_RED = MPL / math.sqrt(8 * math.pi)   # 2.435e18 GeV


def couplings_at_mt(Mt=MT_REF, Mh=MH_REF, a3=AS_REF, MW=MW_REF):
    """MS-bar couplings at mu = M_t, Buttazzo et al. eqs. (55), (57)-(60) (NNLO, + 3-loop QCD in yt)."""
    lam = 0.12604 + 0.00206 * (Mh - 125.15) - 0.00004 * (Mt - 173.34)
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (a3 - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (a3 - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    g1 = math.sqrt(5.0 / 3.0) * gY
    return np.array([g1, g2, g3, yt, lam])


def mt_from_yt(yt, a3=AS_REF):
    """Invert eq. (57): pole M_t from yt(mu = M_t)."""
    return 173.34 + (yt - 0.93690 + 0.00042 * (a3 - 0.1184) / 0.0007) / 0.00556


# ---------------------------------------------------------------- beta functions
def beta_sm(t, y, loops=2, control=None):
    g1, g2, g3, yt, lam = y
    G1, G2, G3, T = g1 * g1, g2 * g2, g3 * g3, yt * yt
    # ---- one loop (d/d ln mu)
    b1 = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
    if control == "b3_wrong":
        b1 = np.array([41.0 / 10.0, -19.0 / 6.0, -6.0])
    dg1 = K * b1[0] * g1 ** 3
    dg2 = K * b1[1] * g2 ** 3
    dg3 = K * b1[2] * g3 ** 3
    dyt = K * yt * (4.5 * T - 8.0 * G3 - 2.25 * G2 - 17.0 / 20.0 * G1)
    dlam = K * (24.0 * lam ** 2 + 12.0 * lam * T - 6.0 * T * T
                - 9.0 * lam * G2 - 9.0 / 5.0 * lam * G1
                + 9.0 / 8.0 * G2 * G2 + 27.0 / 200.0 * G1 * G1 + 9.0 / 20.0 * G1 * G2)
    if loops >= 2:
        K2 = K * K
        dg1 += K2 * g1 ** 3 * (199.0 / 50.0 * G1 + 27.0 / 10.0 * G2 + 44.0 / 5.0 * G3 - 17.0 / 10.0 * T)
        dg2 += K2 * g2 ** 3 * (9.0 / 10.0 * G1 + 35.0 / 6.0 * G2 + 12.0 * G3 - 1.5 * T)
        dg3 += K2 * g3 ** 3 * (11.0 / 10.0 * G1 + 4.5 * G2 - 26.0 * G3 - 2.0 * T)
        s_g34 = -108.0 if control != "yt_g34_sign" else +108.0
        dyt += K2 * yt * (T * (-12.0 * T - 12.0 * lam + 36.0 * G3 + 225.0 / 16.0 * G2 + 393.0 / 80.0 * G1)
                          + 6.0 * lam ** 2 + s_g34 * G3 * G3 - 23.0 / 4.0 * G2 * G2
                          + 1187.0 / 600.0 * G1 * G1 + 9.0 * G3 * G2 + 19.0 / 15.0 * G3 * G1
                          - 9.0 / 20.0 * G2 * G1)
        br = (lam ** 2 * (-156.0 * lam - 72.0 * T + 54.0 * G2 + 54.0 / 5.0 * G1)
              + lam * T * (-1.5 * T + 40.0 * G3 + 45.0 / 4.0 * G2 + 17.0 / 4.0 * G1)
              + lam * (-73.0 / 16.0 * G2 * G2 + 1887.0 / 400.0 * G1 * G1 + 117.0 / 40.0 * G2 * G1)
              + T * T * (15.0 * T - 16.0 * G3 - 4.0 / 5.0 * G1)
              + T * (-9.0 / 8.0 * G2 * G2 - 171.0 / 200.0 * G1 * G1 + 63.0 / 20.0 * G2 * G1)
              + 305.0 / 32.0 * G2 ** 3 - 3411.0 / 4000.0 * G1 ** 3
              - 289.0 / 160.0 * G2 * G2 * G1 - 1677.0 / 800.0 * G2 * G1 * G1)
        dlam += 2.0 * K2 * br
    if loops >= 3:
        K3 = K ** 3
        # Buttazzo (96)-(98): d g^2 / d ln mu^2 = g^4 K3 [..]  ->  dg/dln mu = g^3 K3 [..]
        f1 = (T * (189.0 / 16.0 * T - 29.0 / 5.0 * G3 - 471.0 / 32.0 * G2 - 2827.0 / 800.0 * G1)
              + lam * (-9.0 / 5.0 * lam + 9.0 / 10.0 * G2 + 27.0 / 50.0 * G1)
              + 297.0 / 5.0 * G3 * G3 + 789.0 / 64.0 * G2 * G2 - 388613.0 / 24000.0 * G1 * G1
              - 3.0 / 5.0 * G3 * G2 - 137.0 / 75.0 * G3 * G1 + 123.0 / 160.0 * G2 * G1)
        f2 = (T * (147.0 / 16.0 * T - 7.0 * G3 - 729.0 / 32.0 * G2 - 593.0 / 160.0 * G1)
              + lam * (-3.0 * lam + 1.5 * G2 + 3.0 / 10.0 * G1)
              + 81.0 * G3 * G3 + 324953.0 / 1728.0 * G2 * G2 - 5597.0 / 1600.0 * G1 * G1
              + 39.0 * G3 * G2 - G3 * G1 / 5.0 + 873.0 / 160.0 * G2 * G1)
        f3 = (T * (15.0 * T - 40.0 * G3 - 93.0 / 8.0 * G2 - 101.0 / 40.0 * G1)
              + 65.0 / 2.0 * G3 * G3 + 109.0 / 8.0 * G2 * G2 - 523.0 / 120.0 * G1 * G1
              + 21.0 * G3 * G2 + 77.0 / 15.0 * G3 * G1 - 3.0 / 40.0 * G2 * G1)
        dg1 += K3 * g1 ** 3 * f1
        dg2 += K3 * g2 ** 3 * f2
        dg3 += K3 * g3 ** 3 * f3 + K ** 4 * g3 ** 3 * (-2472.28) * G3 ** 3
        fl = (lam ** 3 * (6011.35 * lam + 873.0 * T - 387.452 * G2 - 77.490 * G1)
              + lam ** 2 * T * (1768.26 * T + 160.77 * G3 - 359.539 * G2 - 63.869 * G1)
              + lam ** 2 * (-790.28 * G2 * G2 - 185.532 * G1 * G1 - 316.64 * G2 * G1)
              + lam * T * T * (-223.382 * T - 662.866 * G3 - 5.470 * G2 - 21.015 * G1)
              + lam * T * (356.968 * G3 * G3 - 319.664 * G2 * G2 - 74.8599 * G1 * G1
                           + 15.1443 * G3 * G2 + 17.454 * G3 * G1 + 5.615 * G2 * G1)
              + lam * G2 * G2 * (-57.144 * G3 + 865.483 * G2 + 79.638 * G1)
              + lam * G1 * G1 * (-8.381 * G3 + 61.753 * G2 + 28.168 * G1)
              + T ** 3 * (-243.149 * T + 250.494 * G3 + 74.138 * G2 + 33.930 * G1)
              + T * T * (-50.201 * G3 * G3 + 15.884 * G2 * G2 + 15.948 * G1 * G1
                         + 13.349 * G3 * G2 + 17.570 * G3 * G1 - 70.356 * G2 * G1)
              + T * G3 * (16.464 * G2 * G2 + 1.016 * G1 * G1 + 11.386 * G2 * G1)
              + T * G2 * G2 * (62.500 * G2 + 13.041 * G1)
              + T * G1 * G1 * (10.627 * G2 + 11.117 * G1)
              + G3 * (7.536 * G2 ** 3 + 0.663 * G1 ** 3 + 1.507 * G2 * G2 * G1 + 1.105 * G2 * G1 * G1)
              - 114.091 * G2 ** 4 - 1.508 * G1 ** 4 - 37.889 * G2 ** 3 * G1
              + 6.500 * G2 * G2 * G1 * G1 - 1.543 * G2 * G1 ** 3)
        dlam += 2.0 * K3 * fl
        fy = (T * T * (58.6028 * T + 198.0 * lam - 157.0 * G3 - 1593.0 / 16.0 * G2 - 2437.0 / 80.0 * G1)
              + lam * T * (15.0 / 4.0 * lam + 16.0 * G3 - 135.0 / 2.0 * G2 - 127.0 / 10.0 * G1)
              + T * (363.764 * G3 * G3 + 16.990 * G2 * G2 - 24.422 * G1 * G1
                     + 48.370 * G3 * G2 + 18.074 * G3 * G1 + 34.829 * G2 * G1)
              + lam ** 2 * (-36.0 * lam + 45.0 * G2 + 9.0 * G1)
              + lam * (-171.0 / 16.0 * G2 * G2 - 1089.0 / 400.0 * G1 * G1 + 117.0 / 40.0 * G2 * G1)
              - 619.35 * G3 ** 3 + 169.829 * G2 ** 3 + 16.099 * G1 ** 3
              + 73.654 * G3 * G3 * G2 - 15.096 * G3 * G3 * G1 - 21.072 * G3 * G2 * G2
              - 22.319 * G3 * G1 * G1 - 321.0 / 20.0 * G3 * G2 * G1
              - 4.743 * G2 * G2 * G1 - 4.442 * G2 * G1 * G1)
        dyt += K3 * yt * fy
    return np.array([dg1, dg2, dg3, dyt, dlam])


def run(y0, mu0, mu1, loops=2, control=None, dense=False):
    sol = solve_ivp(lambda t, y: beta_sm(t, y, loops, control), (math.log(mu0), math.log(mu1)),
                    np.array(y0, dtype=float), method="DOP853", rtol=1e-11, atol=1e-13,
                    dense_output=dense)
    if not sol.success:
        raise RuntimeError(sol.message)
    return (sol.y[:, -1], sol) if dense else sol.y[:, -1]


# ---------------------------------------------------------------- benchmark
BUTTAZZO_MPL = {"g1": 0.6154, "g2": 0.5055, "g3": 0.4873, "yt": 0.3825, "lam": -0.0143}
NAMES = ["g1", "g2", "g3", "yt", "lam"]


def benchmark(out):
    y0 = couplings_at_mt()
    out.append("Start (Buttazzo NNLO at mu = Mt = 173.34): " +
               ", ".join("%s=%.5f" % (n, v) for n, v in zip(NAMES, y0)))
    res = {}
    for loops in (1, 2, 3):
        yP = run(y0, MT_REF, MPL, loops)
        res[loops] = yP
        out.append("loops=%d  at M_Pl=1.2209e19: " % loops +
                   ", ".join("%s=%.4f (B %+.4f)" % (n, v, v - BUTTAZZO_MPL[n]) for n, v in zip(NAMES, yP)))
    # tolerances: 3-loop must agree to 0.0010 in every coupling; 2-loop to 0.003 in g, yt, lam
    ok3 = all(abs(res[3][i] - BUTTAZZO_MPL[n]) < 0.0010 for i, n in enumerate(NAMES))
    ok2 = all(abs(res[2][i] - BUTTAZZO_MPL[n]) < 0.0030 for i, n in enumerate(NAMES))
    out.append("PASS 3-loop within 0.0010 of Buttazzo (61): %s" % ok3)
    out.append("PASS 2-loop within 0.0030 of Buttazzo (61): %s" % ok2)
    # Buttazzo slopes (61d): dyt(MPl)/dMt = 0.0051/GeV; (61e) dlam/dMt = -0.0066/GeV
    yA = run(couplings_at_mt(Mt=174.34), 174.34, MPL, 3)
    out.append("slope check (3-loop): dyt(MPl)/dMt = %.4f (B 0.0051), dlam(MPl)/dMt = %.4f (B -0.0066)" %
               (yA[3] - res[3][3], yA[4] - res[3][4]))
    # controls (must FAIL the 2-loop tolerance)
    for c in ("b3_wrong", "yt_g34_sign"):
        yc = run(y0, MT_REF, MPL, 2, control=c)
        okc = all(abs(yc[i] - BUTTAZZO_MPL[n]) < 0.0030 for i, n in enumerate(NAMES))
        out.append("CONTROL %-12s: " % c + ", ".join("%s=%.4f" % (n, v) for n, v in zip(NAMES, yc)) +
                   "  -> passes tolerance? %s (must be False)" % okc)
    # a few intermediate scales for later comparison with the record's engine
    for mu in (1e4, 1e8, 1e10, 1e13, 1e16, MPL_RED, MPL):
        y2 = run(y0, MT_REF, mu, 2)
        y3 = run(y0, MT_REF, mu, 3)
        out.append("mu=%.3e  2L: " % mu + " ".join("%.5f" % v for v in y2) +
                   "   3L: " + " ".join("%.5f" % v for v in y3))
    return res


if __name__ == "__main__":
    import os
    out = []
    benchmark(out)
    txt = "\n".join(out)
    print(txt)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "P_sm_rge_output.txt"), "w") as f:
        f.write(txt + "\n")
