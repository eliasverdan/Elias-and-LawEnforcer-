"""FVS_A_other.py -- Method A, all sectors other than the scalar-harmonic (Y_k Y_l) sector.

Background and conventions as in FVS_A_scalar.py (M_p x S^{n_1}(R_1) x S^{n_2}(R_2), n_i-form flux c_i vol on each
sphere, K = (p-1)/L^2, box_x phi = m2 phi).  Harmonic data on S^n(R) (standard, e.g. Ikeda-Taniguchi / Rubin-Ordonez):
  scalars:            -lam  = k(k+n-1)/R^2,                          k >= 0
  transverse vectors: -kap  = (l+1)(l+n-2)/R^2  (Delta_L = box - Ric), l >= 1 ; l = 1 Killing, -kap = 2(n-1)/R^2
  TT tensors:         -tau  = [l(l+n-1) + 2(n-1)]/R^2  (Lichnerowicz),  l >= 2
  co-exact r-forms:   Hodge eigenvalue (l+r)(l+n-1-r)/R^2, l >= 1 ;  exact r-forms: (l+r-1)(l+n-r)/R^2, l >= 1 ;
                      harmonic: r = 0, n only.
Mass formulas (derivation in FVS_A_report.txt sec. 4; they generalise Brown-Dahlen 1310.6360 sec. 5.3-5.6, where every
coupled non-scalar sector involves ONE flux only, so q -> n_j is unambiguous):
  V-T  : vector_j (l>=1) x scalar_i (k>=0), 4D vectors (C^T_{mu,j}, b^T_{mu,j}):
           Max X = [ -lam_tot I + [[-2K, -kap_j], [c_j^2, 0]] ] X,  lam_tot = kap_j + lam_i
           m2 = -lam_tot - K +- sqrt(K^2 - c_j^2 kap_j)    (BD eq. 161; BD eq. 164 prints +K: see Killing check)
  S-TL : vector_j (l>=1) x scalar_i (k>=1), 4D scalars (theta^{LT}_{ij}, beta^{LT}):  (BD eqs. 157, 159)
           m2 = -lam_tot - K +- sqrt(K^2 - c_j^2 kap_j),     lam_tot = kap_j + lam_i
  S-TT': vector_i x vector_j, 4D scalars (theta^TT, beta^TT_{ij..j}, beta^TT_{ji..i}): (BD eqs. 149, 151)
           m2 = -lam_tot ;  -lam_tot - K +- sqrt(K^2 - c_i^2 kap_i - c_j^2 kap_j),  lam_tot = kap_i + kap_j
  S-TT : TT_i (l>=2) x scalar_j: m2 = -tau_i - lam_j - 2(n_i-1)/R_i^2                 (BD eq. 147)
  T2   : massive spin-2 on scalar harmonics: m2 = -lam_1 - lam_2 (physical mass, flat)     (BD eq. 176)
  V-L  : 4D vector from C^L (both scalar harmonics non-constant): m2 = -lam_1 - lam_2 + 2K    (BD eq. 169)
  forms: all components of C4 with <= 2 legs on S^5 and of C2 with no leg on S^3 are decoupled from the metric:
           m2 = Hodge eigenvalue of the co-exact internal form >= 0 (= 0 only for harmonic forms).  (BD eq. 185)
This script: Killing / massless checks, the K-sign resolution of BD 161 vs 164, the in-repo cross-check against the
kk_thresholds vector branches, and evaluation at the comparison points rho = 0.77 ONLY.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp


def say(*a):
    print(' '.join(str(x) for x in a), flush=True)


def mu_s(k, n, R2):  # -lam
    return k * (k + n - 1) / R2


def mu_v(l, n, R2):  # -kap
    return (l + 1) * (l + n - 2) / R2


def mu_tt(l, n, R2):  # -tau
    return (l * (l + n - 1) + 2 * (n - 1)) / R2


def VT(lv, nj, R2j, c2j, ks, ni, R2i, K=0.0):
    lt = -mu_v(lv, nj, R2j) - mu_s(ks, ni, R2i)
    kap = -mu_v(lv, nj, R2j)
    M = -lt * np.eye(2) + np.array([[-2 * K, -kap], [c2j, 0.0]])
    ev = np.sort(np.linalg.eigvals(M).real)
    cf = np.sort([-lt - K + s * np.sqrt(K ** 2 - c2j * kap) for s in (-1, 1)])
    return M, ev, cf


def STL(lv, nj, R2j, c2j, ks, ni, R2i, K=0.0):
    lt = -mu_v(lv, nj, R2j) - mu_s(ks, ni, R2i)
    kap = -mu_v(lv, nj, R2j)
    M = -lt * np.eye(2) + np.array([[0.0, c2j], [-kap, -2 * K]])   # BD eq. 157 with the sign that reproduces BD eq. 159
    return M, np.sort(np.linalg.eigvals(M).real)


def STTp(li, ni, R2i, c2i, lj, nj, R2j, c2j, K=0.0):
    ki, kj = -mu_v(li, ni, R2i), -mu_v(lj, nj, R2j)
    lt = ki + kj
    M = -lt * np.eye(3) + np.array([[0.0, c2j, 0.0], [-kj, -2 * K, -ki], [0.0, c2i, 0.0]])
    return M, np.sort(np.linalg.eigvals(M).real)


def main():
    ok = True
    say('=' * 110)
    say('(O1) Killing vectors give massless 4D vectors (V-T minus branch), any K; the sign of K in BD 161 vs 164')
    say('=' * 110)
    for (n, R2, K) in [(5, 1.0, 0.0), (3, 0.6, 0.0), (5, 1.0, -0.3), (3, 1.2, 0.07), (4, 0.9, -1.1)]:
        c2 = 2 * ((n - 1) / R2 - K)
        M, ev, cf = VT(1, n, R2, c2, 0, 3, 1.0, K)
        bd164 = np.sort([mu_v(1, n, R2) + K + s * np.sqrt(K ** 2 + c2 * mu_v(1, n, R2)) for s in (-1, 1)])
        good = abs(ev[0]) < 1e-12 and np.allclose(ev, cf)
        ok &= good
        say('  n=%d R^2=%.2f K=%+.2f : eig(BD161 matrix) = %s, closed form (-K) = %s, BD164 (+K) = %s  [%s]'
            % (n, R2, K, np.round(ev, 12), np.round(cf, 12), np.round(bd164, 6), 'PASS' if good else 'FAIL'))
    say('  -> the matrix of BD eq. 161 (equivalently m2 = -lam_tot - K -+ ...) makes the Killing vector exactly massless')
    say('     for every K; the printed BD eq. 164 (+K) would give m2 = 2K.  We use -K.  (Irrelevant for K = 0.)')
    say('')
    say('=' * 110)
    say('(O2) in-repo cross-check: kk_thresholds vector branches  C6 +- sqrt(8 C6) + rho^2 C4  (S^5 vectors) and')
    say('     C6 + rho^2 (C4 +- 2 sqrt C4) (S^3 vectors), with C6, C4 the Hodge eigenvalues in units of the radius')
    say('=' * 110)
    for rho in (0.77, 1.1):          # any rho: this is an identity check, no stability content
        R2b = 1 / rho ** 2
        for lv in (1, 2, 3):
            for ks in (0, 1, 2):
                M, ev, cf = VT(lv, 5, 1.0, 8.0, ks, 3, R2b)
                C6, C4 = mu_v(lv, 5, 1.0), ks * (ks + 2)
                kk = np.sort([C6 + s * np.sqrt(8 * C6) + rho ** 2 * C4 for s in (-1, 1)])
                g1 = np.allclose(ev, kk)
                M, ev3, cf3 = VT(lv, 3, R2b, 4.0 / R2b, ks, 5, 1.0)
                C4v, C6s = (lv + 1) ** 2, ks * (ks + 4)
                kk3 = np.sort([C6s + rho ** 2 * (C4v + s * 2 * np.sqrt(C4v)) for s in (-1, 1)])
                g2 = np.allclose(ev3, kk3)
                ok &= g1 and g2
        say('  rho = %.2f : all (l_v <= 3, k <= 2) branches agree with kk_thresholds 0.2(c)  [%s]' % (rho, 'PASS' if ok else 'FAIL'))
    say('')
    say('=' * 110)
    say('(O3) positivity structure at K = 0 (analytic, recorded):')
    say('  V-T, S-TL: m2 = mu_v + mu_s -+ c_j sqrt(mu_v),  mu_v >= c_j^2 = 2(n_j-1)/R_j^2  =>  m2 >= mu_s >= 0,')
    say('             = 0 only for (Killing, k = 0) in V-T [gauge bosons]; S-TL needs k >= 1 so m2 >= mu_s > 0.')
    say('  S-TT\'  : m2 = mu_i + mu_j -+ sqrt(c_i^2 mu_i + c_j^2 mu_j) >= mu_i + mu_j - sqrt(mu_i^2 + mu_j^2) > 0.')
    say('  S-TT  : m2 = l(l+n_i-1)/R_i^2 + mu_s >= 2(n_i+1)/R_i^2 > 0.  (Hopf squashing of S^5 = TT, l = 2 -> 12/a^2.)')
    say('  T2, V-L: m2 = mu_1 + mu_2 > 0 (non-constant harmonic).  forms: Hodge eigenvalues >= 0.')
    say('=' * 110)
    # (O4) comparison points rho = 0.77
    say('')
    say('=' * 110)
    say('(O4) comparison points rho = a/b = 0.77 (a = 1; c5^2 = 8, c3^2 = 4 rho^2).  Labels (k,l) = (S^5 level, S^3 level);')
    say('     in a vector/TT sector the level on the sphere carrying the vector/tensor index is that sphere\'s entry.')
    say('=' * 110)
    rho = 0.77
    R2b = 1 / rho ** 2
    c5, c3 = 8.0, 4.0 / R2b
    pts = [(0, 0), (2, 0), (0, 2), (1, 1), (2, 3), (3, 1), (4, 4)]
    for (k, l) in pts:
        say('  (k,l) = (%d,%d):' % (k, l))
        if k >= 1:
            M, ev, cf = VT(k, 5, 1.0, c5, l, 3, R2b)
            say('     V-T  [vector_S5(l_v=%d) x scalar_S3(%d)]  M = %s  m2 = %s' % (k, l, np.round(M, 8).tolist(), np.round(ev, 8).tolist()))
            if l >= 1:
                M, ev = STL(k, 5, 1.0, c5, l, 3, R2b)
                say('     S-TL [vector_S5(%d) x scalar_S3(%d)]  M = %s  m2 = %s' % (k, l, np.round(M, 8).tolist(), np.round(ev, 8).tolist()))
        if l >= 1:
            M, ev, cf = VT(l, 3, R2b, c3, k, 5, 1.0)
            say('     V-T  [vector_S3(l_v=%d) x scalar_S5(%d)]  M = %s  m2 = %s' % (l, k, np.round(M, 8).tolist(), np.round(ev, 8).tolist()))
            if k >= 1:
                M, ev = STL(l, 3, R2b, c3, k, 5, 1.0)
                say('     S-TL [vector_S3(%d) x scalar_S5(%d)]  M = %s  m2 = %s' % (l, k, np.round(M, 8).tolist(), np.round(ev, 8).tolist()))
        if k >= 1 and l >= 1:
            M, ev = STTp(k, 5, 1.0, c5, l, 3, R2b, c3)
            say('     S-TT\' [vector_S5(%d) x vector_S3(%d)]  M = %s  m2 = %s' % (k, l, np.round(M, 8).tolist(), np.round(ev, 8).tolist()))
        if k >= 2:
            say('     S-TT [TT_S5(%d) x scalar_S3(%d)]  m2 = %.8f' % (k, l, mu_tt(k, 5, 1.0) - 8.0 + mu_s(l, 3, R2b)))
        if l >= 2:
            say('     S-TT [TT_S3(%d) x scalar_S5(%d)]  m2 = %.8f' % (l, k, mu_tt(l, 3, R2b) - 4.0 / R2b + mu_s(k, 5, 1.0)))
        if (k, l) != (0, 0):
            say('     T2 [spin-2 on Y_k Y_l]  m2 = %.8f' % (mu_s(k, 5, 1.0) + mu_s(l, 3, R2b)))
            if k >= 1 and l >= 1:
                say('     V-L [C^L vector on Y_k Y_l]  m2 = %.8f' % (mu_s(k, 5, 1.0) + mu_s(l, 3, R2b)))
    say('\n(O) overall checks:', 'PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
