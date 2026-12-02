"""Scoping FUB, cases C and D (short, independent; numpy only).

Usage: py -3.11 fub_theta_disc.py > out/fub_theta_disc_run1_output.txt

CASE C. The one-loop regeneration of theta-bar in the Hermitian (parity + CP) form.
  Record (premise_tests_2026-11-16/NOTE.md s.8, s.11; SPEC J8): every regeneration trace is a multiple of
  I = Tr(F^2 [H, G']), H and F real symmetric, G' real antisymmetric N x N family matrices; theta-bar ~ 0.05 at
  generic N = 3 fits (bound 1e-10). How does I depend on N?
  Computed: (a) the number of independent terms; (b) I identically zero at N = 1; (c) the rms of I over random
  matrices of unit Frobenius norm per matrix and of unit entry size; (d) a hierarchical N = 3 pattern with one added
  heavy family: ratio |I_4| / |I_3| for random small mixings; (e) the parameter count of the aligned form [H, F] = 0
  against the observables it would have to fit, as functions of N.

CASE D. The gauged family-number remnant.
  Record (family_number_bound_2026-11-13/NOTE.md s.4b-4f, DISPOSITIONS_FN.txt): the anomaly-free part of U(1)_X
  (every 16 of charge 1) is Z_{4N}; modulo the centre Z_4 of SU(4) it is Z_N. An operator of charge X is forbidden
  iff 4N does not divide X. Tabulated for N = 1..8: the X = +-4 quartics (32 of the 38), the X = +-8 quartics (6:
  R^4, R^2 L^2, L^4 + c.c.; R^4 is the n-nbar coupling), Delta B = 1 (X = 4), Delta B = 2 (X = 8), the sphaleron
  (X = 4N), and whether Z_{4N} = Z_4 x Z_N splits (iff gcd(4, N) = 1).

PRE-REGISTRATION (19 Nov 2026, before the first run)
  C1. I = 0 identically at N = 1, generic nonzero for N >= 2; N(N-1)/2 independent terms.                  (certain)
  C2. Unit-entry ensemble: rms I grows roughly like N^2.5; unit-Frobenius ensemble: falls slowly with N.   (70 %)
  C3. Adding a heavy family (Yukawa >= the top's) to a hierarchical N = 3 pattern raises |I| by a factor > 1 in the
      median unless its mixing is below the 2-3 mixing.                                                    (80 %)
  C4. No squeeze from theta-bar: the condition already FAILS at N = 3 (theta-bar is a declared input), so nothing
      can "pass at 3 and fail at 4".                                                                      (certain)
  D1. Every X-charged quartic and Delta B = 1, 2 are forbidden for every N >= 3; N = 2 leaves the X = +-8 set;
      N = 1 leaves everything. No upper bound from the remnant.                                            (95 %)
  D2. The split Z_4 x Z_N exists for odd N only. Nothing in the record requires the split.                 (90 %)
"""
import sys, math
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

rng = np.random.default_rng(20261119)


def rand_sym(n, scale=1.0):
    a = rng.normal(size=(n, n)); return scale * (a + a.T) / math.sqrt(2)


def rand_asym(n, scale=1.0):
    a = rng.normal(size=(n, n)); return scale * (a - a.T) / math.sqrt(2)


def inv(H, F, G):
    return float(np.trace(F @ F @ (H @ G - G @ H)))


print('CASE C')
print(' (a,b,c) random ensembles, 20000 draws each')
print('  N  terms N(N-1)/2   rms I (unit entries)   rms I (unit Frobenius norms)   max|I| at N=1')
for n in range(1, 7):
    v1 = []; v2 = []
    for _ in range(20000):
        H, F, G = rand_sym(n), rand_sym(n), rand_asym(n)
        v1.append(inv(H, F, G))
        nh, nf, ng = np.linalg.norm(H), np.linalg.norm(F), np.linalg.norm(G)
        v2.append(inv(H / nh, F / nf, G / ng) if ng > 0 else 0.0)
    print('  %d  %2d                %10.4f             %10.5f                    %s'
          % (n, n * (n - 1) // 2, np.sqrt(np.mean(np.square(v1))), np.sqrt(np.mean(np.square(v2))),
             ('%.1e' % np.abs(v1).max()) if n == 1 else ''))
r = [None]
print(' (d) hierarchical pattern: H = diag(h), F = O diag(f) O^T with random rotation angles of size th,')
print('     G\' antisymmetric with entries g * sqrt(h_i h_j) * N(0,1).  N = 3: h = 0.46 (1e-5, 7e-3, 1),')
print('     f = (6e-9, 8e-3, 1) * 0.0745 (C1\'s pattern). N = 4 adds h4, f4 and mixings of size th4 with the others.')


def rot(n, angles):
    O = np.eye(n)
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            c, s = math.cos(angles[k]), math.sin(angles[k]); k += 1
            R = np.eye(n); R[i, i] = c; R[j, j] = c; R[i, j] = s; R[j, i] = -s
            O = O @ R
    return O


def I_h(h, f, ang, g=0.3):
    n = len(h); H = np.diag(h); O = rot(n, ang); F = O @ np.diag(f) @ O.T
    Gm = rand_asym(n) * g * np.sqrt(np.outer(h, h))
    return inv(H, F, Gm)


h3 = 0.46 * np.array([1e-5, 7e-3, 1.0]); f3 = 0.0745 * np.array([6e-9, 8e-3, 1.0])
for (h4, f4, th4, lab) in ((0.33, 1e-10, 0.04, 'h4 = 0.33 (LEP-floor-like), f4 = 1e-10 (pseudo-Dirac), th4 = 0.04'),
                           (0.33, 1e-10, 0.2, 'h4 = 0.33, f4 = 1e-10, th4 = 0.2'),
                           (0.33, 0.0745, 0.04, 'h4 = 0.33, f4 = f3, th4 = 0.04'),
                           (2.0, 1e-10, 0.04, 'h4 = 2.0 (350 GeV-like), f4 = 1e-10, th4 = 0.04'),
                           (2.0, 0.0745, 0.2, 'h4 = 2.0, f4 = f3, th4 = 0.2')):
    a3 = []; a4 = []
    for _ in range(4000):
        ang3 = rng.normal(size=3) * 0.2
        a3.append(abs(I_h(h3, f3, ang3)))
        ang4 = np.concatenate([rng.normal(size=6) * 0.2])
        # order of angles in rot(4): (01, 02, 03, 12, 13, 23): the three with index 3 get size th4
        ang4[[2, 4, 5]] = rng.normal(size=3) * th4
        a4.append(abs(I_h(np.append(h3, h4), np.append(f3, f4), ang4)))
    print('     %-62s median|I_3| %.2e  median|I_4| %.2e  ratio %.2f'
          % (lab, np.median(a3), np.median(a4), np.median(a4) / np.median(a3)))
print(' (e) aligned form [H, F] = 0 (no leading-log regeneration): parameters against observables')
print('     parameters = N (H) + N (F) + N(N-1)/2 (G\') + 7 (VEV ratios and scales, as at N = 3: 16 in all)')
print('     observables = 2N quark masses + N charged leptons + (N-1)^2 CKM + (N-1) splittings + N(N-1)/2 angles')
print('  N  parameters  observables (if all were measured)  dof')
for n in range(2, 7):
    p = 2 * n + n * (n - 1) // 2 + 7; o = 3 * n + (n - 1) ** 2 + (n - 1) + n * (n - 1) // 2
    print('  %d  %2d          %2d                                  %+d' % (n, p, o, o - p))

print()
print('CASE D')
print('  N  Z_{4N}  splits as Z_4 x Z_N  X=+-4 quartics  X=+-8 quartics (R^4: n-nbar)  dB=1 (X=4)  dB=2 (X=8)  '
      'sphaleron X=4N   least allowed |dB|')
for n in range(1, 9):
    m = 4 * n
    forb = lambda X: (X % m) != 0
    least = next(k for k in range(1, 100) if not forb(4 * k))
    print('  %d  Z_%-3d  %-19s  %-14s  %-28s  %-10s  %-10s  %-15s  %d'
          % (n, m, 'yes' if math.gcd(4, n) == 1 else 'no', 'forbidden' if forb(4) else 'ALLOWED',
             'forbidden' if forb(8) else 'ALLOWED', 'forbidden' if forb(4) else 'ALLOWED',
             'forbidden' if forb(8) else 'ALLOWED', 'forbidden' if forb(4 * n) else 'allowed', least))
print('  mixed-anomaly check of Z_{4N}: zero modes of U(1)_X (every 16 of charge 1) per instanton:')
for n in range(1, 6):
    su4 = n * (2 * 1 + 2 * 1)          # (4,2,1): 2 fundamentals; (4bar,1,2): 2 antifundamentals; 2 T(fund) = 1
    su2 = n * 4                        # 4 doublets (3 colours + lepton) per family, for L and for R
    print('   N = %d: SU(4) %d, SU(2)_L %d, SU(2)_R %d  -> anomaly-free subgroup Z_%d' % (n, su4, su2, su2,
                                                                                      math.gcd(su4, su2)))
print('done')
