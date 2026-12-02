"""V1_f3_families.py -- verifier V1, item 4 (finding F-3).

Own explicit construction for N_f families: H_F = (family) (x) (L, R, L^c, R^c) (x) colour 4 (x) isospin 2,
dim 32 N_f. Gauge: rho(T) = pi(T) + J pi(T) J^-1 (antiparticles carry -T^*). C = -Tr_HF(rho(iT)^2) per generator with
Tr_fund T^2 = 1/2. a4 (own derivation, V1_f2_kinetic.py + the standard Clifford identity): gauge term
(f0/16pi^2)(2/3) C F^a F^a = (1/4 g^2) F^a F^a  =>  g^2 = 6 pi^2/(f0 C); scalar kinetic c4 Tr (dD_F)^2 and quartic
c4 Tr D_F^4 with c4 = f0/8pi^2. Canonical couplings follow from explicit traces of the structured D_F:
 - Majorana field sigma on the nu_R line, family matrix Y_M (complex symmetric): kinetic K |d sigma|^2, quartic
   Q |sigma|^4 -> lambda = c4 Q/K^2 (V = lambda |sigma_c|^4), sum_f y_M^2 = Tr(Y^dag Y)/K (canonical Yukawa matrix).
 - quaternionic bidoublet (one doublet H coupling equally to u, d, nu, e), family matrix Y_D: lambda_H, sum y^2.
Expected (record, three families, one dominant family): lambda = 8 g^2 rho, y_M^2 = 8 g^2, y^2 = g^2/2,
lambda_H = g^2/2. Claim F-3: one-family normalisation (N_f = 1, C = 4) gives 1/3 of each.
CONTROL: drop the J part of the gauge representation (C = 2 N_f): ratios move by 2 (must be rejected).
CHECK of the Clifford gauge identity: tr_spin[(1/2 g^mu g^nu W_mu nu)^2] = -2 W_mu nu W_mu nu (W antisymmetric).
"""
import numpy as np
from itertools import product
rng = np.random.default_rng(3)

# ---- Clifford identity used for the a4 gauge coefficient
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.])
Z2 = np.zeros((2, 2))
g = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (sx, sy, sz)] + [np.block([[Z2, s0], [s0, Z2]])]
W = rng.normal(size=(4, 4)); W = W - W.T
lhs = np.trace(sum(0.5 * g[m] @ g[n] * W[m, n] for m in range(4) for n in range(4)) @
               sum(0.5 * g[m] @ g[n] * W[m, n] for m in range(4) for n in range(4))).real
print('Clifford: tr[(1/2 g g W)^2] = %.10f ; -2 sum W^2 = %.10f -> %s' % (lhs, -2 * (W * W).sum(),
      'PASS' if abs(lhs + 2 * (W * W).sum()) < 1e-9 else 'FAIL'))
print('  => a4 gauge part: (1/360)[180 tr E^2 + 30 tr Omega^2] -> (1/360)(-360 + 120) tr_F Omega^2 = -(2/3) tr_F Omega^2'
      ' = +(2/3) C F^a F^a')

def basis(Nf):
    idx = {}
    for k, (f, t, c, i) in enumerate(product(range(Nf), range(4), range(4), range(2))):
        idx[(f, t, c, i)] = k
    return idx

def gauge_C(Nf, with_J=True):
    idx = basis(Nf); n = len(idx)
    # one generator of each factor, normalised Tr_fund T^2 = 1/2
    T4 = np.zeros((4, 4), complex); T4[0, 1] = T4[1, 0] = 0.5
    T2 = 0.5 * sx
    out = {}
    for name in ('su4', 'su2L', 'su2R'):
        R = np.zeros((n, n), complex)
        for (f, t, c, i), k in idx.items():
            for (f2, t2, c2, i2), k2 in idx.items():
                if f2 != f or t2 != t:
                    continue
                anti = t >= 2
                base_t = t % 2            # 0 = L, 1 = R
                if name == 'su4' and i2 == i:
                    val = T4[c, c2]
                elif name == 'su2L' and base_t == 0 and c2 == c:
                    val = T2[i, i2]
                elif name == 'su2R' and base_t == 1 and c2 == c:
                    val = T2[i, i2]
                else:
                    val = 0.0
                if anti:
                    if not with_J:
                        val = 0.0
                    else:
                        val = -np.conj(val)
                R[k, k2] = val
        out[name] = np.trace(R @ R).real
    return out

def DF(Nf, YD, YM, Hdoub, sigma):
    """D_F with Dirac block Y_D (x) 1_4 (x) phi(H) on L<-R (phi quaternionic from the doublet H), Majorana
    sigma Y_M on (nu_R, nu_R^c); antiparticle Dirac block conj."""
    idx = basis(Nf); n = len(idx)
    a, b = Hdoub
    phi = np.array([[a, b], [-np.conj(b), np.conj(a)]])         # quaternionic bidoublet, tr phi^dag phi = 2|H|^2
    D = np.zeros((n, n), complex)
    for f in range(Nf):
        for f2 in range(Nf):
            for c in range(4):
                for i in range(2):
                    for j in range(2):
                        v = YD[f, f2] * phi[i, j]
                        D[idx[(f, 0, c, i)], idx[(f2, 1, c, j)]] += v                 # L <- R
                        D[idx[(f, 2, c, i)], idx[(f2, 3, c, j)]] += np.conj(v)        # L^c <- R^c
            # Majorana on nu_R: colour 3 (lepton), isospin 0 (up): R^c <- R block
            m = sigma * YM[f, f2]
            D[idx[(f, 3, 3, 0)], idx[(f2, 1, 3, 0)]] += m
    D = D + D.conj().T
    return D

def couplings(Nf, YD, YM, with_J=True):
    C = gauge_C(Nf, with_J)
    Cv = C['su4']; assert abs(C['su4'] - C['su2L']) < 1e-12 and abs(C['su4'] - C['su2R']) < 1e-12
    f0 = 1.0
    c4 = f0 / (8 * np.pi ** 2)
    g2 = 6 * np.pi ** 2 / (f0 * Cv)
    # Majorana: kinetic from Tr (dD)^2 with d sigma = 1 (complex direction), quartic Tr D^4 at |sigma| = 1
    A = DF(Nf, 0 * YD, YM, (0, 0), 1.0)
    K = c4 * 0.5 * np.trace(A @ A).real        # D(sigma) = sigma A_+ + h.c.; Tr(dD)^2 = 2|dsigma|^2 Tr(A_+ A_+^dag)
    # careful: A here is D(1) = A_+ + A_+^dag; Tr(A^2) = 2 Tr(A_+ A_+^dag); kinetic c4 * 2 Tr(A_+ A_+^dag) |dsigma|^2
    Ksig = c4 * np.trace(A @ A).real            # = c4 * 2 Tr(A_+ A_+^dag)
    Q = np.trace(np.linalg.matrix_power(A, 4)).real
    lam = c4 * Q / Ksig ** 2
    yM2 = np.trace(YM.conj().T @ YM).real / Ksig
    # doublet: H = (a, 0) real direction a = 1
    B = DF(Nf, YD, 0 * YM, (1.0, 0.0), 0.0)
    KH = c4 * np.trace(B @ B).real               # kinetic coefficient for |dH|^2 (complex H, real direction)
    QH = np.trace(np.linalg.matrix_power(B, 4)).real
    lamH = c4 * QH / KH ** 2
    y2 = np.trace(YD.conj().T @ YD).real / KH
    return dict(C=Cv, g2=g2, lam=lam / g2, yM2=yM2 / g2, y2=y2 / g2, lamH=lamH / g2)

def rank1(Nf):
    Y = np.zeros((Nf, Nf), complex); Y[-1, -1] = 1.0
    return Y

print('')
print('%-34s %5s | %10s %10s %10s %10s | expected' % ('case', 'C', 'lam/g^2', 'yM^2/g^2', 'y^2/g^2', 'lamH/g^2'))
cases = [('N_f = 3, one dominant family', 3, rank1(3), rank1(3), True, '8, 8, 0.5, 0.5 (record)'),
         ('N_f = 3, democratic (rho = 1/3)', 3, np.eye(3) + 0j, np.eye(3) + 0j, True, '8 rho = 2.667; sum y^2 = 8, 0.5'),
         ('N_f = 1 (own gauge trace C = 4)', 1, rank1(1), rank1(1), True, '1/3 of the record: 2.667, 2.667, 0.1667, 0.1667'),
         ('CONTROL N_f = 3 without J (C = 6)', 3, rank1(3), rank1(3), False, 'must NOT give 8, 8, 0.5, 0.5')]
res = {}
for lab, Nf, YD, YM, wJ, exp in cases:
    r = couplings(Nf, YD, YM, wJ)
    res[lab] = r
    print('%-34s %5.1f | %10.5f %10.5f %10.5f %10.5f | %s' % (lab, r['C'], r['lam'], r['yM2'], r['y2'], r['lamH'], exp))
r3, r1 = res['N_f = 3, one dominant family'], res['N_f = 1 (own gauge trace C = 4)']
print('')
print('ratios one-family / three-family: lam %.6f  yM^2 %.6f  y^2 %.6f  lamH %.6f   (claim: 1/3 each)'
      % (r1['lam'] / r3['lam'], r1['yM2'] / r3['yM2'], r1['y2'] / r3['y2'], r1['lamH'] / r3['lamH']))
ok = all(abs(v - w) < 1e-9 for v, w in zip([r3['lam'], r3['yM2'], r3['y2'], r3['lamH']], [8, 8, 0.5, 0.5]))
print('record values at N_f = 3, one dominant family: %s' % ('REPRODUCED' if ok else 'NOT reproduced'))
rc = res['CONTROL N_f = 3 without J (C = 6)']
print('control rejected: %s' % (abs(rc['yM2'] - 8) > 1e-3))
