"""Referee check c3: Parts A and B of Test SPS-0.
(1) Part A in closed form for all N_F (large-N_F behaviour of the denominator b1 + c_y r_y + c_yt r_yt).
(2) Part B beyond b0-counting: build the flavour-symmetric matrix of 10s explicitly (10 x Sym^2(N_F)), compute the
    Yukawa fixed point and the gauge fixed-point denominator with the SPS-0 engine, and allow k spectator vector-like
    pairs (gauge-only) to tune b0 to small negative values, i.e. ask whether "OUTSIDE CONTROL" is only a b0-step
    artefact or whether the denominator also kills the fixed point.
(3) The smallest attainable LS-type epsilon for SU(4) when the Part C S-sector (one 10 + N_S pairs) is added to
    fundamental vector-like pairs.
"""
import sys, pathlib
import numpy as np
from fractions import Fraction as Fr
SCR = pathlib.Path(__file__).resolve().parents[4] / 'scripts'
sys.path.insert(0, str(SCR))
from sps0_mv import Theory
from sps0_toys import su_gens, sym_basis, real_rep, su4_toy

K = 16 * np.pi ** 2
print('=== (1) Part A closed form ===')
# b1 = 34/3*16 - 62 (complex 10) - 205/12 N_F ; c_y = 5/4 N_F ; r_y(y only) = 45/(10 + 2 N_F); both: r = 45/(10 + 4 N_F) each
def partA(NF):
    b0 = Fr(41 - 2 * NF, 3)
    b1 = Fr(34 * 16, 3) - 62 - Fr(205, 12) * NF
    cy = Fr(5, 4) * NF
    d_none = b1
    d_y = b1 + cy * Fr(45, 10 + 2 * NF)
    d_both = b1 + 2 * cy * Fr(45, 10 + 4 * NF)
    return b0, b1, d_none, d_y, d_both
th = su4_toy(1)
for NF in (21, 22, 40):
    b0, b1, dn, dy, db = partA(NF)
    th.fm = NF
    print('N_F=%d closed form b0 %s b1 %.4f denominators none %.3f y %.3f both %.3f | engine b0 %.4f b1 %.4f'
          % (NF, b0, float(b1), float(dn), float(dy), float(db), th.b0(), th.b1()))
worst = max(float(partA(NF)[4]) for NF in range(21, 100001))
print('max over N_F = 21..100000 of the largest (both-branch) denominator: %.3f  (limit N_F->inf: -inf, slope -205/12)' % worst)
print('denominator positive requires 119.33 - 17.08 N_F + ~28 > 0, i.e. N_F <= 8, where b0 > 0 (asymptotically free).')

print('\n=== (2) Part B explicit: SU(4), N_F pairs, complex S in 10 x Sym^2(N_F), with k spectator pairs ===')
def partB_theory(NF):
    T = su_gens(4); E = sym_basis(4); F = sym_basis(NF)
    nF = 8 * NF
    basis = [np.kron(Fm, Ek) for Fm in F for Ek in E]    # index (i,a) -> 4 i + a ; symmetric, orthonormal
    nz = len(basis); nS = 2 * nz
    TF = []
    for t in T:
        m = np.zeros((nF, nF), complex)
        m[:4 * NF, :4 * NF] = np.kron(np.eye(NF), t)
        m[4 * NF:, 4 * NF:] = np.kron(np.eye(NF), -t.conj())
        TF.append(m)
    TS = []
    for t in T:
        tt = np.kron(np.eye(NF), t)
        M = np.array([[np.trace(bk.T @ (tt @ bl + bl @ tt.T)) for bl in basis] for bk in basis])
        TS.append(-1j * real_rep(1j * M))
    Yy = np.zeros((nS, nF, nF), complex); Yt = np.zeros((nS, nF, nF), complex)
    h = 4 * NF
    for k, bk in enumerate(basis):
        Yy[k, :h, :h] += bk / np.sqrt(2); Yy[nz + k, :h, :h] += -1j * bk / np.sqrt(2)
        Yt[k, h:, h:] += bk / np.sqrt(2); Yt[nz + k, h:, h:] += 1j * bk / np.sqrt(2)
    return Theory(TF, TS, 4.0, [('y', Yy), ('yt', Yt)], [('dummy', np.zeros((1, 1, 1, 1)))])

def gauge_yuk(th, yc):
    g = 0.3
    bg = th.beta_g(g, th.Y(yc))
    return -(bg - (-g ** 3 / K * th.b0() - g ** 5 / K ** 2 * th.b1())) * K ** 2 / g ** 3

def partB_analytic(NF):
    """closed form (Y^b Y^dag a Y^b = 0 because only S* couples to psi psi):
       16pi^2 beta_y = y[5(N_F+1)/4 y^2 + (y^2+yt^2)/2 - 45/4 g^2];  c_y = 2 kappa Y4 = 5 N_F (N_F+1)/8 per Yukawa;
       b0 = 44/3 - 2N_F/3 - N_F(N_F+1)/2;  b1 = 544/3 - 205/12 N_F - 62 N_F(N_F+1)/2"""
    p0 = 5 * (NF + 1) / 4 + 0.5
    ry = (45 / 4) / p0
    rb = (45 / 4) / (5 * (NF + 1) / 4 + 1.0)
    cy = 5 * NF * (NF + 1) / 8
    b0 = 44 / 3 - 2 * NF / 3 - NF * (NF + 1) / 2
    b1 = 544 / 3 - 205 / 12 * NF - 62 * NF * (NF + 1) / 2
    return b0, b1, cy, ry, rb
for NF in range(1, 13):
    b0, b1, cy, ry, rb = partB_analytic(NF)
    # spectators: k gauge-only vector-like pairs; b0 -> b0 - 2k/3 ; b1 -> b1 - 205/12 k  (only useful when b0 > 0)
    line = 'N_F=%2d b0 %8.3f b1 %9.2f | denominators y-only %9.2f both %9.2f' % (NF, b0, b1, b1 + cy * ry, b1 + 2 * cy * rb)
    if b0 > 0:
        k = int(np.floor(1.5 * b0)) + 1
        b0k, b1k = b0 - 2 * k / 3, b1 - 205 / 12 * k
        line += ' | with k=%d spectators: b0 %.3f eps %.3f denominators %.2f / %.2f' % (k, b0k, -5.5 * b0k / (44 / 3), b1k + cy * ry, b1k + 2 * cy * rb)
    print(line)

print('engine cross-check of the closed form at N_F = 2 (explicit 10 x Sym^2 model):')
for NF in (2,):
    th = partB_theory(NF)
    rows, r1, r2 = [], [], []
    for (g, y, yt) in ((0.3, 0.4, 0.5), (0.5, 0.2, 0.7), (0.7, 0.6, 0.3), (0.2, 0.9, 0.4)):
        cY, res = th.project_Y(th.beta_Y(g, th.Y([y, yt])))
        rows.append([y * y, yt * yt, g * g]); r1.append(cY[0].real / y); r2.append(cY[1].real / yt)
    p = np.linalg.lstsq(np.array(rows), np.array(r1), rcond=None)[0]
    q = np.linalg.lstsq(np.array(rows), np.array(r2), rcond=None)[0]
    cy, cyt = gauge_yuk(th, [1.0, 0]), gauge_yuk(th, [0, 1.0])
    b0, b1 = th.b0(), th.b1()
    ry = -p[2] / p[0]
    s = np.linalg.solve(np.array([[p[0], p[1]], [q[0], q[1]]]), -np.array([p[2], q[2]]))
    print('N_F=%d: b0 %.4f (protocol formula %.4f) b1 %.3f | beta_y/y = %.4f y2 + %.4f yt2 + %.4f g2 | c_y %.4f'
          % (NF, b0, 44 / 3 - 2 * NF / 3 - NF * (NF + 1) / 2, b1, p[0], p[1], p[2], cy))
    print('   closed form:', partB_analytic(NF), ' (p0 closed form %.4f)' % (5 * (NF + 1) / 4 + 0.5))

print('\n=== (3) smallest LS-type epsilon for SU(4) carrying the Part C S-sector (one 10 + N_S pairs) plus N_LS pairs ===')
for NS in (1, 2, 3):
    best = None
    for NLS in range(0, 40):
        b0 = Fr(44, 3) - 1 - Fr(2, 3) * (NS + NLS)
        if b0 < 0:
            eps = -Fr(11, 2) * b0 / Fr(44, 3)
            best = (NLS, b0, eps); break
    print('N_S=%d: first non-AF at N_LS=%d, b0=%s, eps=%s=%.4f (LS radius 0.117)' % (NS, best[0], best[1], best[2], float(best[2])))
print('Pure LS (N_F fundamental Dirac flavours of SU(4), no 10): eps = N_F/4 - 11/2 in steps of 1/4: smallest positive 0.25.')
