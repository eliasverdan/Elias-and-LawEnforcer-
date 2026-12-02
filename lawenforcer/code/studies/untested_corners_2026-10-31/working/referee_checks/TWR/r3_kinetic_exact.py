"""r3_kinetic_exact.py -- referee check of the TWR kinetic signs by a DIFFERENT method: the exact second variation of
Tr f((D0 + eps V)^2) in momentum space (double-operator-integral formula), with no heat-kernel expansion, for a plane wave
V(x) = 2 v cos(q.x) on a one-dimensional finite space (gamma_F = +1).  D0 = -i gamma.d (free, massless).
  S2(q) = int d^4p/(2pi)^4 { (1/2) g(|p+q|^2, p^2) tr(M+ M+^dag) + (1/2) g(|p-q|^2, p^2) tr(M- M-^dag) + 2 f'(p^2) tr v^2 },
  g(a, b) = (f'(a) - f'(b))/(a - b), M+- = slash(p +- q) v + v slash(p).
Fields (v Hermitian): P: v = gamma5 (inherited Majorana direction, gamma5 (x) P_F); S: v = 1 (twist scalar, spin scalar);
T: v = -i gamma^1 T_F with T_F = i (ordinary gauge field, anti-Hermitian T_F, transverse: q along gamma^4);
X: v = -i gamma^1 Gamma X_F with Gamma = gamma5 gamma_F = gamma5, X_F = 1 (the Gamma-odd twisted vector, Hermitian X_F).
Normalisation: a4 predicts S2(q) - S2(0) = (f(0)/16 pi^2) K 2 q^2 N_F with N_F = tr_F(phi_F^2) (P, S, X) or -tr_F(T_F^2) (T);
the report's a4 values are K = +2 (P), -2 (S), +4/3 (T), -4/3 (X).  Printed: R(q) = 16 pi^2 (S2(q) - S2(0)) / (2 q^2), and
the q -> 0 limit from a fit, plus S2(0) (the constant-field curvature) and the sign of S2(q) up to q = 4 (Euclidean zeros).
Run: python r3_kinetic_exact.py > r3_kinetic_exact_output.txt
"""
import numpy as np
from r_common import GAM, G5, I4, FCUT, FCUTp, FCUTpp

# exp-sinh radial nodes on (0, inf)
hstep, T = 0.04, 4.2
tt = np.arange(-T, T + 1e-12, hstep)
rN = np.exp(0.5 * np.pi * np.sinh(tt))
rW = hstep * 0.5 * np.pi * np.cosh(tt) * rN
keep = (rN > 1e-8) & (rN < 60)
rN, rW = rN[keep], rW[keep]
# theta in [0, pi] (angle to q = e_4), weight sin^2 theta; chi via cos chi in [-1, 1] (angle to e_1 in the 3-plane)
thN, thW = np.polynomial.legendre.leggauss(72)
thN = 0.5 * np.pi * (thN + 1); thW = 0.5 * np.pi * thW
cN, cW = np.polynomial.legendre.leggauss(6)


def build_p():
    R, TH, C = np.meshgrid(rN, thN, cN, indexing='ij')
    WR, WT, WC = np.meshgrid(rW, thW, cW, indexing='ij')
    s = np.sin(TH)
    p4 = R * np.cos(TH)
    p1 = R * s * C
    pperp = R * s * np.sqrt(np.clip(1 - C ** 2, 0, None))      # in the (2,3) plane; put it along e_2 (phi-symmetric)
    w = WR * R ** 3 * WT * s ** 2 * WC * 2 * np.pi / (2 * np.pi) ** 4
    P = np.stack([p1, pperp, np.zeros_like(p1), p4], axis=-1).reshape(-1, 4)
    return P, w.reshape(-1)


PP, WW = build_p()
GAMs = np.array(GAM)


def slash_arr(P):
    return np.einsum('nm,mab->nab', P, GAMs)


def gdd(a, b, name):
    fp, fpp = FCUTp[name], FCUTpp[name]
    d = a - b
    small = np.abs(d) < 1e-7 * (1 + b)
    out = np.empty_like(a)
    out[~small] = (fp(a[~small]) - fp(b[~small])) / d[~small]
    out[small] = fpp(0.5 * (a[small] + b[small]))
    return out


def S2(v, q, name):
    qv = np.array([0, 0, 0, q])
    p2 = np.sum(PP ** 2, axis=1)
    sp = slash_arr(PP)
    tot = 2 * FCUTp[name](p2) * np.real(np.trace(v @ v))
    for sgn in (+1, -1):
        Pq = PP + sgn * qv
        Mx = slash_arr(Pq) @ v + v @ sp
        tr = np.real(np.einsum('nab,nab->n', Mx, Mx.conj()))
        tot = tot + 0.5 * gdd(np.sum(Pq ** 2, axis=1), p2, name) * tr
    return float(np.sum(WW * tot))


fields = {
    'P (gamma5, inherited Majorana)': (G5, 2.0),
    'S (spin scalar, twist field)': (I4.copy(), -2.0),
    'T (ordinary gauge field, T_F = i)': (-1j * GAM[0] * 1j, 4.0 / 3.0),
    'X (Gamma-odd twisted vector, X_F = 1)': (-1j * GAM[0] @ G5, -4.0 / 3.0),
}
for lab, (v, _) in fields.items():
    assert np.allclose(v, v.conj().T), lab

out = {}
for name in ('exp', 'pow3'):
    print(f'=== cutoff {name}   (f(0) = 1; int_0^inf f = {1.0 if name == "exp" else 0.5})')
    for lab, (v, Kpred) in fields.items():
        s0 = S2(v, 0.0, name)
        qs = np.array([0.05, 0.1, 0.15, 0.2])
        Rq = np.array([16 * np.pi ** 2 * (S2(v, q, name) - s0) / (2 * q * q) for q in qs])
        A = np.vstack([np.ones_like(qs), qs ** 2, qs ** 4]).T
        coef = np.linalg.lstsq(A, Rq, rcond=None)[0]
        big = [(q, S2(v, q, name)) for q in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0)]
        sign_change = [q for (q, s) in big if np.sign(s) != np.sign(big[0][1])]
        print(f'  {lab:40s}: 16pi^2 S2(0)/2 = {16 * np.pi ** 2 * s0 / 2:+.6f}; R(q) at q = {list(qs)}: '
              f'{np.round(Rq, 5)}; q->0 fit K = {coef[0]:+.5f} (a4 value {Kpred:+.5f}); '
              f'S2(q) at q = 0.5..4: {[f"{s:+.3e}" for _, s in big]}')
        out[(name, lab)] = (s0, coef[0])
print()
for name in ('exp', 'pow3'):
    kP, kS = out[(name, 'P (gamma5, inherited Majorana)')][1], out[(name, 'S (spin scalar, twist field)')][1]
    kT, kX = out[(name, 'T (ordinary gauge field, T_F = i)')][1], out[(name, 'X (Gamma-odd twisted vector, X_F = 1)')][1]
    mS, mP = out[(name, 'S (spin scalar, twist field)')][0], out[(name, 'P (gamma5, inherited Majorana)')][0]
    print(f'[{name}] exact ratios: K_S/K_P = {kS / kP:+.5f} (report -1); K_X/K_T = {kX / kT:+.5f} (report -1); '
          f'curvature ratio S2_S(0)/S2_P(0) = {mS / mP:+.5f} (tr E = 3 tr S^2 - tr P^2 predicts -3)')
