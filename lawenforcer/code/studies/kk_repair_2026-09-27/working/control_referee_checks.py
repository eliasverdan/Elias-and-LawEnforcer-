# -*- coding: utf-8 -*-
"""Referee checks (independent) for control_report.txt (lens F3). Exploratory, not pre-registered."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import math, sys, itertools
import numpy as np
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
from scipy.integrate import quad
from scipy.linalg import null_space

MB = 2.435e18
a, b = 2.0817642254472726e-18, 1.5671203116181788e-18   # results/kkt_run.json T1 central
def hr(t): print('\n' + '=' * 100 + '\n' + t + '\n' + '=' * 100)

hr('1. Control numbers from scratch')
vol = (math.pi ** 3 * a ** 5) * (2 * math.pi ** 2 * b ** 3) / 2      # Vol S5(a) x Vol S3(b) / 2
M12 = (MB ** 2 / vol) ** 0.1
fac = ((4 * math.pi) ** 6 * math.gamma(6) / 309) ** 0.1
Ls = fac * M12
print('M12 = %.4e, M12 a = %.4f, M12 b = %.4f, Ls/M12 = %.4f, Ls a = %.3f, Ls b = %.3f' % (M12, M12*a, M12*b, fac, Ls*a, Ls*b))
print('conservative species scale M12/N_s^(1/10) = %.3f M12 -> Ls0 a = %.3f, Ls0 b = %.3f' % (309**-0.1, M12*a*309**-0.1, M12*b*309**-0.1))
g4sq, gLsq = 6 / (MB * a) ** 2, 4 / (MB * b) ** 2
print('g4 = %.4f, gL = %.4f, r = %.4f' % (g4sq ** .5, gLsq ** .5, g4sq / gLsq))
# tautology check: (M l_K)^2 V_P f = 2/g^2 is Mbar^2 = M^10 Vol substituted into 1/g^2 = f Mbar^2 l_K^2/2
lK4sq = a ** 2 / 6; VP = M12 ** 8 * vol
print('identity lhs/rhs (S5) = %.12f  [algebraic identity, not an independent test]' % ((M12 ** 2 * lK4sq * VP * 2) / (2 / g4sq)))

hr('2. Contracted-curvature control measures for N (per-component U vs invariants)')
Rsc = 20 / a ** 2 + 6 / b ** 2                   # internal Ricci scalar
Riem2 = 2 * 5 * 4 / a ** 4 + 2 * 3 * 2 / b ** 4  # Riem^2 of S5(a) x S3(b)
for lab, L in (('M12', M12), ('Ls', Ls)):
    Uper = 0.5 * ((L * a) ** -2 + (L * b) ** -2)
    print('%-4s: per-component U = %.3f ; Ricci scalar/L^2 = %.3f ; sqrt(Riem^2)/L^2 = %.3f ; WZW-calibrated 2/(L b)^2 = %.3f'
          % (lab, Uper, Rsc / L ** 2, math.sqrt(Riem2) / L ** 2, 2 / (L * b) ** 2))
# large-n spheres: Ricci scalar in Planck units at the proposer's M_D R values
for n, MDR in ((9, 1.110), (59, 2.0), (145, 3.0)):
    print('  S^%d at M_D R = %.2f: l_D^2 * Ricci scalar = n(n-1)/(M_D R)^2 = %.1f' % (n, MDR, n * (n - 1) / MDR ** 2))

hr('3. Sphere coefficient c analytically (canonical T: tr_vec T^2 = 1 for SO(n+1), n>=4)')
for n in (2, 3, 5, 9):
    # K = T x on unit S^n, <|Tx|^2> = tr(T^T T)/(n+1)
    trTT = 1.0 if n != 2 else 2.0      # SO(3) spin-1 canonical: tr T^2 = 2 (index of adjoint = 2)
    if n == 3: trTT = 1.0              # SU(2)_L on (2,2): tr_4 T^2 = 1
    c = trTT / (n + 1) / 2
    print('  S^%d: c = %.5f  (proposer formula 1/(2(n+1)) = %.5f)' % (n, c, 1 / (2 * (n + 1))) if n != 2 else
          '  S^2: c = %.5f (proposer 1/3; = 2/(3*2))' % c)
# CP3 independent MC (different seed, different T)
rng = np.random.default_rng(987)
z = rng.normal(size=(600000, 4)) + 1j * rng.normal(size=(600000, 4)); z /= np.linalg.norm(z, axis=1)[:, None]
T = np.zeros((4, 4), complex); T[0, 1] = T[1, 0] = 0.5            # off-diagonal generator, tr_4 T^2 = 1/2
Tz = z @ T.T
kk = np.sum(np.abs(Tz) ** 2, axis=1) - np.abs(np.sum(np.conj(z) * Tz, axis=1)) ** 2
print('  CP3 (FS, Ric = 8, R_E^2 = 5/8), off-diagonal T: c_MC = %.5f vs 0.08' % (np.mean(kk) / (2 * 5 / 8)))

hr('4. W_B on R^6 = Lambda^2 C^4 (real form), freeness, centraliser, spin lift')
w = np.exp(2j * math.pi / 3)
W4 = np.diag([w, w, w, 1])
pairs = list(itertools.combinations(range(4), 2))
W6c = np.diag([W4[i, i] * W4[j, j] for (i, j) in pairs])
print('  eigenvalues on Lambda^2 4:', np.round(np.diag(W6c), 3))
# real structure: 6 = {x in Lambda^2 C^4 : *xbar = x}; real rep = rotation by 120 deg in 3 planes (e_ij <-> e_kl)
# Build SO(6) image directly: W acts on the pair (e_ij, e_kl) with {ij,kl} complementary: phases w^2 on e_ij (colour pair), w on e_k4
# real 2-planes spanned by Re/Im of (e_ij + *) -> rotation angle arg(phase)
angles = []
for (i, j) in pairs:
    if 3 not in (i, j):
        angles.append(np.angle(W4[i, i] * W4[j, j]))
R6 = np.zeros((6, 6))
for k, th in enumerate(angles):
    R6[2*k:2*k+2, 2*k:2*k+2] = [[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]]
print('  SO(6) image: rotation angles (deg) =', np.round(np.degrees(angles), 3), '; fixed vectors on R^6:',
      null_space(R6 - np.eye(6)).shape[1], '(0 => free on S^5); R6^3 = 1:', np.allclose(np.linalg.matrix_power(R6, 3), np.eye(6)))
# centraliser dimension in so(6)
basis = []
for p in range(6):
    for q in range(p + 1, 6):
        X = np.zeros((6, 6)); X[p, q], X[q, p] = 1, -1; basis.append(X)
Mcomm = np.array([(R6 @ X - X @ R6).ravel() for X in basis]).T
print('  dim centraliser of W_B in so(6) = %d (u(3) = 9)' % null_space(Mcomm).shape[1])
# spin lift: kernel of SU(4)->SO(6) is {+-1}; order-3 lift is W4 (det 1, W4^3 = 1); -W4 has order 6
print('  lifts: W4^3 = 1:', np.allclose(np.linalg.matrix_power(W4, 3), np.eye(4)), '; (-W4)^3 = -1:',
      np.allclose(np.linalg.matrix_power(-W4, 3), -np.eye(4)))
for chi in (1, w, w ** 2):
    inv = [i for i in range(4) if abs(chi * W4[i, i] - 1) < 1e-9]
    print('  twist chi = %s: invariant components of the 4: %s' % (np.round(chi, 3), inv))
# W_B on (10,1,3) = Sym^2 4 (x triplet, trivial): which survive
sym = [W4[i, i] * W4[j, j] for i in range(4) for j in range(i, 4)]
print('  W_B on Sym^2 4: invariant components %d of 10 (colour singlet only)' % sum(abs(s - 1) < 1e-9 for s in sym))
# the Higgs (1,2,2) and (15,1,1): invariance
adj_inv = sum(abs(W4[i, i] * np.conj(W4[j, j]) - 1) < 1e-9 for i in range(4) for j in range(4)) - 1
print('  invariant part of 15 (adjoint): dim %d (= su(3)+u(1) = 9)' % adj_inv)

hr('5. Spin structures of the quotients (w2 of RP^n = C(n+1,2) a^2 mod 2)')
for n in (3, 5):
    print('  RP%d: w2 coefficient C(%d,2) = %d -> %s' % (n, n + 1, math.comb(n + 1, 2), 'spin' if math.comb(n + 1, 2) % 2 == 0 else 'NOT spin'))
print('  => RP5 x RP3 is not spin (needs spin^c); lens L(3;1,1,1): H^1(Z2) = H^2(Z2) = 0 -> spin, unique structure')

hr('6. Guenther bound and LR systole optimum, recomputed')
vS7 = math.pi ** 4 / 3
VK = lambda r: vS7 * quad(lambda t: (b * math.sin(t / b)) ** 7, 0, r)[0]
def sysmax(q):
    target = vol / q
    lo, hi = 0.0, math.pi * b
    if VK(hi) < target: return 2 * hi
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if VK(m) < target else (lo, m)
    return 2 * lo
best = max(((min((MB**2*q/vol)**.1*b, (MB**2*q/vol)**.1*min(sysmax(q), math.pi*math.hypot(a, b))), q)
            for q in np.logspace(0, 8, 321)))
print('  Guenther optimum min(M12 b, M12 sys_max) = %.3f at |G|/2 = %.3g' % best)
def syscyc(k):
    d = []
    for j in range(k):
        for e in (0, 1):
            if j == 0 and e == 0: continue
            t5 = (2 * math.pi * j / k + e * math.pi) % (2 * math.pi); t5 = min(t5, 2 * math.pi - t5)
            t3 = math.pi * e
            d.append(math.hypot(a * t5, b * t3))
    return min(d)
res = max(((min((MB**2*k/vol)**.1*b, (MB**2*k/vol)**.1*syscyc(k)), k) for k in range(1, 60)))
print('  LR Hopf Z_k optimum min(M12 b, M12 sys) = %.3f at k = %d' % res)
k = 3; Mq = (MB ** 2 * 3 / vol) ** 0.1
print('  N_3: M12 a = %.3f, M12 b = %.3f, sys = %.3f b, U(Ls) = %.3f' % (Mq*a, Mq*b, syscyc(3)/b, 0.5*((fac*Mq*a)**-2+(fac*Mq*b)**-2)))

hr('7. Uncertainty budget for the robust-content claims')
U = 0.5 * ((Ls * a) ** -2 + (Ls * b) ** -2); NU = 0.09
tot = math.hypot(U, NU)
for lab, pred, data in (('equal radii', 1.5, 0.8513), ('Einstein', 0.75, 0.8582)):
    dev = abs(data / pred - 1); dev2 = abs(pred / data - 1)
    print('  %-12s dev (vs pred) %.3f, (vs data) %.3f ; / U = %.2f ; / sqrt(U^2+NU^2) = %.2f ; / (WZW-calibrated 2/(Ls b)^2 = %.3f) = %.2f'
          % (lab, dev, dev2, dev / U, dev / tot, 2 / (Ls * b) ** 2, dev / (2 / (Ls * b) ** 2)))
print('  loop/tree at Ls: |P4|/K4 = %.2f, |PL|/KL = %.2f (kkt T3)' % (5.7457 / (MB*a)**2*6, 4.5577 / (MB*b)**2*4))

hr('8. String reading arithmetic')
gL = gLsq ** .5
print('  1/sqrt(alpha\') at level 1 = gL Mbar/2 = %.4e ; 1/b = %.4e ; Kaplunovsky-type M_string ~ 5.27e17 gL = %.3e'
      % (gL * MB / 2, 1 / b, 5.27e17 * gL))
print('  data k4/kL = (a/b)^2/1.5 = %.4f' % ((a / b) ** 2 / 1.5))
aLinv = 4 * math.pi / gLsq
print('  alpha_L^-1 = %.2f; Delta alpha_4^-1 to r=1: %.2f (r=0.8513) / %.2f (r=0.8582); to r=3/4: %.2f / %.2f'
      % (aLinv, aLinv*(1/0.8513-1), aLinv*(1/0.8582-1), aLinv*(1/0.8513-4/3), aLinv*(1/0.8582-4/3)))
C2 = {'4': 15/8, '10': 4.5, '15': 4.0, '2': 0.75, '3': 2.0}
ok = []
for k4 in range(1, 9):
    for kL in range(1, 9):
        c = 15*k4/(k4+4) + 2*3*kL/(kL+2)
        if k4 >= 2 and kL >= 2:
            h = C2['10']/(k4+4) + C2['3']/(kL+2)
            if h <= 1 and c <= 22: ok.append((k4 + kL, k4, kL, round(h, 3), round(c, 2), round(kL/k4, 3)))
ok.sort(); print('  minimal admissible (k4,kL) with h(10,1,3)<=1, c<=22:', [(t[1], t[2], t[3], t[5]) for t in ok[:8]])
print('  r of the minimal admissible levels vs data 0.851:', sorted(set(t[5] for t in ok[:6])))
