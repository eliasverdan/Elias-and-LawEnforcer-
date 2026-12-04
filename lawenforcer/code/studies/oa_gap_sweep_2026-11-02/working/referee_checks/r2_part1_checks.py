"""Referee check for OA gap sweep Part 1 (R2 b, c, d). Independent of gap1_lp.py: SU(4) weights from Gelfand-Tsetlin
patterns (not tableaux), SU(3) Dynkin indices from the Casimir after U(4) -> U(3) x U(1) branching, own LP code.
Run: python -B r2_part1_checks.py > r2_part1_checks_output.txt
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import itertools
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog


# ------------------------------------------------------------------ representation theory
def dyn_to_part(a):
    a1, a2, a3 = a
    return (a1 + a2 + a3, a2 + a3, a3, 0)


def interlace(top):
    """all rows r of length len(top)-1 with top[i] >= r[i] >= top[i+1]"""
    ranges = [range(top[i + 1], top[i] + 1) for i in range(len(top) - 1)]
    return [tuple(r) for r in itertools.product(*ranges)]


def gt_weights(a):
    """weights (box counts c1..c4) of the U(4) irrep with Dynkin label a, from Gelfand-Tsetlin patterns"""
    lam = dyn_to_part(a)
    out = []
    for mu in interlace(lam):
        for nu in interlace(mu):
            for rho in interlace(nu):
                c1 = rho[0]
                c2 = sum(nu) - sum(rho)
                c3 = sum(mu) - sum(nu)
                c4 = sum(lam) - sum(mu)
                out.append((c1, c2, c3, c4))
    return out


def weyl_dim_su4(a):
    a1, a2, a3 = a
    return (a1 + 1) * (a2 + 1) * (a3 + 1) * (a1 + a2 + 2) * (a2 + a3 + 2) * (a1 + a2 + a3 + 3) // 12


AINV4 = [[Fr(3, 4), Fr(1, 2), Fr(1, 4)], [Fr(1, 2), Fr(1), Fr(1, 2)], [Fr(1, 4), Fr(1, 2), Fr(3, 4)]]


def casimir_index_su4(a):
    """Dynkin index T(R) = dim C2 / dim G with T(4) = 1/2; (L, L + 2 rho) in the (alpha, alpha) = 2 metric."""
    ll = sum(a[i] * AINV4[i][j] * a[j] for i in range(3) for j in range(3))
    l2r = 2 * sum(a[i] * AINV4[i][j] for i in range(3) for j in range(3))
    return Fr(weyl_dim_su4(a)) * (ll + l2r) / 2 / 15


def su3_index(p, q):
    dim = (p + 1) * (q + 1) * (p + q + 2) // 2
    c2 = Fr(p * p + q * q + p * q + 3 * p + 3 * q, 3)
    return Fr(dim) * c2 / 8, dim


def i3_by_branching(a):
    """I_3 = sum over U(3) pieces mu of T_SU(3)(mu) N0(mu); in B-I-I = diag(w, w, w, 1) a weight is twisted iff
    c1 + c2 + c3 = |mu| != 0 mod 3; N0 = 1 twisted, 2 untwisted (I4-04's rule)."""
    lam = dyn_to_part(a)
    tot, untw, dimsum = Fr(0), Fr(0), 0
    for mu in interlace(lam):
        t, d = su3_index(mu[0] - mu[1], mu[1] - mu[2])
        dimsum += d
        tot += t
        if sum(mu) % 3 == 0:
            untw += t
    return tot, untw, tot + untw, dimsum


def i3_by_weights(a):
    i3 = Fr(0)
    for c in gt_weights(a):
        tw = (c[0] + c[1] + c[2]) % 3 != 0
        i3 += Fr(c[0] - c[1], 2) ** 2 * (1 if tw else 2)
    return i3


# ------------------------------------------------------------------ sectors and twists (own code)
E4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}
SECT = [(g, eL, eR) for g in 'ABCD' for eL in (0, 1) for eR in (0, 1)]
BII = ('B', 0, 0)
_WC = {}


def wts(a):
    if a not in _WC:
        _WC[a] = gt_weights(a)
    return _WC[a]


def twist(a, tl, tr, s):
    """number of weight components of (a; 2jL = tl, 2jR = tr) whose holonomy phase in sector s is not 1.
    SU(2) holonomy w = diag(om, om^2): the component with 2m has phase om^(2m) (2m = t - 2k)."""
    g, eL, eR = s
    e = E4[g]
    n = 0
    for c in wts(a):
        ph = sum(x * y for x, y in zip(e, c))
        for kl in range(tl + 1):
            for kr in range(tr + 1):
                if (ph + (tl - 2 * kl) * eL + (tr - 2 * kr) * eR) % 3:
                    n += 1
    return n


def rank_XR(s):
    """rank of the X_R = (4,1,2)-type arena allowed in sector s (NGE's convention): pairs (colour I, r) with
    e_I + f_r = 0 mod 3, f = (1, 2) if the SU(2)_R holonomy is w."""
    g, eL, eR = s
    e = E4[g]
    f = (1, 2) if eR else (0, 0)
    ok = {(I, r) for I in range(4) for r in range(2) if (e[I] + f[r]) % 3 == 0}
    if not ok:
        return 0
    if any((I1, r) in ok and (I2, 1 - r) in ok for I1 in range(4) for I2 in range(4) if I1 != I2 for r in range(2)):
        return 2
    return 1


# ------------------------------------------------------------------ flat LP, own implementation
DV, DS, DF0 = 0.02482746, 0.01299472, -0.002711403687
KS_C = 2 * DS / DV           # complex scalar, per weight component
KS_R = DS / DV               # real scalar, per weight component
KF1 = 8 * abs(DF0) / DV      # one massless 7D Dirac multiplet, per twisted complex component (I4-04: 8 Delta_F(0))
F = {'1': (0, 0, 0), '4': (1, 0, 0), '4b': (0, 0, 1), '6': (0, 1, 0), '10': (2, 0, 0), '15': (1, 0, 1),
     '36': (2, 0, 1), '36b': (1, 0, 2), '56': (5, 0, 0), '84': (3, 1, 0)}
CONE = [('15', 0, 0, 'V'), ('1', 2, 0, 'V'), ('1', 0, 2, 'V'), ('4b', 0, 1, 'S'), ('4', 1, 0, 'S')]
PHI = [('1', 1, 1, 'S')]
F16 = [('4', 1, 0, 'F'), ('4b', 0, 1, 'F')]
P1522 = [('15', 1, 1, 'S')]
BASES = {'b1 cone': CONE, 'b2 +(1,2,2)': CONE + PHI, 'b3 +(1,2,2)+16': CONE + PHI + F16,
         'b4 +(1,2,2)+(15,2,2)+16': CONE + PHI + P1522 + F16}


def lp_stage2(content, ratio=4.0, s_or=1, scal_bound=None, ferm_cap=None, mcap=1.0):
    """maximise m s.t. E(s) - E(B-I-I) >= m for the 15 other sectors; E = -D tree(rank) + s_or sum c_f t_f.
    Vectors fixed at c = 1; scalars c in [0, bound_f]; fermions c in [-cap_f, 0]; D >= 0."""
    tree = {0: 0.0, 1: 1.0, 2: ratio}
    var = [i for i, f in enumerate(content) if f[3] != 'V']
    fix = [i for i, f in enumerate(content) if f[3] == 'V']
    tB = [twist(F[f[0]], f[1], f[2], BII) for f in content]
    A, b = [], []
    for s in SECT:
        if s == BII:
            continue
        dt = [twist(F[f[0]], f[1], f[2], s) - tB[i] for i, f in enumerate(content)]
        row = [-s_or * dt[i] for i in var] + [tree[rank_XR(s)] - tree[rank_XR(BII)], 1.0]
        A.append(row)
        b.append(s_or * sum(dt[i] for i in fix))
    bounds = []
    for i in var:
        f = content[i]
        if f[3] == 'S':
            ub = KS_C if scal_bound is None else scal_bound.get(i, KS_C)
            bounds.append((0.0, ub))
        else:
            cap = None if ferm_cap is None else ferm_cap.get(i)
            bounds.append((None if cap is None else -cap, 0.0))
    bounds += [(0.0, None), (None, mcap)]
    c = np.zeros(len(var) + 2)
    c[-1] = -1.0
    r = linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=bounds, method='highs')
    if r.status != 0:
        return None, None
    coef = {('%s,%d,%d%s' % (content[i][0], content[i][1] + 1, content[i][2] + 1, content[i][3])): r.x[k]
            for k, i in enumerate(var) if abs(r.x[k]) > 1e-9}
    return r.x[-1], {'D': r.x[len(var)], 'coef': coef}


def main():
    print('R2(b): b_3 by U(4) -> U(3) x U(1) branching with SU(3) Dynkin indices (Casimir), and by GT weights')
    print('  irrep   Dynkin    dim(Weyl) dim(GT) T_SU4(Casimir) sum T_SU3   T_untw   I_3(branch) I_3(GT)  b3(1,2) b3(2,1)')
    rows = {}
    for name, a in (('36', (2, 0, 1)), ('36b', (1, 0, 2)), ('84', (3, 1, 0)), ('84b', (0, 1, 3)), ('56', (5, 0, 0)),
                    ('56b', (0, 0, 5)), ('84(2,0,2)', (2, 0, 2))):
        tot, untw, i3, dsum = i3_by_branching(a)
        i3w = i3_by_weights(a)
        b12 = Fr(4, 3) * i3 * 1 * 2
        rows[name] = (i3, b12)
        print('  %-9s %-9s %6d %8d   %8s       %8s   %6s   %8s   %8s  %7.3f %7.3f'
              % (name, a, weyl_dim_su4(a), len(gt_weights(a)), casimir_index_su4(a), tot, untw, i3, i3w,
                 float(b12), float(b12)))
        assert dsum == weyl_dim_su4(a) == len(gt_weights(a)) and tot == casimir_index_su4(a) and i3 == i3w
    print('  decisive: b_3(56,1,2) = %s = %.3f > 128: %s ; b_3(56b,1,2) = %.3f' % (rows['56'][1], float(rows['56'][1]),
          float(rows['56'][1]) > 128, float(rows['56b'][1])))
    print('  smallest K-types have (2jL+1)(2jR+1) = 2 (2jL + 2jR odd excludes (1,1)); every other K-type has b_3 >= 2x')
    print('  SU(2)_R control (I4-04 K1): I_R(36,3,4) = %s, I_R(36,4,3) = %s'
          % (sum(Fr(1 if (c[0] + c[1] + c[2]) % 3 else 2) for c in wts((2, 0, 1))) * 5 * 3,
             sum(Fr(1 if (c[0] + c[1] + c[2]) % 3 else 2) for c in wts((2, 0, 1))) * 2 * 4))

    print()
    print('Twist controls (own GT weights): B-I-I counts and the maximum over the other 15 sectors')
    for name, a, tl, tr in (('(36,1,2)', (2, 0, 1), 0, 1), ('(36,2,1)', (2, 0, 1), 1, 0), ('(56,1,2)', (5, 0, 0), 0, 1),
                            ('(84,1,2)', (3, 1, 0), 0, 1)):
        tb = twist(a, tl, tr, BII)
        oth = max((twist(a, tl, tr, s), s) for s in SECT if s != BII)
        print('  %-9s B-I-I %3d ; max other %3d at %s' % (name, tb, oth[0], oth[1]))
    for name, a in (('36', (2, 0, 1)), ('56', (5, 0, 0)), ('84', (3, 1, 0))):
        print('  4t(B-I-I) - 3t(D-I-I) for the %s: %d' % (name, 4 * twist(a, 0, 0, BII) - 3 * twist(a, 0, 0, ('D', 0, 0))))
    print('  arena ranks A-I-I, B-I-I, D-I-I:', rank_XR(('A', 0, 0)), rank_XR(BII), rank_XR(('D', 0, 0)))

    print()
    print('B-unique 56 K-types (I3-02 mechanism; ITER_03 l.164-165 larger range): B-I-I the strict unique twist maximum?')
    for tl, tr in ((1, 2), (2, 1), (2, 3), (3, 2), (1, 4), (4, 1), (3, 4), (4, 3), (2, 5), (5, 2)):
        tb = twist((5, 0, 0), tl, tr, BII)
        oth = max((twist((5, 0, 0), tl, tr, s), s) for s in SECT if s != BII)
        b3 = Fr(4, 3) * rows['56'][0] * (tl + 1) * (tr + 1)
        print('  (56,%d,%d): B-I-I %4d, max other %4d at %s -> %s ; b_3 = %.1f'
              % (tl + 1, tr + 1, tb, oth[0], oth[1], 'B-UNIQUE' if tb > oth[0] else 'not B-unique', float(b3)))

    print()
    print('R2(d): flat LP stage 2 at V2/V1 = 4, own implementation; coefficients in units of Delta_V')
    print('  KS (complex scalar) = %.6f ; KS (real scalar) = %.6f ; one massless Dirac multiplet = %.6f'
          % (KS_C, KS_R, KF1))
    for name, base in BASES.items():
        m1, _ = lp_stage2(base, s_or=1)
        m2, _ = lp_stage2(base, s_or=-1)
        print('  %-26s no new fermion: standard %+.6f flipped %+.6f' % (name, m1, m2))
    NEW = [(r, tl, tr, 'F') for r in ('36', '36b', '56', '84') for (tl, tr) in ((0, 1), (1, 0), (1, 2), (2, 1))]
    print()
    print('  variants (standard orientation): A as frozen (fermions unbounded, scalars <= 2 Delta_S);')
    print('  B base 16 capped at one massless multiplet per field (|c| <= %.4f), new fermion unbounded;' % KF1)
    print('  C as B, and the (15,2,2) treated as a real field (c <= Delta_S/Delta_V = %.4f);' % KS_R)
    print('  D as C, new fermion also capped at one massless multiplet (|c| <= %.4f).' % KF1)
    for name, base in BASES.items():
        for f in NEW:
            cont = base + [f]
            idx16 = [i for i, g in enumerate(cont) if g[3] == 'F' and g is not f]
            i15 = [i for i, g in enumerate(cont) if g[:3] == ('15', 1, 1)]
            mA, wA = lp_stage2(cont)
            mB, wB = lp_stage2(cont, ferm_cap={i: KF1 for i in idx16})
            mC, wC = lp_stage2(cont, ferm_cap={i: KF1 for i in idx16}, scal_bound={i: KS_R for i in i15})
            capD = {i: KF1 for i in idx16}
            capD[len(cont) - 1] = KF1
            mD, wD = lp_stage2(cont, ferm_cap=capD, scal_bound={i: KS_R for i in i15})
            if max(x for x in (mA, mB, mC, mD) if x is not None) > 1e-7:
                print('  %-26s (%s,%d,%d): A %+.6f  B %+.6f  C %+.6f  D %+.6f'
                      % (name, f[0], f[1] + 1, f[2] + 1, mA, mB, mC, mD))
                if mA > 1e-7 and (mB is None or mB <= 1e-7):
                    print('      A witness:', {k: round(v, 4) for k, v in wA['coef'].items()}, 'D = %.3f' % wA['D'])
    print()
    print('  B-unique K-types alone (I3-02), cone base only, standard orientation, new fermion capped at n multiplets:')
    for lab, a, tl, tr in (('36', '36', 2, 3), ('36', '36', 3, 2), ('84', '84', 3, 2)):
        for n in (1, 2, 5):
            m, w = lp_stage2(BASES['b1 cone'] + [(a, tl, tr, 'F')], ferm_cap={len(CONE): n * KF1})
            print('    (%s,%d,%d) n = %d: margin %s' % (lab, tl + 1, tr + 1, n, 'infeasible' if m is None else '%+.4f' % m))


if __name__ == '__main__':
    main()
