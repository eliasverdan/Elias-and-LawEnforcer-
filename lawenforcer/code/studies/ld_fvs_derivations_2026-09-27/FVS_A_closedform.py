"""FVS_A_closedform.py -- the scalar-sector mass matrix of our case in closed form, and the 'sealing' rule for the
special harmonics, checked against the explicit case-by-case reduction of FVS_A_scalar.reduce_case.

Our case: p = 4, D = 12, n = (5, 3), K = 0, units a = 1, rho = a/b:
  c5^2 = 8, c3^2 = 4 rho^2, lam5 = -k(k+4), lam3 = -l(l+2) rho^2, lt = lam5 + lam3.
Generic (k, l >= 2), Xb = (hb5, hb3, Bb5, Bb3 | thb), m2 Xb = Sb Xb with (from FVS_A_scalar S2, n -> (5,3)):
  Sb = [[ -lt - 8/5 lam5 + 16 ,  -4 rho^2               , -2/5 lam5 (lam5+5) , 0                              ],
        [ -48/5                ,  -lt - 4/3 lam3 + 28/5 rho^2, 0                , -2/(3 rho^2) lam3 (lam3+3 rho^2) ],
        [ 32/5                 ,  0                      , -lt + 8/5 lam5     , 0                              ],
        [ 0                    ,  8/3 rho^2              , 0                  , -lt + 4/3 lam3                 ]]
  plus thb with m2 = -lt (block-lower-triangular).
Special harmonics (the rule tested here): drop the Bb_i row/column of every sphere with k_i = 0 or k_i = 1
(b_i is absent for k_i = 0; for k_i = 1 it is pure gauge or fixed by the Maxwell constraint), keep thb iff both
k_i >= 1.  For k_i = 1 the matrix entries are those of the generic formula evaluated at lam_i = -n_i/R_i^2
(the conformal value).  Evaluated ONLY at the comparison points rho = 0.77 and at the (0,0) control rho = 1.3219063.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/studies/ld_fvs_derivations_2026-09-27"))
import numpy as np
import sympy as sp
import FVS_A_scalar as FA


def Sb_ours(k, l, rho):
    l5 = -k * (k + 4)
    l3 = -l * (l + 2) * rho ** 2
    lt = l5 + l3
    S = np.array([[-lt - 8 / 5 * l5 + 16, -4 * rho ** 2, -2 / 5 * l5 * (l5 + 5), 0.0],
                  [-48 / 5, -lt - 4 / 3 * l3 + 28 / 5 * rho ** 2, 0.0, -2 / (3 * rho ** 2) * l3 * (l3 + 3 * rho ** 2)],
                  [32 / 5, 0.0, -lt + 8 / 5 * l5, 0.0],
                  [0.0, 8 / 3 * rho ** 2, 0.0, -lt + 4 / 3 * l3]])
    keep = [0, 1] + ([2] if k >= 2 else []) + ([3] if l >= 2 else [])
    Sr = S[np.ix_(keep, keep)]
    ev = list(np.linalg.eigvals(Sr))
    if k >= 1 and l >= 1:
        ev.append(complex(-lt))
    return Sr, keep, np.array(sorted(ev, key=lambda z: (z.real, z.imag)))


def Sb_general_eigs(n1, n2, R2a, R2b, D, K, k, l):
    """generic barred matrix of FVS_A_scalar S2 (general n), sealed by the rule, eigenvalues."""
    ns, R2 = [n1, n2], [R2a, R2b]
    lam = [-k * (k + n1 - 1) / R2a, -l * (l + n2 - 1) / R2b]
    c2 = [2 * ((n - 1) / r - K) for n, r in zip(ns, R2)]
    lt = sum(lam)
    P = np.zeros((4, 4))
    for i in range(2):
        n = ns[i]
        for j in range(2):
            P[i, j] = (n * c2[i] - 2 * (n - 1) / R2[i] if i == j else 0) - n * (ns[j] - 1) / (D - 2) * c2[j]
        P[i, i] += -lt - 2 * (n - 1) / n * lam[i]
        P[i, 2 + i] = -4 / c2[i] * (n - 1) / n * lam[i] * (lam[i] + n / R2[i])
        P[2 + i, i] = c2[i] * (n - 1) / n
        P[2 + i, 2 + i] = -lt + 2 * (n - 1) / n * lam[i]
    keep = [0, 1] + ([2] if k >= 2 else []) + ([3] if l >= 2 else [])
    ev = list(np.linalg.eigvals(P[np.ix_(keep, keep)]))
    if k >= 1 and l >= 1:
        ev.append(complex(-lt - 2 * K))
    return np.array(sorted(ev, key=lambda z: (z.real, z.imag)))


def main():
    ok = True
    # (a) the sealing rule on OTHER systems only (not our S^5 x S^3 flux vacuum): general-n closed form vs reduction
    print('(a) sealing rule for special harmonics, tested on systems other than ours (general-n closed form, S2):')
    for (p, n1, n2, R2a, R2b, K) in [(5, 4, 3, 1.0, 0.7, 0.0), (4, 3, 6, 1.3, 0.8, -0.2), (6, 2, 5, 0.9, 1.1, 0.0)]:
        D = p + n1 + n2
        for (k, l) in [(1, 0), (0, 1), (1, 1), (1, 2), (2, 1), (1, 3), (0, 2), (2, 0), (3, 3)]:
            evc = Sb_general_eigs(n1, n2, R2a, R2b, D, K, k, l)
            sph = FA.with_lams(FA.sph_list([n1, n2], [sp.nsimplify(R2a), sp.nsimplify(R2b)], sp.nsimplify(K)), [k, l])
            X, S, info = FA.reduce_case(sph, sp.nsimplify(K), D, [k, l])
            ev2 = FA.eigs(S)
            good = len(evc) == len(ev2) and np.allclose(evc, ev2, atol=1e-8)
            ok &= good
            print('   p=%d n=(%d,%d) R^2=(%.2f,%.2f) K=%+.2f (k,l)=(%d,%d): %d modes  [%s]' % (p, n1, n2, R2a, R2b, K, k, l, len(ev2), 'PASS' if good else 'FAIL'))
    print('(b) our case at the comparison points only:')
    pts = [(1.3219063, (0, 0))] + [(0.77, kl) for kl in [(0, 0), (2, 0), (0, 2), (1, 1), (2, 3), (3, 1), (4, 4)]]
    for rho, (k, l) in pts:
        Sr, keep, ev = Sb_ours(k, l, rho)
        rr = sp.nsimplify(rho, rational=True)
        sph = FA.with_lams(FA.sph_list([5, 3], [sp.Integer(1), 1 / rr ** 2], 0), [k, l])
        X, S, info = FA.reduce_case(sph, 0, 12, [k, l])
        ev2 = FA.eigs(S)
        good = len(ev) == len(ev2) and np.allclose(ev, ev2, atol=1e-8)
        ok &= good
        names = ['hb5', 'hb3', 'Bb5', 'Bb3']
        print('rho=%.7f (k,l)=(%d,%d) closed-form block %s (+thb if k,l>=1):' % (rho, k, l, [names[i] for i in keep]))
        for r in Sr:
            print('     [' + ', '.join('%14.8f' % v for v in r) + ' ]')
        print('     closed form m2 = %s' % ['%.8f' % z.real + ('' if abs(z.imag) < 1e-12 else '%+.8fi' % z.imag) for z in ev])
        print('     case reduction = %s   [%s]' % (['%.8f' % z.real + ('' if abs(z.imag) < 1e-12 else '%+.8fi' % z.imag) for z in ev2], 'PASS' if good else 'FAIL'))
    print('\nclosed-form / sealing rule overall:', 'PASS' if ok else 'FAIL')


if __name__ == '__main__':
    main()
