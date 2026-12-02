"""Referee CB, tasks 3(d), 3(e): which operators K = K_0 + C (C of order zero) annihilate L_xi g.

K_0 h = d/d eps G[g + eps h] (computed directly, exact). C h = sum of
  a1 R_{m a n b} h^{ab}     a2 R_(m^a h_n)a     a3 R h_mn     a4 g_mn R^{ab} h_ab
  a5 R_mn tr h              a6 R g_mn tr h      a7 (*R)_{m a n b} h^{ab} symmetrised (n = 4, parity odd,
                                                 Levi-Civita symbol without the factor sqrt|g|)
  m1 h_mn                   m2 g_mn tr h
The equations K(L_xi g)(p) = 0 for several generic polynomial xi are solved exactly for (a1..a7, m1, m2).

Checks:
 (1) K_0(L_xi g)(p) depends only on the 1-jet of xi at p (the 2-jet and 3-jet cancel).
 (2) so(1,n-1)-commutant among symmetric tensors is the line of g (n = 3, 4, 5).
 (3) the solution set on Einstein and non-Einstein backgrounds; the predicted relations are
       a1 W = 0, a7 *W = 0,
       -a1 kappa/(n-1) + a2 kappa + n a3 kappa + m1 = (n-2) kappa / 2,
        a1 kappa/(n-1) + (a4 + a5) kappa + n a6 kappa + m2 = 0 .
 (4) on Schwarzschild, K_0 + a1 Riem fails on L_xi g; on de Sitter, Riem h = kappa/(n-1) (g tr h - h).
 (5) de Sitter in n = 3, 4, 5: (K_0 + lam)(L_xi g) = 0 iff lam = (n-2) kappa / 2.
Run: py -3.11 cb_invariance.py
"""
import sys, itertools
import sympy as sp
from sympy.combinatorics.permutations import Permutation
from cb_lib import lie_metric, jets, lin_einstein, background, weyl_down, riem_act, J
from cb_backgrounds import bg_conformal, bg_generic, bg_sds, bg_ds, xi_generic, eta

R = sp.Rational
a1, a2, a3, a4, a5, a6, a7, m1, m2 = COEF = sp.symbols('a1 a2 a3 a4 a5 a6 a7 m1 m2')
PASS = []


def check(label, cond):
    PASS.append(bool(cond))
    print(f'   [{"ok" if cond else "FAIL"}] {label}')


def dual_riem(Rd, ginv, n):
    """(*R)_{m a n b} = 1/2 eps_{m a r s} g^{r p} g^{s q} R_{p q n b}, eps the Levi-Civita symbol."""
    assert n == 4
    rg = range(4)
    eps = {}
    for p in itertools.permutations(rg):
        eps[p] = Permutation(list(p)).signature()
    Ru = [[[[sum(ginv[r, p] * ginv[s, q] * Rd[p][q][c][d] for p in rg for q in rg) for d in rg] for c in rg]
           for s in rg] for r in rg]
    out = [[[[R(1, 2) * sum(eps.get((m_, a, r, s), 0) * Ru[r][s][c][d] for r in rg for s in rg)
              for d in rg] for c in rg] for a in rg] for m_ in rg]
    return out


def terms(bg, h, n):
    g, gi, Ric, Rs, Rd = bg['g'], bg['ginv'], bg['Ric'], bg['Rs'], bg['Rdown']
    trh = (gi * h).trace()
    Ricup = gi * Ric            # R^a_b
    T = {}
    T[a1] = riem_act(Rd, gi, h, n)
    RH = h * Ricup              # h_{m a} R^a_n
    T[a2] = (RH + RH.T) / 2
    T[a3] = Rs * h
    T[a4] = g * (gi * Ric * gi * h).trace()
    T[a5] = Ric * trh
    T[a6] = Rs * g * trh
    if n == 4:
        D = riem_act(dual_riem(Rd, gi, n), gi, h, n)
        T[a7] = (D + D.T) / 2
    else:
        T[a7] = sp.zeros(n, n)
    T[m1] = h
    T[m2] = g * trh
    return T


def solve_background(name, X, g, pt, n, seeds=(0, 1, 2, 3)):
    print(f'-- {name} (n = {n})')
    jg = jets(g, X, pt, 2)
    bg = background(jg, n)
    eqs = []
    for s in seeds:
        xi = xi_generic(X, s)
        h = lie_metric(g, xi, X)
        jh = jets(h, X, pt, 2)
        K0h, _ = lin_einstein(jg, jh, n)
        T = terms(bg, J(jh), n)
        tot = K0h
        for c in COEF:
            tot = tot + c * T[c]
        eqs += [tot[a, b] for a in range(n) for b in range(a, n)]
    sol = sp.linsolve(eqs, list(COEF))
    return bg, sol


def main():
    print('Referee CB: invariance of K = K_0 + C under h -> h + L_xi g')

    # (1) dependence on the 1-jet only
    print('(1) K_0(L_xi g)(p) depends only on the 1-jet of xi at p')
    for name, (X, g, pt) in (('generic polynomial metric', bg_generic(4)),
                             ('Schwarzschild-de Sitter', bg_sds(R(1, 3), R(1, 5)))):
        n = 4
        jg = jets(g, X, pt, 2)
        xi = xi_generic(X, 0)
        d = [X[i] - pt[X[i]] for i in range(n)]
        bump = sp.Matrix(n, 1, [R(3 + a, 2) * d[a] * d[(a + 1) % n] - R(5, 3 + a) * d[(a + 2) % n] ** 2
                               + R(7, 2 + a) * d[0] * d[1] * d[2] + R(a + 1, 3) * d[(a + 3) % n] ** 3
                               for a in range(n)])
        K = []
        for v in (xi, xi + bump):
            h = lie_metric(g, v, X)
            K.append(lin_einstein(jg, jets(h, X, pt, 2), n)[0])
        jh0 = jets(lie_metric(g, xi, X), X, pt, 2)
        jh1 = jets(lie_metric(g, xi + bump, X), X, pt, 2)
        differs = any(J(jh0, i, j) != J(jh1, i, j) for i in range(n) for j in range(n))
        check(f'{name}: same 1-jet, different 2- and 3-jets of xi (2-jet of L_xi g differs: {differs}); '
              f'K_0(L_xi g)(p) equal', (K[0] - K[1]) == sp.zeros(n, n) and differs)

    # (2) commutant
    print('(2) symmetric S with S_{a n} w_m^a + S_{m a} w_n^a = 0 for all antisymmetric w is a multiple of g')
    for n in (3, 4, 5):
        e = eta(n)
        S = sp.Matrix(n, n, lambda i, j: sp.Symbol(f's{min(i, j)}{max(i, j)}'))
        eqs = []
        for i in range(n):
            for j in range(i + 1, n):
                wl = sp.zeros(n, n); wl[i, j] = 1; wl[j, i] = -1      # w_{m b}
                wm = wl * e                                           # w_m^a = w_{m b} eta^{b a}
                E = wm * S + (wm * S).T
                eqs += list(E)
        sol = sp.solve(eqs, list(set(S)), dict=True)[0]
        Ssol = S.subs(sol)
        free = Ssol.free_symbols
        prop = len(free) == 1 and sp.simplify(Ssol - Ssol[0, 0] / e[0, 0] * e) == sp.zeros(n, n)
        check(f'n = {n}, Lorentzian: solution space is the line of eta', prop)

    # (3) the solution sets
    print('(3) solution sets for (a1..a7, m1, m2)')
    n = 4
    kap = sp.Symbol('kappa')

    def predicted(kv, weyl):
        rel = [(-a1 * R(1, n - 1) + a2 + n * a3) * kv + m1 - R(n - 2, 2) * kv,
               (a1 * R(1, n - 1) + a4 + a5 + n * a6) * kv + m2]
        if weyl:
            rel += [a1, a7]
        return sp.linsolve(rel, list(COEF))

    for name, bgdef, kv, weyl in (
            ('Schwarzschild m=1/3 (kappa = 0, Weyl nonzero)', bg_sds(R(1, 3), 0), 0, True),
            ('Schwarzschild-de Sitter m=1/3, Lam=1/5 (kappa = 1/5, Weyl nonzero)', bg_sds(R(1, 3), R(1, 5)), R(1, 5), True),
            ('Schwarzschild-anti-de Sitter m=1/3, Lam=-1/4 (kappa = -1/4, Weyl nonzero)', bg_sds(R(1, 3), R(-1, 4)), R(-1, 4), True),
            ('de Sitter eta/t^2 (kappa = 3, Weyl zero)', bg_ds(4, 1), 3, False),
            ('anti-de Sitter eta/z^2 (kappa = -3, Weyl zero)', bg_ds(4, -1), -3, False)):
        X, g, pt = bgdef
        bg, sol = solve_background(name, X, g, pt, n)
        check('Ric = kappa g at p with the stated kappa', bg['Ric'] == kv * bg['g'])
        print('   solution set:', sol)
        check('solution set equals the predicted relations', sol == predicted(kv, weyl))
    for name, bgdef in (('conformally flat, not Einstein', bg_conformal(4)),
                        ('generic polynomial metric, not Einstein', bg_generic(4))):
        X, g, pt = bgdef
        bg, sol = solve_background(name, X, g, pt, n)
        print('   solution set:', sol)
        check('no choice of (a1..a7, m1, m2) gives invariance at p', sol == sp.EmptySet)

    # (4) Weyl coupling on Schwarzschild, reduction on de Sitter
    print('(4) the a1 term')
    X, g, pt = bg_sds(R(1, 3), 0)
    jg = jets(g, X, pt, 2); bg = background(jg, 4)
    xi = xi_generic(X, 0); h = lie_metric(g, xi, X); jh = jets(h, X, pt, 2)
    K0h, _ = lin_einstein(jg, jh, 4)
    Wh = riem_act(bg['Rdown'], bg['ginv'], J(jh), 4)
    check('Schwarzschild: K_0(L_xi g) = 0 at p', K0h == sp.zeros(4, 4))
    check('Schwarzschild: R_{m a n b}(L_xi g)^{ab} != 0 at p, so K_0 + a1 Riem is not invariant for a1 != 0',
          Wh != sp.zeros(4, 4))
    print('     R_{m a n b}(L_xi g)^{ab} at p (first row):', list(Wh[0, :]))
    for sign in (1, -1):
        X, g, pt = bg_ds(4, sign)
        jg = jets(g, X, pt, 2); bg = background(jg, 4)
        hh = lie_metric(g, xi_generic(X, 1), X).subs(pt)
        kv = 3 * sign
        red = riem_act(bg['Rdown'], bg['ginv'], hh, 4) - R(kv, 3) * (bg['g'] * (bg['ginv'] * hh).trace() - hh)
        check(f'{"de Sitter" if sign == 1 else "anti-de Sitter"}: R_(m a n b) h^(ab) = kappa/(n-1) (g tr h - h)',
              red == sp.zeros(4, 4))

    # (5) the value of Lambda in n = 3, 4, 5
    print('(5) de Sitter eta/t^2 in n dimensions (kappa = n - 1): (K_0 + lam)(L_xi g) = 0')
    lam = sp.Symbol('lam')
    for n in (3, 4, 5):
        X, g, pt = bg_ds(n, 1)
        jg = jets(g, X, pt, 2)
        bg = background(jg, n)
        eqs = []
        for s in (0, 1):
            h = lie_metric(g, xi_generic(X, s), X)
            jh = jets(h, X, pt, 2)
            K0h, _ = lin_einstein(jg, jh, n)
            eqs += list(K0h + lam * J(jh))
        sol = sp.linsolve(eqs, [lam])
        check(f'n = {n}: Ric = (n-1) g and the unique solution is lam = (n-2)(n-1)/2 = {R((n - 2) * (n - 1), 2)}; found {sol}',
              bg['Ric'] == (n - 1) * bg['g'] and sol == sp.FiniteSet((R((n - 2) * (n - 1), 2),)))

    print('ALL PASS' if all(PASS) else 'FAILURE')
    return 0 if all(PASS) else 1


if __name__ == '__main__':
    sys.exit(main())
