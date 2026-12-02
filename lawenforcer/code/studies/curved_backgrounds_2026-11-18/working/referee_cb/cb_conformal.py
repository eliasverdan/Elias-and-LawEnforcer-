"""Referee CB: the conformal counterexample to 'exists iff Einstein' without homogeneity (n = 4).

g' = Omega g = e^{2 phi} g Einstein, g not Einstein. The linearised Einstein theory at g' in the field
h = e^{-phi} h' has gauge generator
    D xi = e^{-phi} nabla' (.) (e^{phi} xi) = nabla' (.) xi + d phi (.) xi .
Checked here, exactly at a rational point:
 (1) nabla' (.) xi + d phi (.) xi = nabla (.) xi - d phi (.) xi + 2 <d phi, xi>_g g      (the formula in the text);
 (2) g = g'/Omega is not Einstein at p when g' is Schwarzschild-de Sitter and Omega a polynomial;
 (3) the linearised operator of g' (with its cosmological constant) annihilates nabla' (.) zeta for generic zeta
     (this is the gauge invariance of the theory in the variables h'; it implies K o D = 0 for the pair above);
 (4) weights: with vol_g' = Omega^2 vol_g and three inverse metrics in the symbol, the principal symbol of the
     action of g' is Omega^{-1} times that of g on covariant tensors; the field rescaling h' = Omega^{1/2} h
     restores the factor one. (Stated; it is a count of conformal weights.)
Run: py -3.11 cb_conformal.py
"""
import sys
import sympy as sp
from cb_lib import jets, background, lin_einstein, J
from cb_backgrounds import bg_sds, bg_generic

R = sp.Rational
PASS = []


def check(label, cond):
    PASS.append(bool(cond))
    print(f'   [{"ok" if cond else "FAIL"}] {label}')


def sym_grad(bg, xi_jet, n):
    """(nabla (.) xi)_{mn} = nabla_m xi_n + nabla_n xi_m for a covector field with jets xi_jet (n x 1)."""
    xi = J(xi_jet)
    Gam = bg['Gam']
    d = sp.Matrix(n, n, lambda m_, v_: J(xi_jet, m_)[v_] - sum(Gam[e][m_][v_] * xi[e] for e in range(n)))
    return d + d.T


def main():
    n = 4
    print('Referee CB: conformal counterexample')
    for name, (X, gp, pt) in (('g\' generic polynomial metric', bg_generic(4)),
                              ('g\' Schwarzschild-de Sitter m=1/3 Lam=1/5', bg_sds(R(1, 3), R(1, 5)))):
        Om = 1 + X[0] ** 2 / 4 + X[1] * X[2] / 6 + X[3] ** 2 / 9 + X[1] / 5
        g = gp / Om
        xi = sp.Matrix(n, 1, [R(a + 1, 3) + R(2, 5 + a) * X[(a + 1) % n] - R(1, 4 + a) * X[a] * X[(a + 2) % n]
                              + R(1, 7) * X[0] * X[3] for a in range(n)])        # covector components
        jxi = jets(xi, X, pt, 1)
        bgp = background(jets(gp, X, pt, 2), n)
        bg = background(jets(g, X, pt, 2), n)
        dphi = sp.Matrix(n, 1, [sp.diff(Om, X[a]) / (2 * Om) for a in range(n)]).subs(pt)
        x0 = J(jxi)
        lhs = sym_grad(bgp, jxi, n) + dphi * x0.T + x0 * dphi.T
        rhs = sym_grad(bg, jxi, n) - (dphi * x0.T + x0 * dphi.T) + 2 * (dphi.T * bg['ginv'] * x0)[0] * bg['g']
        print(f'-- {name}')
        check('nabla\' (.) xi + d phi (.) xi = nabla (.) xi - d phi (.) xi + 2 <d phi, xi> g at p',
              (lhs - rhs) == sp.zeros(n, n))
        tf = bg['Ric'] - bg['Rs'] / n * bg['g']
        tfp = bgp['Ric'] - bgp['Rs'] / n * bgp['g']
        print(f'     g\' Einstein at p: {tfp == sp.zeros(n, n)}; g = g\'/Omega Einstein at p: {tf == sp.zeros(n, n)}')
        if 'Schwarzschild' in name:
            check('g\' is Einstein and g = g\'/Omega is not', tfp == sp.zeros(n, n) and tf != sp.zeros(n, n))
            # (3) gauge invariance of the theory of g'
            zeta_up = sp.Matrix(n, 1, [X[0] * X[1] / 3 + X[2] / 2 + 1, X[3] ** 2 / 5 - X[0] / 7,
                                       X[1] * X[3] / 2 + X[2] ** 2 / 3, X[0] ** 2 / 4 + X[1] / 9])
            from cb_lib import lie_metric
            h = lie_metric(gp, zeta_up, X)
            jh = jets(h, X, pt, 2)
            K0h, _ = lin_einstein(jets(gp, X, pt, 2), jh, n)
            check('(K_0\' + Lambda\') (L_zeta g\') = 0 at p, Lambda\' = 1/5', (K0h + R(1, 5) * J(jh)) == sp.zeros(n, n)
                  and J(jh) != sp.zeros(n, n))
    print('ALL PASS' if all(PASS) else 'FAILURE')
    return 0 if all(PASS) else 1


if __name__ == '__main__':
    sys.exit(main())
