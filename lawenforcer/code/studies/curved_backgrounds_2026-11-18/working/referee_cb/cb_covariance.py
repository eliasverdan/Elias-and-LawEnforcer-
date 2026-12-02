"""Referee CB, task 3(c): the covariance identity K_0(L_xi g) = L_xi (G(g)).

K_0 = linearisation of the Einstein tensor G_{ab} (lower indices) at g. For each background and each
vector field, d/d eps G[g + eps L_xi g] at a rational point p is computed exactly from the 2-jet of
g + eps L_xi g, and compared with (L_xi G)(p), computed exactly from the 3-jet of g (first partial
derivatives of G through nilpotent increments of the point). All arithmetic is exact (rationals).
Run: py -3.11 cb_covariance.py
"""
import sys, time
import sympy as sp
from cb_lib import lie_metric, jets, lin_einstein, lie_of_einstein, background, weyl_down
from cb_backgrounds import bg_conformal, bg_generic, bg_sds, bg_ds, xi_generic

R = sp.Rational


def norm2(M):
    return sum(abs(x) for x in M)


def run(name, X, g, pt, n, seeds=(0, 1)):
    t0 = time.time()
    jg = jets(g, X, pt, 3)
    bg = background(jg, n)
    W = weyl_down(bg, n)
    wnz = any(W[a][b][c][d] != 0 for a in range(n) for b in range(n) for c in range(n) for d in range(n))
    ein = bg['Ric'] - bg['Rs'] / n * bg['g']
    is_einstein = ein == sp.zeros(n, n)
    ok_all = True
    for s in seeds:
        xi = xi_generic(X, s)
        h = lie_metric(g, xi, X)
        jh = jets(h, X, pt, 2)
        jxi = jets(xi, X, pt, 1)
        K0h, _ = lin_einstein(jg, jh, n)
        LG, G, dG = lie_of_einstein(jg, jxi, n)
        diff = (K0h - LG).applyfunc(sp.nsimplify)
        ok = diff == sp.zeros(n, n)
        ok_all = ok_all and ok
        print(f'  {name} n={n} xi-seed {s}: |K0(L_xi g)| = {float(norm2(K0h)):.6g}, |L_xi G| = {float(norm2(LG)):.6g}, '
              f'K0(L_xi g) - L_xi G == 0 exactly: {ok}')
    print(f'  {name}: traceless Ricci zero (Einstein at p): {is_einstein}; Weyl nonzero at p: {wnz}; '
          f'scalar curvature at p: {bg["Rs"]}; time {time.time() - t0:.1f}s')
    return ok_all


def main():
    print('Referee CB: covariance identity K_0(L_xi g) = L_xi G, exact at rational points')
    res = []
    X, g, pt = bg_conformal(4); res.append(run('conformally flat, not Einstein', X, g, pt, 4))
    X, g, pt = bg_generic(4);   res.append(run('generic polynomial metric', X, g, pt, 4))
    X, g, pt = bg_sds(R(1, 3), 0); res.append(run('Schwarzschild m=1/3', X, g, pt, 4))
    X, g, pt = bg_sds(R(1, 3), R(1, 5)); res.append(run('Schwarzschild-de Sitter m=1/3 Lam=1/5', X, g, pt, 4))
    X, g, pt = bg_ds(4, 1);  res.append(run('de Sitter eta/t^2', X, g, pt, 4))
    X, g, pt = bg_ds(4, -1); res.append(run('anti-de Sitter eta/z^2', X, g, pt, 4))
    X, g, pt = bg_generic(3); res.append(run('generic polynomial metric', X, g, pt, 3, seeds=(0,)))
    X, g, pt = bg_generic(5); res.append(run('generic polynomial metric', X, g, pt, 5, seeds=(0,)))
    print('ALL PASS' if all(res) else 'FAILURE')
    return 0 if all(res) else 1


if __name__ == '__main__':
    sys.exit(main())
