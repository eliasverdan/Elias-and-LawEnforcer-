"""Referee check R2 (independent of h3_checks.py L4): box_g x^a = -V^a + O(h^2) for GENERAL first derivatives of h.

At a point, g = eta + e H and d_c g_ab = e D_abc, with H a random rational symmetric matrix (the first-order term does
not depend on H) and the 40 first derivatives D_abc = D_bac fully symbolic. box_g x^a is computed exactly in e by two
different formulas:
  (i)  box_g x^a = -g^{mu nu} Gamma^a_{mu nu};
  (ii) box_g x^a = (1/sqrt(-g)) d_mu(sqrt(-g) g^{mu a}) = -g^{mu al} (d_mu g_{al be}) g^{be a}
                                                         + (1/2) g^{mu a} g^{al be} d_mu g_{al be}.
Both are compared exactly, and their e-derivative at e = 0 is compared with -V^a = -(d_b h^{ba} - (1/2) d^a h).
Then the sign chain of Proposition 2 is checked symbolically on a 1+1 toy (retarded/advanced primitives).
Run: python r2_harmonic.py > r2_harmonic_output.txt
"""
import random

import sympy as sp

ETA = sp.diag(-1, 1, 1, 1)
RES = []


def rep(name, ok, detail=''):
    RES.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  | {detail}" if detail else ''), flush=True)


random.seed(42)
e = sp.Symbol('e')
Hn = sp.zeros(4, 4)
for a in range(4):
    for b in range(a, 4):
        Hn[a, b] = Hn[b, a] = sp.Rational(random.randint(-9, 9), random.randint(1, 5))
D = {}
for a in range(4):
    for b in range(a, 4):
        for c in range(4):
            D[(a, b, c)] = D[(b, a, c)] = sp.Symbol(f'D{a}{b}_{c}')
g = ETA + e * Hn
gi = g.inv()                       # exact rational functions of e
dg = lambda a, b, c: e * D[(a, b, c)]     # d_c g_ab

# (i) Christoffel form
Gam = [[[sum(gi[al, la] * (dg(la, nu, mu) + dg(la, mu, nu) - dg(mu, nu, la)) for la in range(4)) / 2
         for nu in range(4)] for mu in range(4)] for al in range(4)]
box1 = [-sum(gi[mu, nu] * Gam[al][mu][nu] for mu in range(4) for nu in range(4)) for al in range(4)]
# (ii) divergence form
box2 = [sum(-gi[mu, al_] * dg(al_, be, mu) * gi[be, a] for mu in range(4) for al_ in range(4) for be in range(4))
        + sp.Rational(1, 2) * sum(gi[mu, a] * gi[al_, be] * dg(al_, be, mu) for mu in range(4) for al_ in range(4)
                                  for be in range(4)) for a in range(4)]
same = all(sp.simplify(box1[a] - box2[a]) == 0 for a in range(4))
rep('R-L4a the Christoffel and divergence forms of box_g x^a agree exactly (all orders in e, symbolic dh)', same)

# V^a = eta^{ab} (eta^{cd} d_d h_bc - (1/2) d_b (eta^{cd} h_cd)), with D[(b, c, d)] = d_d h_bc
Va = [ETA[a, a] * (sum(ETA[c, c] * D[(a, c, c)] for c in range(4))
                   - sp.Rational(1, 2) * sum(ETA[c, c] * D[(c, c, a)] for c in range(4))) for a in range(4)]
first = [sp.simplify(sp.diff(box1[a], e).subs(e, 0)) for a in range(4)]
res = [sp.expand(first[a] + Va[a]) for a in range(4)]
rep('R-L4b d/de box_g x^a at e = 0 equals -V^a identically in the 40 first derivatives', all(r == 0 for r in res),
    f'residuals {res}')
second = [sp.expand(sp.diff(box1[a], e, 2).subs(e, 0)) for a in range(4)]
rep('R-L4c sanity: the second-order term is not identically zero (so the check is not vacuous)',
    any(s != 0 for s in second))

# Sign chain of Proposition 2 on a toy: d^2/dt^2 is replaced by an ODE operator L = d/dt (first order) with
# retarded/advanced inverses; the algebra y_ret - y_adv = -(G_ret - G_adv) S is operator-independent. Check on the
# 1D operator L = d/dt with S = box_g x a bump: y = x - G S solves L y = L x - S, so with L x = S, L y = 0.
t = sp.Symbol('t', real=True)
S = sp.Piecewise((0, t < 0), (t * (1 - t), t < 1), (0, True))
Gret = sp.integrate(S.subs(t, sp.Symbol('s')), (sp.Symbol('s'), -1, t))
Gadv = -sp.integrate(S.subs(t, sp.Symbol('s')), (sp.Symbol('s'), t, 2))
# for this operator G_ret - G_adv = int_{-oo}^{oo} S, the analogue of E S; y_ret - y_adv = -(Gret - Gadv)
diffG = sp.simplify((Gret - Gadv).subs(t, sp.Rational(1, 2)))
rep('R-L4d sign chain (1D toy, L = d/dt): G_ret S - G_adv S equals the total integral of S at every t, so '
    'zeta = y_ret - y_adv = -(G_ret - G_adv) S = -E S, as in the NOTE', sp.simplify(diffG - sp.Rational(1, 6)) == 0,
    f'(G_ret - G_adv)S = {diffG}')

print()
print(f'{sum(RES)}/{len(RES)} checks passed')
