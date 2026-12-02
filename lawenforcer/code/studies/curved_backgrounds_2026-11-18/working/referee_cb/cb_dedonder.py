"""Referee CB, task 4: the de Donder form of the linearised Einstein operator, checked pointwise.

Identity checked (exact, at a rational point, for a generic polynomial symmetric tensor h):
  on ANY background:
     K_0 h = 1/2 T[ Delta_L h + L_w g ] + 1/2 g <Ric, h> - 1/2 R h ,                         (A)
  hence on an Einstein background, Ric = kappa g, Lambda = (n-2) kappa / 2:
     (K_0 + Lambda) h = 1/2 T[ (Delta_L - 2 kappa) h + L_w g ] ,                               (B)
where K_0 h = d/d eps G[g + eps h] (computed directly from Christoffel symbols of g + eps h),
  T h = h - 1/2 g tr h   (so <h', T h> = G_{-1/2}(h', h)),
  w = div(T h),  w_n = nabla^a h_{a n} - 1/2 nabla_n tr h,   (L_w g)_{mn} = nabla_m w_n + nabla_n w_m,
  Delta_L h_{mn} = - nabla^2 h_{mn} - 2 R_{m a n b} h^{ab} + R_m^a h_{a n} + R_n^a h_{a m}.
Integrating (B) against h: since int <T h, L_w g> = -2 int |w|^2,
  - int <h, (K_0 + Lambda) h> - int |w|^2 = -1/2 int G_{-1/2}(h, (Delta_L - 2 kappa) h):
the de Donder gauge-fixed quadratic operator is G_{-1/2} applied to (Delta_L - 2 kappa), a Laplace-type
operator. (The integration by parts is by hand; the pointwise identities are what is computed.)
Run: py -3.11 cb_dedonder.py
"""
import sys
import sympy as sp
from cb_lib import jets, lin_einstein, background, second_cov, riem_act, J
from cb_backgrounds import bg_generic, bg_conformal, bg_sds, bg_ds, h_generic

R = sp.Rational
PASS = []


def check(label, cond):
    PASS.append(bool(cond))
    print(f'   [{"ok" if cond else "FAIL"}] {label}')


def T(h, g, gi):
    return h - g * (gi * h).trace() / 2


def pieces(X, g, pt, n, seed):
    jg = jets(g, X, pt, 2)
    bg = background(jg, n)
    h = h_generic(X, seed)
    jh = jets(h, X, pt, 2)
    K0h, _ = lin_einstein(jg, jh, n)
    gi, gg, Ric, Rs = bg['ginv'], bg['g'], bg['Ric'], bg['Rs']
    D1, D2 = second_cov(bg, jh, n)
    rg = range(n)
    h0 = J(jh)
    lap = sp.Matrix(n, n, lambda a, b: sum(gi[c, d] * D2[c][d][a][b] for c in rg for d in rg))
    Ricup = gi * Ric
    RH = h0 * Ricup
    DL = -lap - 2 * riem_act(bg['Rdown'], gi, h0, n) + RH + RH.T
    # nabla_m w_n = g^{ab} nabla_m nabla_b h_{a n} - 1/2 g^{ab} nabla_m nabla_n h_{ab}
    dw = sp.Matrix(n, n, lambda m_, v_: sum(gi[a, b] * (D2[m_][b][a][v_] - R(1, 2) * D2[m_][v_][a][b])
                                            for a in rg for b in rg))
    Lw = dw + dw.T
    return bg, h0, K0h, DL, Lw


def main():
    print('Referee CB: de Donder form of the linearised Einstein operator (pointwise, exact)')
    n = 4
    for name, bgdef, kv in (
            ('Schwarzschild m=1/3', bg_sds(R(1, 3), 0), 0),
            ('Schwarzschild-de Sitter m=1/3 Lam=1/5', bg_sds(R(1, 3), R(1, 5)), R(1, 5)),
            ('Schwarzschild-anti-de Sitter m=1/3 Lam=-1/4', bg_sds(R(1, 3), R(-1, 4)), R(-1, 4)),
            ('de Sitter eta/t^2', bg_ds(4, 1), 3)):
        X, g, pt = bgdef
        print(f'-- {name}')
        for seed in (0, 5):
            bg, h0, K0h, DL, Lw = pieces(X, g, pt, n, seed)
            gg, gi = bg['g'], bg['ginv']
            Lam = R(n - 2, 2) * kv
            lhs = K0h + Lam * h0
            rhs = T(DL - 2 * kv * h0 + Lw, gg, gi) / 2
            check(f'h-seed {seed}: Ric = kappa g, kappa = {kv}; (K_0 + Lambda) h = 1/2 T[(Delta_L - 2 kappa) h + L_w g] '
                  f'(|lhs| = {float(sum(abs(x) for x in lhs)):.5g})',
                  bg['Ric'] == kv * gg and (lhs - rhs) == sp.zeros(n, n) and lhs != sp.zeros(n, n))
    for name, bgdef in (('generic polynomial metric, not Einstein', bg_generic(4)),
                        ('conformally flat, not Einstein', bg_conformal(4))):
        X, g, pt = bgdef
        print(f'-- {name}')
        bg, h0, K0h, DL, Lw = pieces(X, g, pt, n, 0)
        gg, gi, Ric, Rs = bg['g'], bg['ginv'], bg['Ric'], bg['Rs']
        rhs = T(DL + Lw, gg, gi) / 2 + gg * (gi * Ric * gi * h0).trace() / 2 - Rs * h0 / 2
        check('K_0 h = 1/2 T[Delta_L h + L_w g] + 1/2 g <Ric,h> - 1/2 R h', (K0h - rhs) == sp.zeros(n, n))
        rhs_wrong = T(DL + Lw, gg, gi) / 2
        check('the Ricci terms are needed (identity without them fails)', (K0h - rhs_wrong) != sp.zeros(n, n))
    print('ALL PASS' if all(PASS) else 'FAILURE')
    return 0 if all(PASS) else 1


if __name__ == '__main__':
    sys.exit(main())
