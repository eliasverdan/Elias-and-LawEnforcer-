"""Referee script 1 (12 Nov 2026). Independent derivation of the static spherical TT system.

Method (different from the authors' covariant-derivative code): perturb the metric,
    g_eps = diag( f(1+eps a), (1+eps b)/f, r^2(1+eps c), r^2 sin^2 (1+eps c) ),
compute the Ricci tensor of g_eps directly, differentiate at eps = 0.  For a TT perturbation on an Einstein
background (Ric = kappa g),   2 d/deps [Ric - kappa g]_ab = ((Delta_L - 2 kappa) h)_ab  = (-nabla^2 h - 2 Rm h)_ab.
On the unit S^n the TT harmonics of this operator have eigenvalue l(l+n-1) (checked numerically in ref3).
Also done here for a general (non-TT) perturbation: E_ab = d/deps[G_ab + Lambda g_ab], to test the conformal slice mode.
"""
import sympy as sp

r, th, eps, s, m, mu, lam = sp.symbols('r theta epsilon s m mu lambda')
f = 1 + s * r**2 - m / r
kappa = -3 * s
Lam = -3 * s            # Lambda = (n-2) kappa / 2 = kappa for n = 4
X = [sp.Symbol('tau'), r, th, sp.Symbol('phi')]
a, b, c = [sp.Function(k)(r) for k in 'abc']


def ricci(g):
    gi = g.inv()
    n = 4
    G = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(n)) / 2
           for k in range(n)] for j in range(n)] for i in range(n)]
    Ric = sp.zeros(n, n)
    for j in range(n):
        for k in range(n):
            Ric[j, k] = sum(sp.diff(G[i][j][k], X[i]) - sp.diff(G[i][j][i], X[k])
                            + sum(G[i][i][l] * G[l][j][k] - G[i][k][l] * G[l][j][i] for l in range(n)) for i in range(n))
    return Ric


g0 = sp.diag(f, 1 / f, r**2, r**2 * sp.sin(th)**2)
Ric0 = ricci(g0).applyfunc(sp.simplify)
assert (Ric0 - kappa * g0).applyfunc(sp.simplify) == sp.zeros(4, 4), 'background not Einstein'
print('background: Ric = kappa g with kappa = -3 s : OK')


def lin(a_, b_, c_):
    """returns dRic_ab (lower), h_ab (lower) for the perturbation with mixed components diag(a,b,c,c)"""
    ge = sp.diag(f * (1 + eps * a_), (1 + eps * b_) / f, r**2 * (1 + eps * c_), r**2 * sp.sin(th)**2 * (1 + eps * c_))
    Re = ricci(ge)
    dR = Re.applyfunc(lambda e: sp.diff(e, eps).subs(eps, 0))
    h = sp.diag(f * a_, b_ / f, r**2 * c_, r**2 * sp.sin(th)**2 * c_)
    return dR, h


# ---------------------------------------------------------------- TT system
aTT = -b - 2 * c
dR, h = lin(aTT, b, c)
gi = g0.inv()
D = (2 * (dR - kappa * h))
Dmix = [sp.simplify(gi[i, i] * D[i, i]) for i in range(4)]        # mixed diagonal components
offdiag = [sp.simplify(D[i, j]) for i in range(4) for j in range(4) if i != j]
print('off-diagonal components vanish:', all(o == 0 for o in offdiag))
# divergence (by hand, see report): b' = -[(f+u) b + Delta c]/(f r)
u = 1 + 3 * s * r**2
Dl = u - 3 * f
bp = -((f + u) * b + Dl * c) / (f * r)
# NOTE: delta Ric = (1/2)[Delta_L h + nabla(div h) + nabla(div h)^T - nabla nabla tr h]; so the identification with
# (Delta_L - 2kappa) h needs div h = 0 imposed *after* differentiation in terms where div appears. To be safe, add the
# correction explicitly: compute div h for general (b, c) with a = -b-2c, then subtract the symmetrised gradient.
divr = sp.diff(b, r) + ((f + u) * b + Dl * c) / (f * r)          # (div h)_r, by hand; verified below
# verify the hand formula for div h with an explicit Christoffel computation
G0 = [[[sum(gi[i, l] * (sp.diff(g0[l, j], X[k]) + sp.diff(g0[l, k], X[j]) - sp.diff(g0[j, k], X[l])) for l in range(4)) / 2
        for k in range(4)] for j in range(4)] for i in range(4)]
hmix = sp.diag(aTT, b, c, c)
div_exact = [sp.simplify(sum(sp.diff(hmix[cc, bb], X[cc]) + sum(G0[cc][cc][e] * hmix[e, bb] - G0[e][cc][bb] * hmix[cc, e]
                                                                 for e in range(4)) for cc in range(4))) for bb in range(4)]
print('div h (tau, r, theta, phi):', div_exact[0], '|', sp.simplify(div_exact[1] - divr) == 0, '|', div_exact[2], '|', div_exact[3])
# symmetrised gradient of the covector v = (0, divr, 0, 0):  (nabla_a v_b + nabla_b v_a)
v = [0, sp.Function('v')(r), 0, 0]
gradv = sp.Matrix(4, 4, lambda i, j: sp.diff(v[j], X[i]) - sum(G0[e][i][j] * v[e] for e in range(4)))
symg = gradv + gradv.T
# (Delta_L - 2kappa) h = 2 dRic - 2 kappa h - symg[v = div h]
vs = sp.Function('v')(r)
corr = symg.subs(sp.Derivative(vs, r), sp.diff(divr, r)).subs(vs, divr)
DL = (D - corr).applyfunc(sp.simplify)
DLmix = [sp.simplify(gi[i, i] * DL[i, i]) for i in range(4)]
# impose div = 0: replace b' and b''
bpp = sp.diff(bp, r)
def on_div(e):
    e = e.subs(sp.Derivative(b, (r, 2)), bpp).doit()
    e = e.subs(sp.Derivative(b, r), bp).doit()
    e = e.subs(sp.Derivative(b, r), bp).doit()
    return sp.simplify(e)
EQ = [on_div(DLmix[i] - mu * hmix[i, i]) for i in range(4)]
# rr equation: should contain c' but no c''
print('rr equation has c\'\':', EQ[1].has(sp.Derivative(c, (r, 2))))
c1 = sp.Symbol('c1')
cp_rr = sp.solve(EQ[1].subs(sp.Derivative(c, r), c1), c1)
print('number of solutions for c\' from rr eq:', len(cp_rr))
cp = sp.simplify(cp_rr[0])
claim_cp = ((mu * r**2 - 2 * f) * b - 2 * (Dl + 1) * c) / (r * Dl)
print("c' from the rr equation equals the claimed  [(mu r^2 - 2f) b - 2(Delta+1) c]/(r Delta):",
      sp.simplify(cp - claim_cp) == 0)
# consistency: theta-theta and tau-tau equations hold identically on the 2x2 system
cpp = sp.diff(claim_cp, r)
def on_sys(e):
    e = e.subs(sp.Derivative(c, (r, 2)), cpp).doit()
    for _ in range(3):
        e = e.subs(sp.Derivative(c, r), claim_cp).doit().subs(sp.Derivative(b, r), bp).doit()
    return sp.simplify(e)
print('theta-theta eq on the system:', on_sys(EQ[2]), '| tau-tau eq on the system:', on_sys(EQ[0]),
      '| phi-phi:', on_sys(EQ[3]))
# also: without the div-correction (pure 2 dRic - 2kappa h - mu h), same system?  (it must be, since corr = 0 on div = 0)
EQ0 = [on_sys(on_div(Dmix[i] - mu * hmix[i, i])) for i in range(4)]
print('uncorrected linearised-Einstein equations on the system:', EQ0)

# ---------------------------------------------------------------- Green identity and (E1), monotone quantity
bs, cs = sp.symbols('b c')
M = sp.Matrix([[-(f + u) / (f * r), -Dl / (f * r)], [(mu * r**2 - 2 * f) / (r * Dl), -2 * (Dl + 1) / (r * Dl)]])
k = r**4 * f / (3 * m - 2 * r)
print('Delta = (3m - 2r)/r:', sp.simplify(Dl - (3 * m - 2 * r) / r) == 0)
print('tr M0 = -k\'/k:', sp.simplify(M.trace() + sp.diff(k, r) / k) == 0)
rho = r**6 * f / (3 * m - 2 * r)**2
print('k * (r/Delta) = rho:', sp.simplify(k * r / Dl - rho) == 0)
# (E1) with complex mu: treat b, bbar, c, cbar as independent symbols; mu, mubar
b_, bb_, c_, cb_, mub = sp.symbols('b bbar c cbar mubar')
bprime = M[0, 0] * b_ + M[0, 1] * c_
cprime = M[1, 0] * b_ + M[1, 1] * c_
bbprime = (M[0, 0] * bb_ + M[0, 1] * cb_)
cbprime = (M[1, 0] * bb_ + M[1, 1] * cb_).subs(mu, mub)
lhs = sp.diff(k, r) * c_ * bb_ + k * cprime * bb_ + k * c_ * bbprime
rhs = r**2 * f * (mu * r**2 - 2 * f) * b_ * bb_ / Dl**2 - r**2 * c_ * cb_
print('(E1) d/dr[k c bbar] = r^2 f (mu r^2 - 2f)|b|^2/Delta^2 - r^2|c|^2 :', sp.simplify(lhs - rhs) == 0)
# monotone quantity: d/dr[J - k|b|^2/3]
Jp = 2 * r**2 * f**2 * b_ * bb_ / Dl**2 + r**2 * c_ * cb_
kbb = sp.diff(k, r) * b_ * bb_ + k * (bprime * bb_ + b_ * bbprime)
lhs2 = Jp - kbb / 3
rhs2 = r**2 * (c_ + b_ / 3) * (cb_ + bb_ / 3) + r**2 / (9 * Dl**2) * (2 * Dl**2 + 18 * f * s * r**2) * b_ * bb_
print('d/dr[J - k|b|^2/3] = r^2|c + b/3|^2 + r^2 (2 Delta^2 + 18 f s r^2)|b|^2/(9 Delta^2):', sp.simplify(lhs2 - rhs2) == 0)
# Riccati and barriers
mm = sp.Symbol('mm')
mprime = sp.simplify((cprime / b_ - c_ * bprime / b_**2).subs(c_, mm * b_))
claim_m = (mu * r**2 - 2 * f) / (r * Dl) + mm * ((f + u) / (f * r) - 2 * (Dl + 1) / (r * Dl)) + Dl / (f * r) * mm**2
print('Riccati equation as claimed:', sp.simplify(mprime - claim_m) == 0)
bar = sp.simplify(9 * f * r * Dl * mprime.subs(mm, -sp.Rational(1, 3)) + (2 * Dl**2 + 18 * f * s * r**2 - 9 * f * mu * r**2))
print('barrier at m = -1/3: 9 f r Delta m\' + [2 Delta^2 + 18 f s r^2 - 9 f mu r^2] =', bar)
nn = sp.Symbol('nn')
nprime = sp.simplify((-mprime / mm**2).subs(mm, 1 / nn))
print('(1/m)\' at 1/m = 0:', sp.simplify(sp.limit(nprime, nn, 0)), '  claimed -Delta/(f r):', sp.simplify(sp.limit(nprime, nn, 0) + Dl / (f * r)) == 0)
# singular part of the Riccati equation at the bolt
print('coefficient structure at bolt: residue of m\' at f -> 0 is prop. to m(1+m):',
      sp.factor(sp.simplify((mprime * f * r).subs(m, r * (1 + s * r**2)))))

# ---------------------------------------------------------------- the conformal slice mode
phi = sp.Function('phi')(r)
L = sp.Symbol('L')
n = 4
# Hessian of phi (mixed): diag(f' phi'/2, f phi'' + f' phi'/2, f phi'/r, f phi'/r)
fp = sp.diff(f, r)
hess = [fp * sp.diff(phi, r) / 2, f * sp.diff(phi, r, 2) + fp * sp.diff(phi, r) / 2, f * sp.diff(phi, r) / r, f * sp.diff(phi, r) / r]
lap = sum(hess)
c0 = (1 + lam) * L - kappa
hc = [c0 * phi + (1 + n * lam) * hh for hh in hess]
dRc, hlow = lin(hc[0], hc[1], hc[2])
tr_h = sum(hc[i] for i in range(4))
# E_ab = dRic_ab - (1/2) h_ab R - (1/2) g_ab dR + Lambda h_ab ,  dR = -h^{ab} R_ab + g^{ab} dRic_ab
Rsc = 4 * kappa
dRs = -kappa * tr_h + sum(gi[i, i] * dRc[i, i] for i in range(4))
E = dRc - hlow * Rsc / 2 - g0 * dRs / 2 + Lam * hlow
Emix = [gi[i, i] * E[i, i] for i in range(4)]
mu_c = (n - 2) * (kappa - (1 + lam) * L) / (1 + n * lam)
phipp = sp.solve(lap + L * phi, sp.Derivative(phi, (r, 2)))[0]
def on_phi(e):
    e = e.doit()
    for k_ in (4, 3):
        e = e.subs(sp.Derivative(phi, (r, k_)), sp.diff(phipp, r, k_ - 2)).doit()
    for _ in range(3):
        e = e.subs(sp.Derivative(phi, (r, 3)), sp.diff(phipp, r)).doit().subs(sp.Derivative(phi, (r, 2)), phipp).doit()
    return sp.simplify(e)
res = [on_phi(2 * Emix[i] - mu_c * (hc[i] + lam * tr_h)) for i in range(4)]
print('conformal slice mode: 2 E(h_c) - mu(L) G_lam h_c (mixed diag) =', res)
print('trace of h_c = [(n-1)L - n kappa] phi:', on_phi(tr_h - ((n - 1) * L - n * kappa) * phi))
# slice condition  (div h)_r + lam d_r tr h = 0, with the exact divergence for a general diagonal h
Am, Bm, Cm = sp.symbols('Am Bm Cm', cls=sp.Function)
hg = sp.diag(hc[0], hc[1], hc[2], hc[2])
div_g = sum(sp.diff(hg[cc, 1], X[cc]) + sum(G0[cc][cc][e] * hg[e, 1] - G0[e][cc][1] * hg[cc, e] for e in range(4)) for cc in range(4))
print('slice condition for h_c:', on_phi(div_g + lam * sp.diff(tr_h, r)))
