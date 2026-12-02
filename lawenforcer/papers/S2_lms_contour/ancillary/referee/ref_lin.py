"""Independent referee check: linearised Einstein operator on static spherical diagonal perturbations.
Derives everything from the Ricci tensor of g + eps h (no reuse of the paper's scripts)."""
import sympy as sp

tau, r, th, ph, eps = sp.symbols('tau r theta phi epsilon')
s, m, mu, lam = sp.symbols('s m mu lambda')
X = [tau, r, th, ph]
f = 1 + s*r**2 - m/r
A, Bf, C = [sp.Function(n)(r) for n in ('a', 'b', 'c')]

def ricci(gd):
    n = 4
    ginv = [1/gd[i] for i in range(n)]
    Gam = [[[0]*n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                Gam[a][b][c] = sp.Rational(1, 2)*ginv[a]*(
                    (sp.diff(gd[a], X[c]) if a == b else 0) + (sp.diff(gd[a], X[b]) if a == c else 0)
                    - (sp.diff(gd[b], X[a]) if b == c else 0))
    Ric = [[0]*n for _ in range(n)]
    for b in range(n):
        for c in range(n):
            if b != c:
                continue
            val = 0
            for a in range(n):
                val += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
                for d in range(n):
                    val += Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a]
            Ric[b][c] = val
    return Ric, Gam

g0 = [f, 1/f, r**2, r**2*sp.sin(th)**2]
hmix = [A, Bf, C, C]
geps = [g0[i]*(1 + eps*hmix[i]) for i in range(4)]
Ric_e, _ = ricci(geps)
Lam = -3*s
dR = [sp.simplify(sp.diff(Ric_e[i][i], eps).subs(eps, 0)) for i in range(4)]
R0 = [sp.simplify(Ric_e[i][i].subs(eps, 0)) for i in range(4)]
# background Einstein check: R_ab = Lam g_ab
print('background Einstein:', [sp.simplify(R0[i] - Lam*g0[i]) for i in range(4)])
t = A + Bf + 2*C
gR = sum(dR[i]/g0[i] for i in range(4))
dRs = gR - Lam*t                       # delta R = g^ab dR_ab - h^ab R_ab
# mixed 2E^a_b, E_ab = dR_ab - 1/2 g_ab dR - 1/2 R h_ab + Lam h_ab, R = 4 Lam
E2 = [sp.simplify(2*(dR[i]/g0[i] - sp.Rational(1, 2)*dRs - 2*Lam*hmix[i] + Lam*hmix[i])) for i in range(4)]
print('trace of E (mixed):', sp.simplify(sum(E2[i] for i in range(4))/2))

# divergence nabla^a h_ab, r-component, for h_ab = g0_i * hmix_i (diagonal, depends on r only)
_, Gam0 = ricci(g0)
hd = [g0[i]*hmix[i] for i in range(4)]
div_r = 0
for a in range(4):
    # nabla_a h_{a r} with index a raised by g^{aa}
    term = (sp.diff(hd[1], X[a]) if a == 1 else 0)
    for d in range(4):
        term -= Gam0[d][a][a]*(hd[d] if d == 1 else 0)      # Gamma^d_{aa} h_{d r}
        term -= Gam0[d][a][1]*(hd[a] if d == a else 0)      # Gamma^d_{a r} h_{a d}
    div_r += term/g0[a]
div_r = sp.simplify(div_r)
print('div_r h =', div_r)

# ---------- Check 1: TT system of the paper ------------------------------------------------------------
u = 1 + 3*s*r**2
Dl = 3*m/r - 2
b, c = sp.symbols('b c')
bp = -((f + u)*b + Dl*c)/(f*r)
cp = ((mu*r**2 - 2*f)*b - 2*(Dl + 1)*c)/(r*Dl)
bpp = sp.diff(bp, r) + sp.diff(bp, b)*bp + sp.diff(bp, c)*cp
cpp = sp.diff(cp, r) + sp.diff(cp, b)*bp + sp.diff(cp, c)*cp
sub = {}
def subs_sys(expr):
    a_ = -b - 2*c
    rep = {A.diff(r, 2): -bpp - 2*cpp, Bf.diff(r, 2): bpp, C.diff(r, 2): cpp,
           A.diff(r): -bp - 2*cp, Bf.diff(r): bp, C.diff(r): cp}
    e = expr.subs(rep)
    e = e.subs({A: a_, Bf: b, C: c})
    return sp.simplify(e)
print('TT: divergence on system:', subs_sys(div_r))
for i, nm in enumerate(['tt', 'rr', 'thth']):
    print('TT: 2E - mu h, comp', nm, ':', subs_sys(E2[i] - mu*hmix[i]))

# ---------- Check 2: trace lemma and h_c --------------------------------------------------------------
L = sp.symbols('L')
phi = sp.Function('phi')(r)
phipp = sp.solve(sp.Eq(-sp.diff(r**2*f*phi.diff(r), r), L*r**2*phi), phi.diff(r, 2))[0]
kap = Lam
n = 4
c0 = (1 + lam)*L - kap
# Hess mixed components of radial phi
Hmix = [sp.simplify((sp.diff(phi, X[i], 2) if i == 1 else 0) - sum(Gam0[d][i][i]*sp.diff(phi, X[d]) for d in range(4)))
        for i in range(4)]
Hmix = [sp.simplify(Hmix[i]/g0[i]) for i in range(4)]
print('Hess mixed:', Hmix)
hc = [c0*phi + (1 + n*lam)*Hmix[i] for i in range(4)]
def subs_phi(e):
    e = e.subs(phi.diff(r, 4), sp.diff(phipp, r, 2)).subs(phi.diff(r, 3), sp.diff(phipp, r))
    for _ in range(3):
        e = e.subs(phi.diff(r, 3), sp.diff(phipp, r)).subs(phi.diff(r, 2), phipp)
    return sp.simplify(e)
rep_hc = {A: hc[0], Bf: hc[1], C: hc[2]}
E2hc = [E2[i].subs(rep_hc).doit() for i in range(3)]
muL = -(n - 2)*c0/(1 + n*lam)
trhc = sum(hc)
for i in range(3):
    res = subs_phi(E2hc[i] - muL*(hc[i] + lam*trhc))
    print('h_c eigen eq comp', i, ':', res)
print('h_c trace - [(n-1)L - n kappa] phi:', subs_phi(trhc - ((n - 1)*L - n*kap)*phi))
divhc = div_r.subs(rep_hc).doit()
print('h_c slice (div + lam d tr):', subs_phi(divhc + lam*sp.diff(trhc, r)))
print('mixed Hess tt, thth:', Hmix[0], Hmix[2])

# ---------- Check 3: closed-form zero mode -------------------------------------------------------------
rh = sp.symbols('r_h', positive=True)
mm = rh*(1 + s*rh**2)
Bc = (1 - 3*s*rh**2)/(rh*(1 + 3*s*rh**2)**2)
fz = f.subs(m, mm)
xi = (-Bc*(r**3 - rh**3) + 3*rh**2/(1 + 3*s*rh**2))/(3*r**2)
b0 = 2*sp.diff(xi, r) - xi*sp.diff(fz, r)/fz + 1/(r*fz)
cz = 2*xi/r
bp0 = bp.subs({m: mm, mu: 0}).subs({b: b0, c: cz})
cp0 = cp.subs({m: mm, mu: 0}).subs({b: b0, c: cz})
print('zero mode b eq:', sp.simplify(sp.diff(b0, r) - bp0))
print('zero mode c eq:', sp.simplify(sp.diff(cz, r) - cp0))
print('zero mode b+c at bolt:', sp.simplify(sp.limit((b0 + cz).subs(s, sp.Rational(1, 3)/7), r, rh)),
      sp.simplify(sp.limit((b0 + cz).subs(s, 0), r, rh)))
q = r*sp.diff(fz, r)/2 + 2*fz
fbqc = sp.simplify(fz*b0 + q*cz)
target = -(2*Bc - 1/(r*fz))*(r - rh)*(1 + s*(r**2 + r*rh + rh**2))/r
print('fb+qc closed form:', sp.simplify(fbqc - target))
# is it the variation dm=1 + diffeo?  a component:
a0 = 2*Bc - 1/(r*fz) + xi*sp.diff(fz, r)/fz
print('trace a0+b0+2c0:', sp.simplify(a0 + b0 + 2*cz))
# linearised Einstein on the full (a0,b0,c0) vanishes?
rep0 = {A: a0, Bf: b0, C: cz}
for i in range(3):
    print('E(zero mode) comp', i, sp.simplify(E2[i].subs(m, mm).subs(rep0).doit()))
print('div of zero mode:', sp.simplify(div_r.subs(m, mm).subs(rep0).doit()))
