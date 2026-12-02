"""Referee check 1 (symbolic), DET.md section 1 and ADS2.md section 5.
Independent of zero_mode_closed.py: the perturbation is built as delta_m g + eps * (tau rescaling) + Lie_xi g from
the metric itself, the TT conditions are checked with covariant derivatives computed here, and the result is put
into the TT system of PROOF.md section 1 (refereed) at mu = 0."""
import sympy as sp

r, th, s, m, rh, R = sp.symbols('r theta s m r_h R', positive=True)
dm, eps, C = sp.symbols('dm epsilon C', real=True)
tau, ph = sp.symbols('tau phi', real=True)
X = [tau, r, th, ph]
f = 1 + s * r**2 - m / r
g = sp.diag(f, 1 / f, r**2, r**2 * sp.sin(th)**2)
gi = g.inv()
n = 4


def christ(g):
    gi = g.inv()
    return [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n)) / 2
              for c in range(n)] for b in range(n)] for a in range(n)]


G = christ(g)
xi_r = -eps * r / 6 + C / r**2              # xi^r
xi_low = [0, xi_r / f, 0, 0]                 # xi_a


def lie(xl):
    D = sp.Matrix(n, n, lambda a, b: sp.diff(xl[b], X[a]) - sum(G[e][a][b] * xl[e] for e in range(n)))
    return D + D.T


h = sp.diff(g, m) * dm + eps * sp.diag(f, 0, 0, 0) + lie(xi_low)
h = h.applyfunc(sp.simplify)
mixed = (gi * h).applyfunc(sp.simplify)      # h^a_b
a_, b_, c_ = mixed[0, 0], mixed[1, 1], mixed[2, 2]
print('off-diagonal zero, c equal on both angles:', sp.simplify(mixed[3, 3] - c_) == 0,
      all(sp.simplify(mixed[i, j]) == 0 for i in range(n) for j in range(n) if i != j))
print('a - [df/f + eps + xi f\'/f]   =', sp.simplify(a_ - (-dm / r / f + eps + xi_r * sp.diff(f, r) / f)))
print('b - [-df/f + 2xi\' - xi f\'/f] =', sp.simplify(b_ - (dm / r / f + 2 * sp.diff(xi_r, r) - xi_r * sp.diff(f, r) / f)))
print('c - 2 xi/r                   =', sp.simplify(c_ - 2 * xi_r / r))
print('trace:', sp.simplify(a_ + b_ + 2 * c_))
# divergence nabla^a h_ab
def div(h):
    out = []
    for b in range(n):
        e = 0
        for a in range(n):
            for d in range(n):
                t = sp.diff(h[a, b], X[d]) - sum(G[k][d][a] * h[k, b] for k in range(n)) - sum(G[k][d][b] * h[a, k] for k in range(n))
                e += gi[a, d] * t
        out.append(sp.factor(sp.simplify(e)))
    return out
dv = div(h)
print('divergence components:', dv)
sol_dm = sp.solve(dv[1], dm)[0]
print('divergence-free iff dm =', sp.factor(sol_dm), '   [DET.md: 2 dm = eps m + 12 C s]',
      sp.simplify(2 * sol_dm - eps * m - 12 * C * s) == 0)
# TT system of PROOF.md at mu = 0
u = 1 + 3 * s * r**2
Dl = u - 3 * f
bb, cc = [sp.simplify(x.subs(dm, sol_dm)) for x in (b_, c_)]
e1 = sp.simplify(sp.diff(bb, r) + ((f + u) * bb + Dl * cc) / (f * r))
e2 = sp.simplify(sp.diff(cc, r) - ((-2 * f) * bb - 2 * (Dl + 1) * cc) / (r * Dl))
print('PROOF.md system at mu=0, residuals:', e1, e2)
# regularity at the bolt
mh = rh * (1 + s * rh**2)
num = sp.simplify((sp.simplify(bb * f)).subs(m, mh).subs(r, rh))
Csol = sp.solve(num, C)[0]
bb2, cc2 = [sp.simplify(x.subs(C, Csol).subs(m, mh)) for x in (bb, cc)]
bh = sp.simplify(sp.limit(bb2, r, rh))
print('C =', sp.factor(Csol), ';  b(r_h) before normalising =', sp.factor(bh), ';  (b+c)(r_h) =', sp.simplify(sp.limit(bb2 + cc2, r, rh)))
bN, cN = sp.simplify(bb2 / bh), sp.simplify(cc2 / bh)
fh = f.subs(m, mh)
q = r * sp.diff(fh, r) / 2 + 2 * fh
DTT = sp.factor(sp.simplify(fh * bN + q * cN))
print('D_TT(r), b(r_h)=1 :', DTT)
det_md = -(6 * r**3 * rh**2 * s**2 - 2 * r**3 * s + 6 * r * rh**2 * s - 2 * r + 3 * rh**5 * s**2 + 2 * rh**3 * s + 3 * rh) / (2 * r * (3 * rh**2 * s + 1))
print('equals the displayed formula of DET.md section 1:', sp.simplify(DTT - det_md) == 0)

# ---- ADS2.md section 5 (current version)
B = (1 - 3 * s * rh**2) / (rh * (1 + 3 * s * rh**2)**2)
xiA = (-B * (r**3 - rh**3) + 3 * rh**2 / (1 + 3 * s * rh**2)) / (3 * r**2)
bA = 2 * sp.diff(xiA, r) - xiA * sp.diff(fh, r) / fh + 1 / (r * fh)
cA = 2 * xiA / r
print('ADS2 pair solves the system:', sp.simplify(sp.diff(bA, r) + ((fh + u) * bA + (u - 3 * fh) * cA) / (fh * r)),
      sp.simplify(sp.diff(cA, r) - ((-2 * fh) * bA - 2 * (u - 3 * fh + 1) * cA) / (r * (u - 3 * fh))))
bAh = sp.simplify(sp.limit(bA, r, rh))
print('ADS2 b(r_h) =', sp.factor(bAh), '  (so ADS2 normalises to dm = 1, not b(r_h) = 1)')
print('ADS2 (b, c) / b(r_h) - DET (b, c):', sp.simplify(bA / bAh - bN), sp.simplify(cA / bAh - cN))
DA = -(2 * B - 1 / (r * fh)) * (r - rh) * (1 + s * (r**2 + r * rh + rh**2)) / r
print('ADS2 displayed f b + q c formula correct:', sp.simplify(fh * bA + q * cA - DA) == 0)
print('D_TT(DET) = D(ADS2)/b_ADS2(r_h):', sp.simplify(DTT - DA / bAh) == 0)

# ---- York reduced action.  G = 1, 4 pi divided out:  I = beta E - S,  E = -R sqrt(f(R))/(4 pi) (+ r_h-independent
# subtraction), S = r_h^2/4;  beta = proper period at the wall, held fixed, set to its regular value afterwards.
Rw, beta = sp.symbols('R_w beta', positive=True)
fR = 1 + s * Rw**2 - mh / Rw
I = -beta * Rw * sp.sqrt(fR) / (4 * sp.pi) - rh**2 / 4
breg = 4 * sp.pi * sp.sqrt(fR) / sp.diff(fh, r).subs(r, rh)
d1 = sp.simplify(sp.diff(I, rh).subs(beta, breg))
d2 = sp.simplify(sp.diff(I, rh, 2).subs(beta, breg))
print("I'(r_h) at the regular period:", d1)
print("I''(r_h) =", sp.factor(d2))
ratio = sp.simplify(DTT.subs(r, Rw) / (-2 * fR * d2))
print("D_TT(R) / (-2 f(R) I'') =", ratio)
print(' ... at s = 0:', sp.simplify(ratio.subs(s, 0)), ';  D_TT flat:', sp.factor(DTT.subs(s, 0)))
# in the full York normalisation I_full = 4 pi I (G = 1): D_TT = -(1/(2 pi)) f I_full''
# in terms of the mass m (Louko-Whiting variable), flat: r_h = 2m
# ---- flat-space limit of the DET.md ratio: needs  (b + 3c)(R) = (4/3) D_TT (R^3 - r_h^3)/(R^3 f(R))  at s = 0
lhs = sp.simplify((bN + 3 * cN).subs(s, 0))
rhs = sp.simplify((sp.Rational(4, 3) * DTT * (r**3 - rh**3) / (r**3 * fh)).subs(s, 0))
print('flat: b + 3c =', sp.factor(lhs), ';  (4/3) D_TT (r^3-r_h^3)/(r^3 f) =', sp.factor(rhs), ';  equal:', sp.simplify(lhs - rhs) == 0)
