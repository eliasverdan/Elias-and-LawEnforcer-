"""The mu = 0 regular TT solution in closed form, and the TT factor D_TT = f b + q c at the wall against York's
reduced action (n = 4).  Ansatz: mass variation + constant rescaling of tau + radial diffeomorphism,
    a = df/f + eps + xi f'/f,   b = -df/f + 2 xi' - xi f'/f,   c = 2 xi/r,     df = -dm/r,  xi = -eps r/6 + C/r^2
(the form of xi makes the trace vanish)."""
import sympy as sp

r, s, m, R, rh, dm, eps, C = sp.symbols('r s m R r_h dm epsilon C', real=True)
f = 1 + s * r**2 - m / r
fp = sp.diff(f, r)
df = -dm / r
xi = -eps * r / 6 + C / r**2
a = df / f + eps + xi * fp / f
b = -df / f + 2 * sp.diff(xi, r) - xi * fp / f
c = 2 * xi / r
print('trace:', sp.simplify(a + b + 2 * c))
# divergence (r-component) for mixed diagonal tensor: b' + (b - a) f'/(2f) + 2 (b - c)/r
div = sp.simplify(sp.diff(b, r) + (b - a) * fp / (2 * f) + 2 * (b - c) / r)
print('divergence:', sp.factor(div))
# the 2x2 system at mu = 0
u = 1 + 3 * s * r**2
D = u - 3 * f
e1 = sp.simplify(sp.diff(b, r) + ((f + u) * b + D * c) / (f * r))
e2 = sp.simplify(sp.diff(c, r) - ((-2 * f) * b - 2 * (D + 1) * c) / (r * D))
print('b-equation residual:', sp.factor(e1))
print('c-equation residual:', sp.factor(e2))

# ---- fix the constants: field equations, regularity at the bolt, normalisation b(r_h) = 1
mh = rh * (1 + s * rh**2)
sub = {m: mh}
dm_sol = (eps * m + 12 * C * s) / 2
a1, b1, c1 = [sp.simplify(x.subs(dm, dm_sol)) for x in (a, b, c)]
# no pole at the bolt: numerator of a*f at r = r_h vanishes
num = sp.simplify(sp.expand(sp.simplify(a1 * f)).subs(sub).subs(r, rh))
print('pole coefficient at the bolt:', sp.factor(num))
C_sol = sp.solve(num, C)[0]
a2, b2, c2 = [sp.simplify(x.subs(C, C_sol).subs(sub)) for x in (a1, b1, c1)]
print('a - b at the bolt:', sp.simplify(sp.limit(a2 - b2, r, rh)))
print('b + c at the bolt:', sp.simplify(sp.limit(b2 + c2, r, rh)))
bh = sp.simplify(sp.limit(b2, r, rh))
b3, c3 = sp.simplify(b2 / bh), sp.simplify(c2 / bh)
print('b(r) =', sp.factor(b3))
print('c(r) =', sp.factor(c3))
fR = f.subs(sub)
p = r * sp.diff(fR, r)
q = p / 2 + 2 * fR
DTT = sp.factor(sp.simplify(fR * b3 + q * c3))
print('D_TT(r) = f b + q c =', DTT)
# York reduced action (engine convention): I = -beta R sqrt(f(R)) /(4 pi) - r_h^2/4, beta fixed at the regular value
Rw, beta = sp.symbols('R beta', positive=True)
fRw = 1 + s * Rw**2 - mh / Rw
I = -beta * 2 * Rw * sp.sqrt(fRw) / (8 * sp.pi) - rh**2 / 4
fph = sp.diff(1 + s * r**2 - mh / r, r).subs(r, rh)
breg = 4 * sp.pi * sp.sqrt(fRw) / fph
d2I = sp.simplify(sp.diff(I, rh, 2).subs(beta, breg))
print("York I''(r_h) =", sp.factor(d2I))
ratio = sp.factor(sp.simplify(DTT.subs(r, Rw) / d2I))
print("D_TT(R) / I''(r_h) =", ratio)
