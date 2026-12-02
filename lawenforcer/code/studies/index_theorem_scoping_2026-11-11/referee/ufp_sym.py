"""Referee, UNSTABLE.md + FIRST_PRINCIPLES.md: symbolic re-derivations (sympy). Independent of the authors' scripts."""
import sympy as sp

r, s, M, mu = sp.symbols('r s M mu', real=True)
rh = sp.Symbol('r_h', positive=True)
f = 1 + s * r ** 2 - M / r
u = 1 + 3 * s * r ** 2
D = u - 3 * f                       # = 3M/r - 2
m, n_, d = sp.symbols('m n d')
print('Delta - (3M/r - 2):', sp.simplify(D - (3 * M / r - 2)))
print('r f\' - (Delta + 2 f):', sp.simplify(r * sp.diff(f, r) - (D + 2 * f)))

# Riccati for m = c/b from the TT system
bp_over_b = -((f + u) + D * m) / (f * r)                 # b'/b
cp_over_b = ((mu * r ** 2 - 2 * f) - 2 * (D + 1) * m) / (r * D)   # c'/b
mprime = cp_over_b - m * bp_over_b

# 1(i): d' on d = 0, d = m - m_b
mb = (mu * r ** 2 - 2 * f) / 2
x = -mu * r ** 2 / 2
dprime_on0 = sp.simplify(mprime.subs(m, mb) - sp.diff(mb, r))
claim = D * ((f + x) ** 2 - x) / (f * r)
print('1(i)  d\' on d=0 minus Delta[(f+x)^2-x]/(f r):', sp.simplify(dprime_on0 - claim))

# 1(ii): full d-equation: d' = -2(D+1) d/(r D) + D*gamma + d[(f+u)/(f r) + 2 D m_b/(f r)] + D d^2/(f r)
dfull = sp.simplify(mprime.subs(m, mb + d) - sp.diff(mb, r))
mine = -2 * (D + 1) * d / (r * D) + claim + d * ((f + u) / (f * r) + 2 * D * mb / (f * r)) + D * d ** 2 / (f * r)
print('1(ii) full d-equation residual:', sp.simplify(dfull - mine))
rs = sp.Rational(3, 2) * M
t = sp.Symbol('t')
coef = sp.series((-2 * (D + 1) / (r * D)).subs(r, rs + t), t, 0, 1).removeO()
print('1(ii) coefficient of d: Laurent part at r*:', sp.simplify(coef), ' (must be 1/t + regular)')
print('      r* Delta\'(r*) =', sp.simplify((r * sp.diff(D, r)).subs(r, rs)))

# 1(iv): n-equation, n = 1/m
nprime = sp.simplify((-mprime / m ** 2).subs(m, 1 / n_))
E = -mu * r ** 2 + 2 * f
p = r * sp.diff(f, r)
# beyond r*: Delta = -|Delta|, n = -|n|.  claim: n' = |D|/(f r) + |n| p/(f r) + (|n|/(r|D|)) (2 - E |n|)
aD, an = sp.symbols('aD an', positive=True)
claim_n = (-D) / (f * r) + (-n_) * p / (f * r) + ((-n_) / (r * (-D))) * (2 - E * (-n_))
print('1(iv) n-equation residual:', sp.simplify(nprime - claim_n))
print('      n(r*) = 1/m_b = -2/E :', sp.simplify(1 / mb + 2 / E))

# ADS2 section 3 item 2: (m - m_p)' on m = m_p
q = r * sp.diff(f, r) / 2 + 2 * f
mp = -f / q
lhs = sp.simplify(mprime.subs(m, mp) - sp.diff(mp, r))
rhs = r * (mu * (u + 3 * f) ** 2 - 24 * f * s * u) / (D * (u + 3 * f) ** 2)
print('(m-m_p)\' on m=m_p residual:', sp.simplify(lhs - rhs))
print('   3f - q + Delta/2 =', sp.simplify(3 * f - q + D / 2), '   m_p + 1/3 + (-D)/(6q)... :', sp.simplify(mp + sp.Rational(1, 3) - D / (6 * q)))
# barriers at m=-1/3, m=0 (mu <= 0, beyond r*)
print('m\' at m=-1/3 times 9 f r Delta:', sp.factor(sp.simplify(mprime.subs(m, -sp.Rational(1, 3)) * 9 * f * r * D)))
print('m\' at m=0:', sp.simplify(mprime.subs(m, 0)))

# Z_lambda: -W = x  <=>  m = -(x f + R)/(3R + q x);  m + 1/3 = -|Delta| x/(18 R + 6 q x)  (R -> r here)
xl = sp.Symbol('x_l', positive=True)
W = r * (1 + 3 * m) / (f + q * m)
msol = sp.solve(sp.Eq(-W, xl), m)[0]
print('m_lambda + 1/3 - Delta x/(18 r + 6 q x):', sp.simplify(msol + sp.Rational(1, 3) - D * xl / (18 * r + 6 * q * xl)))

# 3: flat closed form from ADS2 section 5 with s = 0 (M = r_h), delta m = 1
B = (1 - 3 * s * rh ** 2) / (rh * (1 + 3 * s * rh ** 2) ** 2)
xi = (-B * (r ** 3 - rh ** 3) + 3 * rh ** 2 / (1 + 3 * s * rh ** 2)) / (3 * r ** 2)
fM = f.subs(M, rh * (1 + s * rh ** 2))
b_cf = 2 * sp.diff(xi, r) - xi * sp.diff(fM, r) / fM + 1 / (r * fM)
c_cf = 2 * xi / r
# check it solves the TT system at mu = 0 for general s
uM, DM = u, (u - 3 * fM)
e1 = sp.simplify(sp.diff(b_cf, r) + ((fM + uM) * b_cf + DM * c_cf) / (fM * r))
e2 = sp.simplify(sp.diff(c_cf, r) - ((-2 * fM) * b_cf - 2 * (DM + 1) * c_cf) / (r * DM))
print('ADS2 sec.5 closed form: residuals of the TT system at mu=0 (general s):', e1, e2)
print('   (b + c) at the bolt:', sp.simplify(sp.limit(b_cf + c_cf, r, rh)))
b0 = sp.simplify(b_cf.subs(s, 0))
rho = sp.Symbol('rho', positive=True)
b0r = sp.simplify(b0.subs(r, rho * rh))
print('flat: b(rho) =', sp.factor(b0r))
print('   minus claimed -2(rho^3-2rho^2-2rho+6)/(3 r_h rho^3):',
      sp.simplify(b0r + 2 * (rho ** 3 - 2 * rho ** 2 - 2 * rho + 6) / (3 * rh * rho ** 3)))
cub = rho ** 3 - 2 * rho ** 2 - 2 * rho + 6
crit = [c for c in sp.solve(sp.diff(cub, rho), rho)]
print('   cubic critical points:', crit, ' values:', [sp.N(cub.subs(rho, c)) for c in crit], ' cubic(1) =', cub.subs(rho, 1))
m0 = sp.simplify((c_cf / b_cf).subs(s, 0).subs(r, rho * rh))
print('flat: m(rho;0) + 1/3 =', sp.factor(sp.simplify(m0 + sp.Rational(1, 3))))
print('flat: f b + q c at mu=0 =', sp.factor(sp.simplify((fM * b_cf + q.subs(M, rh * (1 + s * rh ** 2)) * c_cf).subs(s, 0).subs(r, rho * rh))))

# r* < R_z in AdS for small black holes:  compare r* f(r*) with r_h (1+3y)^2/(2(1-3y)), y = s r_h^2
y = sp.Symbol('y', positive=True)
rstar = sp.Rational(3, 2) * (1 + y)             # in units r_h
lhs = rstar * (sp.Rational(1, 3) + y * rstar ** 2)
rhs = (1 + 3 * y) ** 2 / (2 * (1 - 3 * y))
diff_ = sp.factor(sp.simplify((rhs - lhs) * 2 * (1 - 3 * y)))
print('R_z f(R_z) - r* f(r*), times 2(1-3y):', diff_)
import numpy as np
ys = np.linspace(1e-6, 1 / 3 - 1e-6, 2000)
vals = sp.lambdify(y, diff_)(ys)
print('   min over y in (0,1/3):', vals.min(), ' (positive => r* < R_z)')

# ---------------------------------------------------------------- Part 2: linearised Hamiltonian constraint
eps = sp.Symbol('epsilon')
a_, b_, c_ = [sp.Function(k)(r) for k in 'abc']
th, ph, tau = sp.symbols('theta phi tau')
X = [tau, r, th, ph]
F = sp.Function('f')(r)
g = sp.diag(F * (1 + eps * a_), (1 + eps * b_) / F, r ** 2 * (1 + eps * c_), r ** 2 * (1 + eps * c_) * sp.sin(th) ** 2)
gi = g.inv()
Gam = [[[sum(gi[i, l] * (sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l])) for l in range(4)) / 2
         for k in range(4)] for j in range(4)] for i in range(4)]
def ric(j, k):
    return sum(sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
               + sum(Gam[i][i][l] * Gam[l][j][k] - Gam[i][k][l] * Gam[l][j][i] for l in range(4)) for i in range(4))
Ric = sp.Matrix(4, 4, lambda j, k: ric(j, k))
Rs = sum(gi[i, j] * Ric[i, j] for i in range(4) for j in range(4))
Gtt = gi[0, 0] * Ric[0, 0] - Rs / 2            # G^tau_tau
lin = sp.diff(Gtt, eps).subs(eps, 0).doit()
lin = sp.simplify(lin)
print('delta G^tau_tau contains a?', lin.has(a_))
Cnote = -sp.diff(r * F * b_, r) / r ** 2 + c_ / r ** 2 + F * sp.diff(c_, r, 2) + (3 * F / r + sp.diff(F, r) / 2) * sp.diff(c_, r)
print('delta G^tau_tau + C_note (generic f):', sp.simplify(lin + Cnote))
print('delta G^tau_tau - C_note (generic f):', sp.simplify(lin - Cnote))
# second-order: G^tau_tau has no a at any order (static): check second derivative in eps of sqrt(g) (R) is linear in a
