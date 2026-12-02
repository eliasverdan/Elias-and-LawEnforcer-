"""Symbolic checks of the identities used in the proofs of S2 (static spherical sector, n = 4, Lambda <= 0).

Written for the S2 draft (13 Nov 2026). Every identity below is one that the text states and uses. The TT system
itself is taken as input (its derivation from the Lichnerowicz operator is checked in the record by an independent
linearisation; see README).  Conjugate quantities are treated as independent symbols obeying the conjugate system.

Run:  python s2_identities.py      (sympy only; a few seconds)
"""
import sympy as sp

r, s, M, R = sp.symbols('r s m R', positive=True)
mu, mub = sp.symbols('mu mubar')            # mu and its conjugate, independent
b, c, bb, cb = sp.symbols('b c bbar cbar')  # values of b, c and their conjugates at r

f = 1 + s * r**2 - M / r
fp = sp.diff(f, r)
u = 1 + 3 * s * r**2
D = u - 3 * f                               # Delta = r f' - 2 f = 3m/r - 2
k = r**3 * f / D

def rhs(bv, cv, muv):
    db = -((f + u) * bv + D * cv) / (f * r)
    dc = ((muv * r**2 - 2 * f) * bv - 2 * (D + 1) * cv) / (r * D)
    return db, dc

db, dc = rhs(b, c, mu)
dbb, dcb = rhs(bb, cb, mub)

def ddr(F):
    return (sp.diff(F, r) + sp.diff(F, b) * db + sp.diff(F, c) * dc
            + sp.diff(F, bb) * dbb + sp.diff(F, cb) * dcb)

results = []
def check(name, expr):
    z = sp.simplify(sp.together(sp.expand(expr)))
    ok = (z == 0)
    results.append((name, ok))
    print(('[PASS] ' if ok else '[FAIL] ') + name + ('' if ok else '   residual: ' + str(z)))

# 0. Delta = r f' - 2 f, (r f)' = u
check('Delta = r f\' - 2 f', D - (r * fp - 2 * f))
check('(r f)\' = u', sp.diff(r * f, r) - u)

# 1. Energy identity (E1): (k c bbar)' = r^2 f (mu r^2 - 2f)|b|^2/Delta^2 - r^2 |c|^2
check('(E1) energy identity',
      ddr(k * c * bb) - (r**2 * f * (mu * r**2 - 2 * f) * b * bb / D**2 - r**2 * c * cb))

# 2. Green identity for two solutions (here: the solution and the conjugate one)
#    d/dr [k (b1 c2 - c1 b2)] = (mu2 - mu1) rho b1 b2,  rho = r^4 f / Delta^2
check('Green identity', ddr(k * (b * cb - c * bb)) - (mub - mu) * (r**4 * f / D**2) * b * bb)

# 3. Monotone quantity: (J - k|b|^2/3)' = r^2|c + b/3|^2 + r^2 (2 Delta^2 + 18 f s r^2)|b|^2/(9 Delta^2),
#    with J' = 2 r^2 f^2 |b|^2/Delta^2 + r^2 |c|^2
Jp = 2 * r**2 * f**2 * b * bb / D**2 + r**2 * c * cb
check('monotone quantity J - k|b|^2/3',
      Jp - ddr(k * b * bb / 3)
      - (r**2 * (c + b / 3) * (cb + bb / 3) + r**2 * (2 * D**2 + 18 * f * s * r**2) * b * bb / (9 * D**2)))

# 4. Lemma Xi:  Xi = -Re(k c bbar) - k|b|^2/3 + (Re mu - 2 s) Im(k c bbar)/Im mu
#    Xi' = r^2 |c + b/3|^2 + (2/9) r^2 |b|^2
Rekcb = k * (c * bb + cb * b) / 2
Imkcb_over_Immu = k * (c * bb - cb * b) / (mu - mub)     # Im(X)/Im(mu) = (X - Xbar)/(mu - mubar)
Xi = -Rekcb - k * b * bb / 3 + ((mu + mub) / 2 - 2 * s) * Imkcb_over_Immu
check('Lemma Xi derivative', ddr(Xi) - (r**2 * (c + b / 3) * (cb + bb / 3) + sp.Rational(2, 9) * r**2 * b * bb))

# 4b. Xi = k G with G vanishing at r* when c = m_b b there: residue of Xi at r* is zero.
rs = sp.Rational(3, 2) * M
fs = f.subs(r, rs)
mb = (mu * rs**2 - 2 * fs) / 2
mbb = (mub * rs**2 - 2 * fs) / 2
G = (-(mb + mbb) / 2 - sp.Rational(1, 3) + ((mu + mub) / 2 - 2 * s) * (mb - mbb) / (mu - mub))
check('Xi regular at r* (G(r*) = f(r*) - 1/3 - s r*^2 for c = m_b b)', sp.simplify(G - (fs - sp.Rational(1, 3) - s * rs**2)))
check('f(r*) = 1/3 + s r*^2', fs - (sp.Rational(1, 3) + s * rs**2))

# 5. Riccati equation for m = c/b and the barriers
mm = sp.Symbol('mm')
riccati = (mu * r**2 - 2 * f) / (r * D) + mm * ((f + u) / (f * r) - 2 * (D + 1) / (r * D)) + D / (f * r) * mm**2
check('Riccati equation for m = c/b', (dc / b - (c / b) * db / b) - riccati.subs(mm, c / b))
check('barrier at m = -1/3: 9 f r Delta m\' = -[2 Delta^2 + 18 f s r^2 - 9 f mu r^2]',
      9 * f * r * D * riccati.subs(mm, -sp.Rational(1, 3)) + (2 * D**2 + 18 * f * s * r**2 - 9 * f * mu * r**2))
nn = sp.Symbol('nn')
n_eq = -((f + u) * nn + D) / (f * r) - nn * ((mu * r**2 - 2 * f) * nn - 2 * (D + 1)) / (r * D)
check('Riccati for n = b/c', (db / c - (b / c) * dc / c) - n_eq.subs(nn, b / c))
check('barrier at b = 0: n\' = -Delta/(f r) at n = 0', n_eq.subs(nn, 0) + D / (f * r))

# 6. Pole value m_p = -f/q, q = (u + 3f)/2 = r f'/2 + 2 f;  (m - m_p)' on m = m_p
q = (u + 3 * f) / 2
check('q = r f\'/2 + 2 f', q - (r * fp / 2 + 2 * f))
mp = -f / q
check('m_p + 1/3 = Delta/(6 q)', mp + sp.Rational(1, 3) - D / (6 * q))
check('(m - m_p)\' on m = m_p equals r[mu (u+3f)^2 - 24 f s u]/(Delta (u+3f)^2)',
      riccati.subs(mm, mp) - sp.diff(mp, r) - r * (mu * (u + 3 * f)**2 - 24 * f * s * u) / (D * (u + 3 * f)**2))

# 7. P formula of the second proof inside r*:  Im(mu W)|f + q m|^2/(R Im mu) = f + 3q|m|^2 - (q+3f) j + 6 f Re(mu) a1
x, y, p, t = sp.symbols('x y p t', real=True)       # m = x + i y, mu = p + i t
F_, Q_ = sp.symbols('F Q', positive=True)           # f(R), q(R)
m_c = x + sp.I * y
mu_c = p + sp.I * t
W_num = R * (1 + 3 * m_c) * (F_ + Q_ * sp.conjugate(m_c))   # W |f+qm|^2
lhs = sp.im(sp.expand(mu_c * W_num)) / (R * t)
a1 = y / t
j = p * a1 - x
P = F_ + 3 * Q_ * (x**2 + y**2) - (Q_ + 3 * F_) * j + 6 * F_ * p * a1
check('P formula for Im(mu W)', sp.simplify(lhs - P))
check('(3w-1)(qw-f) expansion', sp.expand((3 * x - 1) * (Q_ * x - F_)) - sp.expand(3 * Q_ * x**2 - (Q_ + 3 * F_) * x + F_))

# 8. Theorem A beyond r*: Im W |f+qm|^2/R = (3f - q) Im m ; Re W |f+qm|^2/R = f + (q+3f) Re m + 3q|m|^2
WW = (1 + 3 * m_c) * (F_ + Q_ * sp.conjugate(m_c))
check('Im W formula', sp.simplify(sp.im(sp.expand(WW)) - (3 * F_ - Q_) * y))
check('Re W formula', sp.simplify(sp.re(sp.expand(WW)) - (F_ + (Q_ + 3 * F_) * x + 3 * Q_ * (x**2 + y**2))))
check('3f - q = -Delta/2', 3 * f - q + D / 2)

# 9. Closed-form regular TT solution at mu = 0 (mass variation + radial diffeomorphism), normalised dm = 1
rh = sp.Symbol('r_h', positive=True)
mh = rh * (1 + s * rh**2)
fh = (1 + s * r**2 - mh / r)
Bc = (1 - 3 * s * rh**2) / (rh * (1 + 3 * s * rh**2)**2)
xi = (-Bc * (r**3 - rh**3) + 3 * rh**2 / (1 + 3 * s * rh**2)) / (3 * r**2)
b0 = 2 * sp.diff(xi, r) - xi * sp.diff(fh, r) / fh + 1 / (r * fh)
c0 = 2 * xi / r
uh = 1 + 3 * s * r**2
Dh = uh - 3 * fh
e1 = sp.diff(b0, r) + ((fh + uh) * b0 + Dh * c0) / (fh * r)
e2 = sp.diff(c0, r) - ((0 * r**2 - 2 * fh) * b0 - 2 * (Dh + 1) * c0) / (r * Dh)
check('closed-form mu = 0 solution: b-equation', e1)
check('closed-form mu = 0 solution: c-equation', e2)
# regular at the bolt with c = -b there: (b + c) * f is O(r - r_h) and b + c -> 0
bc_bolt = sp.limit(sp.simplify((b0 + c0)), r, rh)
check('closed-form mu = 0 solution: c = -b at the bolt', bc_bolt)
qh = (uh + 3 * fh) / 2
check('f b + q c = -(2B - 1/(r f))(r - r_h)(1 + s(r^2 + r r_h + r_h^2))/r',
      fh * b0 + qh * c0 + (2 * Bc - 1 / (r * fh)) * (r - rh) * (1 + s * (r**2 + r * rh + rh**2)) / r)
check('B = d ln(beta)/dm with beta = 4 pi r_h/(1 + 3 s r_h^2)',
      Bc - sp.diff(sp.log(4 * sp.pi * rh / (1 + 3 * s * rh**2)), rh) / sp.diff(mh, rh))
# flat space: b and m + 1/3 at mu = 0 in closed form (rho = r/r_h)
rho = sp.Symbol('rho', positive=True)
b_flat = sp.simplify(b0.subs(s, 0).subs(r, rho * rh))
check('flat b(r;0) = -2(rho^3 - 2rho^2 - 2rho + 6)/(3 r_h rho^3)',
      b_flat + 2 * (rho**3 - 2 * rho**2 - 2 * rho + 6) / (3 * rh * rho**3))
m_flat = sp.simplify((c0 / b0).subs(s, 0).subs(r, rho * rh))
check('flat m + 1/3 = 2(2rho - 3)(rho^2 + rho + 1)/(3(rho^3 - 2rho^2 - 2rho + 6))',
      m_flat + sp.Rational(1, 3) - 2 * (2 * rho - 3) * (rho**2 + rho + 1) / (3 * (rho**3 - 2 * rho**2 - 2 * rho + 6)))
cub = rho**3 - 2 * rho**2 - 2 * rho + 6
crit = [z for z in sp.solve(sp.diff(cub, rho), rho) if z.is_real and z > 1]
check('cubic positive on rho >= 1 (minimum at the critical point > 1)',
      0 if all(cub.subs(rho, z) > 0 for z in crit) and cub.subs(rho, 1) > 0 else 1)

# 10. Lemma W ingredients: d = m - m_b, m_b = (mu r^2 - 2f)/2.  On d = 0:  d' = Delta[(f+x)^2 - x]/(f r), x = -mu r^2/2
mb_r = (mu * r**2 - 2 * f) / 2
dprime_on_zero = riccati.subs(mm, mb_r) - sp.diff(mb_r, r)
xx = -mu * r**2 / 2
check('Lemma W: d\' on d = 0 equals Delta[(f+x)^2 - x]/(f r)', dprime_on_zero - D * ((f + xx)**2 - xx) / (f * r))

# 11. h_c: slice condition, trace, and G_lambda h_c (general n, Einstein background, radial phi)
nS, lam, kap, L = sp.symbols('n lambda kappa L')
c0_ = (1 + lam) * L - kap
A, Bq = c0_, (1 + nS * lam)
# div(A phi g + B Hess phi) = [A + B(kappa - L)] grad phi ; lam * grad(tr) with tr = n A phi - B L phi
check('h_c on the slice', (A + Bq * (kap - L)) + lam * (nS * A - Bq * L))
check('trace of h_c = [(n-1)L - n kappa] phi', (nS * A - Bq * L) - ((nS - 1) * L - nS * kap))
check('G_lambda h_c: coefficient of phi g = (1+n lam)(L - kappa)', A + lam * (nS * A - Bq * L) - (1 + nS * lam) * (L - kap))
# eigenvalue mu(L) and the exceptional value
sig = -(1 + nS * lam) / (nS - 2)
mu_of_L = -(nS - 2) * c0_ / (1 + nS * lam)
check('L = (kappa + mu sigma)/(1 + lam) inverts mu(L)', sp.simplify((kap + mu_of_L * sig) / (1 + lam) - L))
Lex = nS * kap / (nS - 1)
check('exceptional mu = -kappa (n-2)/(n-1)', sp.simplify(mu_of_L.subs(L, Lex) + kap * (nS - 2) / (nS - 1)))

# 12. Wall determinant: with a_T = -b - 2c, c_T = c (n = 4),
#     -(mu/2)(c_T - a_T) phi + phi'[(f'/2) c_T - (f/R) a_T] = -(mu/2)(b+3c) phi + phi'(f b + q c)/R
ph, php = sp.symbols('phi phip')
FR, FpR = sp.symbols('F Fp')
aT, cT = -b - 2 * c, c
lhs = -(mu / 2) * (cT - aT) * ph + php * ((FpR / 2) * cT - (FR / R) * aT)
qR = R * FpR / 2 + 2 * FR
check('wall determinant in (b, c)', lhs - (-(mu / 2) * (b + 3 * c) * ph + php * (FR * b + qR * c) / R))

# 13. Root condition in Z-form (mu < 0): m + 1/3 = x (q - 3f)/(3(3R + x q)) on -W = x
xl = sp.Symbol('x_l', positive=True)
m_root = sp.solve(sp.Eq(-R * (1 + 3 * mm) / (F_ + Q_ * mm), xl), mm)[0]
check('Z-form of the root condition', sp.simplify(m_root + sp.Rational(1, 3) - xl * (Q_ - 3 * F_) / (3 * (3 * R + xl * Q_))))

npass = sum(1 for _, ok in results if ok)
print(f'{npass} passed, {len(results) - npass} failed')
