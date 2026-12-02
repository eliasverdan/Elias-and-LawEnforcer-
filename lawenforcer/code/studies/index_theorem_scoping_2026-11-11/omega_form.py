"""The criterion as one functional (n = 4):
     Omega(r) = 2 r^3 f^2 |b+3c|^2/Delta^2 - J(r) + 3 k |c|^2,   J' = 2 r^2 f^2 |b|^2/Delta^2 + r^2 |c|^2,  k = r^3 f/Delta,
   Im(mu W) > 0  <=>  Omega(R) > 0   (any R != r*, any mu with Im mu > 0).
   Compute Omega' as a Hermitian form in (b, c) and print its entries."""
import sympy as sp

r, s, f, mr, mi = sp.symbols('r s f mu_r mu_i', real=True)
b1, b2, c1, c2 = sp.symbols('b1 b2 c1 c2', real=True)
m = sp.Symbol('m', real=True)
# f as a function: f' = p/r with p = u - f, u = 1 + 3 s r^2
u = 1 + 3 * s * r**2
D = u - 3 * f
p = u - f
fp = p / r
mu = mr + sp.I * mi
b = b1 + sp.I * b2
c = c1 + sp.I * c2
bp = -((f + u) * b + D * c) / (f * r)
cp = ((mu * r**2 - 2 * f) * b - 2 * (D + 1) * c) / (r * D)


def ddr(expr):
    """total r-derivative along solutions; f treated as a symbol with f' = fp"""
    out = sp.diff(expr, r) + sp.diff(expr, f) * fp
    for (v, vp) in ((b1, sp.re(bp)), (b2, sp.im(bp)), (c1, sp.re(cp)), (c2, sp.im(cp))):
        out += sp.diff(expr, v) * vp
    return out


bp_re, bp_im = sp.re(sp.expand(bp)), sp.im(sp.expand(bp))
cp_re, cp_im = sp.re(sp.expand(cp)), sp.im(sp.expand(cp))


def ddr2(expr):
    out = sp.diff(expr, r) + sp.diff(expr, f) * fp
    out += sp.diff(expr, b1) * bp_re + sp.diff(expr, b2) * bp_im + sp.diff(expr, c1) * cp_re + sp.diff(expr, c2) * cp_im
    return out


k = r**3 * f / D
beta2 = (b1 + 3 * c1)**2 + (b2 + 3 * c2)**2
bb = b1**2 + b2**2
cc = c1**2 + c2**2
local = 2 * r**3 * f**2 * beta2 / D**2 + 3 * k * cc
Om_p = sp.simplify(ddr2(local) - (2 * r**2 * f**2 * bb / D**2 + r**2 * cc))
Om_p = sp.expand(sp.simplify(Om_p))
# Hermitian form: coefficients of |b|^2, |c|^2, Re(b conj c) = b1 c1 + b2 c2, Im(b conj c) = b2 c1 - b1 c2
cbb = sp.factor(sp.simplify(Om_p.coeff(b1, 2).subs({c1: 0, c2: 0, b2: 0})))
ccc = sp.factor(sp.simplify(Om_p.coeff(c1, 2).subs({b1: 0, b2: 0, c2: 0})))
cre = sp.factor(sp.simplify(Om_p.coeff(b1, 1).coeff(c1, 1)))
cim = sp.factor(sp.simplify(Om_p.coeff(b2, 1).coeff(c1, 1) - cre * 0))
check = sp.simplify(Om_p - (cbb * bb + ccc * cc + cre * (b1 * c1 + b2 * c2) + cim * (b2 * c1 - b1 * c2)))
print('residual of the decomposition:', check)
print('|b|^2      :', cbb)
print('|c|^2      :', ccc)
print('Re(b c*)   :', cre)
print('Im(b c*)   :', cim)
# in terms of Delta: substitute f = (u - Delta)/3
Ds = sp.Symbol('Delta', real=True)
for name, e in (('|b|^2', cbb), ('|c|^2', ccc), ('Re', cre), ('Im', cim)):
    print(name, ' in (u, Delta):', sp.factor(sp.simplify(e.subs(f, (u - Ds) / 3))))
