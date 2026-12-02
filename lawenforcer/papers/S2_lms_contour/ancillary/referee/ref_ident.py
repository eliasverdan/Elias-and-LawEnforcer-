"""Referee: independent recomputation of the identities used in S2's proofs (complex solutions treated via
independent symbols for b, c, conj(b), conj(c))."""
import sympy as sp
r, s, m = sp.symbols('r s m', real=True)
mu1, mu2 = sp.symbols('mu1 mu2')
f = 1 + s*r**2 - m/r
u = sp.diff(r*f, r)
D = r*sp.diff(f, r) - 2*f
q = r*sp.diff(f, r)/2 + 2*f
print('u = 1+3sr^2:', sp.simplify(u - (1 + 3*s*r**2)), ' Delta=3m/r-2:', sp.simplify(D - (3*m/r - 2)),
      ' q=(u+3f)/2:', sp.simplify(q - (u + 3*f)/2))
def sysrhs(b, c, mu):
    return -((f + u)*b + D*c)/(f*r), ((mu*r**2 - 2*f)*b - 2*(D + 1)*c)/(r*D)
k = r**3*f/D
# two solutions with params mu1 (b1,c1) and mu2 (b2,c2)
b1, c1, b2, c2 = sp.symbols('b1 c1 b2 c2')
b1p, c1p = sysrhs(b1, c1, mu1)
b2p, c2p = sysrhs(b2, c2, mu2)
def d(expr):  # total r-derivative along the two flows
    return sp.diff(expr, r) + sp.diff(expr, b1)*b1p + sp.diff(expr, c1)*c1p + sp.diff(expr, b2)*b2p + sp.diff(expr, c2)*c2p
# Green identity
G = k*(b1*c2 - c1*b2)
print('Green:', sp.simplify(d(G) - (mu2 - mu1)*r**4*f/D**2*b1*b2))
# Energy identity: second solution = conjugate (mu2 = conj mu1); (k c1 conj b1)' with b2 = conj b1
E1 = k*c1*b2
print('E1:', sp.simplify(d(E1) - (r**2*f*(mu1*r**2 - 2*f)/D**2*b1*b2 - r**2*c1*c2)))
# monotone: J' = 2 r^2 f^2 |b|^2/D^2 + r^2 |c|^2 ; (J - k|b|^2/3)'
Jp = 2*r**2*f**2*b1*b2/D**2 + r**2*c1*c2
mono = Jp - d(k*b1*b2/3)
target = r**2*(c1 + b1/3)*(c2 + b2/3) + r**2*(2*D**2 + 18*f*s*r**2)/(9*D**2)*b1*b2
print('mono:', sp.simplify(mono - target))
# Xi: with mu1 = x+iy, mu2 = x-iy ; Re(k c bbar) = (k c1 b2 + k c2 b1)/2 ; Im = (k c1 b2 - k c2 b1)/(2i)
x, y = sp.symbols('x y', real=True)
ReK = (k*c1*b2 + k*c2*b1)/2
ImK = (k*c1*b2 - k*c2*b1)/(2*sp.I)
Xi = -ReK - k*b1*b2/3 + (x - 2*s)*ImK/y
dXi = d(Xi).subs({mu1: x + sp.I*y, mu2: x - sp.I*y})
print('Xi\':', sp.simplify(dXi - (r**2*(c1 + b1/3)*(c2 + b2/3) + sp.Rational(2, 9)*r**2*b1*b2)))
# Xi regular at r*: G at c = m_b b
rs = 3*m/2
mb1 = ((x + sp.I*y)*rs**2 - 2*f.subs(r, rs))/2
Gs = (Xi/k).subs(r, rs).subs({c1: mb1*b1, c2: sp.conjugate(mb1)*b2}).subs(sp.conjugate(x), x).subs(sp.conjugate(y), y)
print('G(r*)=0:', sp.simplify(sp.expand(Gs)))
# Riccati for M = c/b and barriers
M, Mu = sp.symbols('M mu')
bp, cp = sysrhs(1, M, Mu)   # b = 1 scaling: m' = c'/b - m b'/b
Mp = cp - M*bp
ric = (Mu*r**2 - 2*f)/(r*D) + M*((f + u)/(f*r) - 2*(D + 1)/(r*D)) + D/(f*r)*M**2
print('Riccati:', sp.simplify(Mp - ric))
print('barrier -1/3:', sp.simplify(9*f*r*D*Mp.subs(M, -sp.Rational(1, 3)) + (2*D**2 + 18*f*s*r**2 - 9*f*Mu*r**2)))
mp_ = -f/q
mpd = sp.simplify(Mp.subs(M, mp_) - sp.diff(mp_, r))
print('(m-m_p)\' on m_p:', sp.simplify(mpd - r*(Mu*(u + 3*f)**2 - 24*f*s*u)/(D*(u + 3*f)**2)))
print('m_p+1/3 = Delta/(6q):', sp.simplify(mp_ + sp.Rational(1, 3) - D/(6*q)))
# Lemma W d' on d=0
xx = sp.symbols('xx')
mbr = (Mu*r**2 - 2*f)/2
dprime = sp.simplify(Mp.subs(M, mbr) - sp.diff(mbr, r))
print('Lemma W d\':', sp.simplify((dprime - D*((f + xx)**2 - xx)/(f*r)).subs(xx, -Mu*r**2/2)))
# n-flow: n = b/c
N_ = sp.symbols('N')
bpn, cpn = sysrhs(N_, 1, Mu)
Np = bpn - N_*cpn
E_ = -Mu*r**2 + 2*f
nflow = -D/(f*r) + (-N_)*r*sp.diff(f, r)/(f*r) + (-N_)/(r*(-D))*(2 - E_*(-N_))
print('n-flow (n<0, D<0 form):', sp.simplify(Np - nflow))
# Im W, Re W, P with m = mu a1 - j
mR, mI = sp.symbols('mR mI', real=True)
mm_ = mR + sp.I*mI
num = (1 + 3*mm_)*(f + q*sp.conjugate(mm_))
print('ImW:', sp.simplify(sp.im(sp.expand(num)) - (3*f - q)*mI), ' 3f-q=-D/2:', sp.simplify(3*f - q + D/2))
print('ReW:', sp.simplify(sp.re(sp.expand(num)) - (f + (q + 3*f)*mR + 3*q*(mR**2 + mI**2))))
a1, j = sp.symbols('a1 j', real=True)
mmu = (x + sp.I*y)*a1 - j
Pexpr = sp.im(sp.expand((x + sp.I*y)*(1 + 3*mmu)*(f + q*sp.conjugate(mmu))))/y
Pt = f + 3*q*sp.expand(mmu*sp.conjugate(mmu)) - (q + 3*f)*j + 6*f*x*a1
print('P:', sp.simplify(sp.expand(Pexpr - Pt)))
# Z-form
xl, R = sp.symbols('x_lambda R', positive=True)
msol = sp.solve(sp.Eq(-R*(1 + 3*M)/(f + q*M), xl), M)[0]
Zf = sp.simplify((msol + sp.Rational(1, 3))/(Mu - 2*s))
print('Z-form:', sp.simplify((Zf - xl*(-D)/(6*(3*R + xl*q)*(2*s - Mu))).subs(r, R)))
