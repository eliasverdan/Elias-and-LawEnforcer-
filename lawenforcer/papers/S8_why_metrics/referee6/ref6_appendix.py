# Referee 6, item (f),(h): Proposition wn:prop:U, independent exact check (sympy).  py -3.11 ref6_appendix.py
# Own conventions: orthonormal frame, eta = diag(1,-1,-1,-1); h in Sym^2 V_1 as a symmetric 4x4 matrix of
# covariant components; basis E_ij (i<=j).  Nothing is imported from app_check.py.
import sympy as sp

ok_all = True
def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + name + ('   ' + extra if extra else ''))

eta = sp.diag(1, -1, -1, -1)            # g_{mu nu}; g^{-1} = eta as well
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Eb(i, j):
    m = sp.zeros(4, 4)
    m[i, j] = 1; m[j, i] = 1
    return m
basis = [Eb(i, j) for (i, j) in idx]
def vec(h):                              # coordinates in the basis
    return sp.Matrix([h[i, j] for (i, j) in idx])
def op(f):                               # matrix of a linear map f on Sym^2
    return sp.Matrix.hstack(*[vec(f(b)) for b in basis])

k = sp.Matrix(sp.symbols('k0:4'))        # covariant components k_mu
ku = eta * k                             # k^mu
s = (k.T * eta * k)[0]
tr = lambda h: (eta * h).trace()
ik = lambda h: h * ku                    # (i_k h)_nu = k^mu h_{mu nu}
hkk = lambda h: (ku.T * h * ku)[0]
odot = lambda a, b: a * b.T + b * a.T
kk = k * k.T

Phi = [None,
       op(lambda h: s * h),
       op(lambda h: s * tr(h) * eta),
       op(lambda h: odot(k, ik(h))),
       op(lambda h: tr(h) * kk),
       op(lambda h: hkk(h) * eta)]
Psi = op(lambda h: hkk(h) * kk)
PidD = op(lambda h: odot(k, ik(h) - sp.Rational(1, 2) * tr(h) * k))
Z = sp.zeros(10, 10)
report('Pi_dD = Phi_3 - Phi_4', (PidD - Phi[3] + Phi[4]).expand() == Z)

# --- covariance of Phi_i under so(1,3): d/dt Phi(exp(tX)k) = [rho(X), Phi(k)]
def gen(a, b):                            # generator on covectors: (X k)_mu
    X = sp.zeros(4, 4)
    X[a, b] = eta[b, b]; X[b, a] = -eta[a, a]
    return X
gens = [gen(a, b) for a in range(4) for b in range(a + 1, 4)]
okc = True
for X in gens:
    # check X preserves eta^{-1}: X eta + eta X^T = 0
    assert (X * eta + eta * X.T) == sp.zeros(4, 4)
    rho = op(lambda h: X * h + h * X.T)
    dk = X * k
    for i in range(1, 6):
        dPhi = sum((Phi[i].diff(k[m]) * dk[m] for m in range(4)), Z)
        okc &= ((dPhi - (rho * Phi[i] - Phi[i] * rho)).expand() == Z)
report('Phi_1..Phi_5 are Lorentz covariant (six generators, symbolic k)', okc)

# --- multiplication table (ii)
table = {
 (1,1):{1:1},(1,2):{2:1},(1,3):{3:1},(1,4):{4:1},(1,5):{5:1},
 (2,1):{2:1},(2,2):{2:4},(2,3):{5:2},(2,4):{2:1},(2,5):{5:4},
 (3,1):{3:1},(3,2):{4:2},(3,3):{3:1,'P':2},(3,4):{4:2},(3,5):{'P':2},
 (4,1):{4:1},(4,2):{4:4},(4,3):{'P':2},(4,4):{4:1},(4,5):{'P':4},
 (5,1):{5:1},(5,2):{2:1},(5,3):{5:2},(5,4):{2:1},(5,5):{5:1}}
okt = True; bad = []
for (i, j), rhs in table.items():
    R = Z
    for key, c in rhs.items():
        R = R + (c * Psi if key == 'P' else c * s * Phi[key])
    if (Phi[i] * Phi[j] - R).expand() != Z:
        okt = False; bad.append((i, j))
report('all 25 products Phi_i Phi_j as in Lemma app:lem:basis(ii)', okt, str(bad))

# --- independence of s*Phi_i and Psi (degree four), and of Phi_i
kv = {k[0]: 2, k[1]: 1, k[2]: 0, k[3]: 0}       # s = 3
M6 = sp.Matrix.hstack(*[(s * Phi[i]).subs(kv).reshape(100, 1) for i in range(1, 6)] + [Psi.subs(kv).reshape(100, 1)])
report('s*Phi_1..5 and Psi independent at a k with s != 0', M6.rank() == 6)

# --- dimension of the space of covariant degree-two polynomials: solve covariance on a general quadratic polynomial
# unknown: Pi(k) = sum_{m<=n} k_m k_n A_mn, A_mn 10x10; covariance under the six generators (linear equations)
import itertools
mons = [(m, n) for m in range(4) for n in range(m, 4)]
unk = sp.symbols('a0:%d' % (10 * 100))
A = {mn: sp.Matrix(10, 10, unk[100 * t:100 * (t + 1)]) for t, mn in enumerate(mons)}
Pi_gen = sum((k[m] * k[n] * A[(m, n)] for (m, n) in mons), Z)
eqs = []
for X in gens:
    rho = op(lambda h: X * h + h * X.T)
    dk = X * k
    dPi = sum((Pi_gen.diff(k[m]) * dk[m] for m in range(4)), Z)
    Dm = (dPi - (rho * Pi_gen - Pi_gen * rho)).expand()
    for ent in Dm:
        if ent != 0:
            eqs.extend(sp.Poly(ent, *k).coeffs())
Mlin, _ = sp.linear_eq_to_matrix(eqs, list(unk))
import numpy as np
rk = np.linalg.matrix_rank(np.array(Mlin.tolist(), dtype=float))
report('dim of covariant degree-two polynomials in End(Sym^2 V_1) = 5 (float rank of exact integer system)', 1000 - rk == 5, f'nullity {1000 - rk}')

# --- the system Pi^2 = s Pi
c = sp.symbols('c1:6')
Pi = sum((c[i - 1] * Phi[i] for i in range(1, 6)), Z)
# expand Pi^2 - s Pi in terms of s*Phi_i and Psi using the (verified) table
coef = {i: -c[i - 1] for i in range(1, 6)}; coef['P'] = 0
for (i, j), rhs in table.items():
    for key, cc in rhs.items():
        coef[key] = coef[key] + cc * c[i - 1] * c[j - 1]
paper = [c[0]**2 - c[0],
         2*c[0]*c[1] + 4*c[1]**2 + c[1]*c[3] + c[1]*c[4] + c[3]*c[4] - c[1],
         2*c[0]*c[2] + c[2]**2 - c[2],
         2*c[0]*c[3] + 2*c[1]*c[2] + 2*c[2]*c[3] + 4*c[1]*c[3] + c[3]**2 - c[3],
         2*c[0]*c[4] + 2*c[1]*c[2] + 4*c[1]*c[4] + 2*c[2]*c[4] + c[4]**2 - c[4],
         c[2]**2 + c[2]*c[3] + c[2]*c[4] + 2*c[3]*c[4]]
mine = [coef[1], coef[2], coef[3], coef[4], coef[5], sp.Rational(1, 2) * coef['P']]
report('system (app:eq:system) = coefficients of s*Phi_i and Psi in Pi^2 - s Pi', all(sp.expand(a - b) == 0 for a, b in zip(paper, mine)),
       str([sp.expand(a - b) for a, b in zip(paper, mine)]))
# direct check without the table, at symbolic k
D = (Pi * Pi - s * Pi).expand()
R = sum((mine[i - 1] * s * Phi[i] for i in range(1, 6)), Z) + 2 * mine[5] * Psi
report('Pi^2 - s Pi = sum (eq_i) s Phi_i + 2 (eq_6) Psi as a matrix identity (symbolic k, c)', (D - R).expand() == Z)

trace_formula = sp.simplify(Pi.trace() / s - (10*c[0] + 4*c[1] + 5*c[2] + c[3] + c[4]))
report('tr Pi / s = 10c1+4c2+5c3+c4+c5', trace_formula == 0)

# --- solution set with generic rank four: Groebner, and direct solve
G1 = sp.groebner(paper + [10*c[0] + 4*c[1] + 5*c[2] + c[3] + c[4] - 4], *c, order='lex')
G2 = sp.groebner([c[0], c[2] - 1, 2*c[1] - c[3]*c[4], (2*c[3] + 1)*(2*c[4] + 1) + 1], *c, order='lex')
report('ideal(system, tr = 4s) == ideal(c1, c3-1, 2c2-c4c5, (2c4+1)(2c5+1)+1)', set(G1.exprs) == set(G2.exprs), str(G1.exprs))
beta = sp.symbols('beta', nonzero=True)
fam = {c[0]: 0, c[1]: -(beta**2 - 1) / (8 * beta), c[2]: 1, c[3]: -(beta + 1) / (2 * beta), c[4]: (beta - 1) / 2}
report('family (app:eq:family) solves the system', all(sp.simplify(e.subs(fam)) == 0 for e in paper))
# ranks that occur: for each total rank r, is the ideal (system, trace = r) proper?
occ = []
for r in range(11):
    Gr = sp.groebner(paper + [10*c[0] + 4*c[1] + 5*c[2] + c[3] + c[4] - r], *c, order='lex')
    if Gr.exprs != [1]:
        occ.append(r)
report('generic ranks with solutions: 0,1,4,6,9,10', occ == [0, 1, 4, 6, 9, 10], str(occ))

# --- E_beta conjugation
Ebeta = op(lambda h: h + (beta - 1) / 4 * tr(h) * eta)
Pib = sum((fam[c[i - 1]] * Phi[i] for i in range(1, 6)), Z)
report('E_beta Pi_dD E_beta^{-1} = Pi_beta (symbolic k, beta)', (Ebeta * PidD * Ebeta.inv() - Pib).applyfunc(sp.simplify) == Z)

# --- rank four for every k != 0: Pi_dD = (xi -> k odot xi) o (h -> i_k h - tr(h) k/2); adjoint identity
xi = sp.Matrix(sp.symbols('x0:4'))
Hs = sp.Matrix(4, 4, lambda i, j: sp.Symbol('h%d%d' % (min(i, j), max(i, j))))
def Gl(lam, h1, h2): return (eta * h1 * eta * h2).trace() + lam * tr(h1) * tr(h2)
lhs = Gl(sp.Rational(-1, 2), Hs, odot(k, xi))
rhs = 2 * ((ik(Hs) - sp.Rational(1, 2) * tr(Hs) * k).T * eta * xi)[0]
report('G_{-1/2}(h, k odot xi) = 2 < i_k h - tr(h) k/2, xi >', sp.expand(lhs - rhs) == 0)
knull = {k[0]: 1, k[1]: 0, k[2]: 0, k[3]: 1}
okr = True
for b in (1, -1, 2, sp.Rational(1, 3), sp.Rational(-5, 2), 7):
    Mb = Pib.subs(beta, b)
    okr &= Mb.subs(knull).rank() == 4 and Mb.subs({k[0]: 3, k[1]: 1, k[2]: -2, k[3]: 5}).rank() == 4
    # image at null k equals E_b(k odot V_1)
    kn = k.subs(knull)
    plane = sp.Matrix.hstack(*[vec((odot(kn, sp.eye(4)[:, m]) + (sp.Rational(b) - 1) / 4 * tr(odot(kn, sp.eye(4)[:, m])) * eta)) for m in range(4)])
    okr &= sp.Matrix.hstack(Mb.subs(knull), plane).rank() == 4 and plane.rank() == 4
report('Pi_beta has rank four at null and non-null k; image at null k is E_beta(k odot V_1) (six beta)', okr)

# --- symmetry of B Pi
a, b = sp.symbols('a b')
Bm = sp.Matrix(10, 10, lambda i, j: a * (eta * basis[i] * eta * basis[j]).trace() + b * tr(basis[i]) * tr(basis[j]))
report('B nondegenerate iff a != 0 and a+4b != 0', sp.factor(Bm.det()).as_independent(a, b)[1].equals(sp.factor(Bm.det()).as_independent(a, b)[1]) and
       set(sp.roots(sp.Poly(Bm.det().subs(a, 1), b)).keys()) == {sp.Rational(-1, 4)} and Bm.det().subs(a, 0) == 0, str(sp.factor(Bm.det())))
BP = Bm * Pi
anti = (BP - BP.T).expand()
# claimed: coefficient * ( tr(h) h'(k,k) - tr(h') h(k,k) )
trv = sp.Matrix([tr(x) for x in basis]); hkv = sp.Matrix([hkk(x) for x in basis])
claim = (2*b*c[2] - a*c[3] + (a + 4*b)*c[4]) * (trv * hkv.T - hkv * trv.T)
report('B Pi - (B Pi)^T = (2b c3 - a c4 + (a+4b) c5)(tr h h\'(k,k) - tr h\' h(k,k))', (anti - claim).expand() == Z)
fac = sp.simplify((2*b*c[2] - a*c[3] + (a + 4*b)*c[4]).subs(fam) - (a*(1 + beta**2) + 4*b*beta**2) / (2*beta))
report('on the family the factor is (a(1+beta^2)+4b beta^2)/(2 beta)', fac == 0)
pull = (Ebeta.T * Bm * Ebeta)
G_half = sp.Matrix(10, 10, lambda i, j: Gl(sp.Rational(-1, 2), basis[i], basis[j]))
diff = (pull - a * G_half).applyfunc(sp.expand)
# diff must be (1/4)(beta^2 (a+4b) + a) tr tr
report('B(E_beta.,E_beta.) - a G_{-1/2} = (1/4)(beta^2(a+4b)+a) tr(h)tr(h\')', (diff - sp.Rational(1, 4) * (beta**2 * (a + 4*b) + a) * trv * trv.T).applyfunc(sp.expand) == Z)

# --- Remark app:rem:two
lam = sp.symbols('lam')
report('(app:eq:sym) for B = a G_lam: beta^2 = -1/(1+4 lam)', sp.simplify(sp.solve(beta**2 * (1 + 4*lam) + 1, lam)[0] - (-(1 + beta**2) / (4 * beta**2))) == 0)
Em1 = Ebeta.subs(beta, -1)
report('Pi_{-beta} = E_{-1} Pi_beta E_{-1}, and E_{-1} is an isometry of every G_lam',
       (Em1 * Pib * Em1 - Pib.subs(beta, -beta)).applyfunc(sp.simplify) == Z and
       (Em1.T * Bm * Em1 - Bm).expand() == Z)
Pim1 = op(lambda h: odot(k, ik(h)) - hkk(h) * eta)
report('Pi_{-1} h = k odot i_k h - h(k,k) g, and it differs from Pi_dD', (Pib.subs(beta, -1) - Pim1).expand() == Z and (Pim1 - PidD).expand() != Z)
# which E_beta commute with Pi_dD: only beta = 1
report('E_beta Pi_dD E_beta^{-1} = Pi_dD only for beta = 1', sp.solve([sp.Eq(fam[c[4]], 0)], beta) == {beta: 1} or sp.solve(fam[c[4]], beta) == [1])

# --- (h): G_lam with lam < -1/4 is the pull-back of G_{-1/2}; both structures have B-null on-shell planes
okh = True
for lv in (sp.Rational(-1, 2), sp.Rational(-1, 3), sp.Integer(-1), sp.Rational(-13, 50)):   # sp.Integer: a Python -1 made beta a float
    b2 = -1 / (1 + 4 * lv); bv = sp.sqrt(b2)
    for sg in (1, -1):
        Eb_ = Ebeta.subs(beta, sg * bv)
        Gm = Bm.subs({a: 1, b: lv})
        okh &= (Eb_.T * Gm * Eb_ - G_half).applyfunc(sp.simplify) == Z
        Pn = Pib.subs(beta, sg * bv).subs(knull)
        okh &= (Pn.T * Gm * Pn).applyfunc(sp.simplify) == Z                  # image null
        okh &= ((Gm * Pib.subs(beta, sg * bv)) - (Gm * Pib.subs(beta, sg * bv)).T).applyfunc(sp.simplify) == Z
report('(h) G_lam o E_beta = G_{-1/2} for beta^2 = -1/(1+4 lam); Pi_{+-beta} are Feynman structures for G_lam with null image', okh)

# --- block formulas (iii) at a numeric k with s != 0
kvv = {k[0]: 2, k[1]: 1, k[2]: 0, k[3]: 0}; sv = s.subs(kvv); kn = k.subs(kvv)
Pin = Pi.subs(kvv)
gv = vec(eta); kkv = vec(kn * kn.T) / sv
img_g = Pin * gv; img_kk = Pin * kkv
C = sp.Matrix([[c[0] + 4*c[1] + c[4], c[1] + c[4]], [2*c[2] + 4*c[3], c[0] + 2*c[2] + c[3]]])
report('block C on Z_0 in the basis (g, k k/s)', (img_g - sv * (C[0, 0] * gv + C[1, 0] * kkv)).expand() == sp.zeros(10, 1) and
       (img_kk - sv * (C[0, 1] * gv + C[1, 1] * kkv)).expand() == sp.zeros(10, 1))
x1 = sp.Matrix([1, -2, 5, 7])            # <k,x1> = 2*1 - 1*(-2)*(-1)... compute and fix
x1 = sp.Matrix([1, 2, 5, 7])             # <k,x> = 2*1 - 1*2 = 0
assert (kn.T * eta * x1)[0] == 0
z1 = vec(odot(kn, x1))
report('Pi = s(c1+c3) on Z_1', (Pin * z1 - sv * (c[0] + c[2]) * z1).expand() == sp.zeros(10, 1))
# Z_2: i_k h = 0, tr h = 0
hz = sp.Matrix(4, 4, lambda i, j: sp.Symbol('z%d%d' % (min(i, j), max(i, j))))
sol = sp.solve(list(hz * (eta * kn)) + [tr(hz)], list(hz.free_symbols), dict=True)[0]
hz2 = hz.subs(sol); free = list(hz2.free_symbols)
report('dim Z_2 = 5 and Pi = s c1 on Z_2', len(free) == 5 and all((Pin * vec(hz2.diff(f)) - sv * c[0] * vec(hz2.diff(f))).expand() == sp.zeros(10, 1) for f in free))

print('\nALL PASS' if ok_all else '\nSOME FAIL')
