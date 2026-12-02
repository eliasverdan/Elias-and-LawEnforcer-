"""Referee checks for Test RV, part 1 (exact, sympy). Independent of wn_check.py / rv_check.py.
Run: py -3.11 ref_rv_exact.py > ref_rv_exact_output.txt

(1) de Donder: N B^-1 N = k^2 N with B = G_{-1/2}; K = k^2 B - N kills k(.)xi and equals the Fierz-Pauli symbol.
(2) ALL covariant degree-2 projector structures on Sym^2 V (Pi^2 = k^2 Pi), every generic rank, exactly.
(3) Maxwell and Kalb-Ramond structures; rank drop; norm of k^l; Maxwell + KR signature and quotient.
"""
import itertools
import sympy as sp

eta = sp.diag(-1, 1, 1, 1)
k = sp.Matrix(sp.symbols('k0:4', real=True))
k2 = (k.T * eta * k)[0]
kl = eta * k                      # we treat fields with lower indices; k_mu = k, k^mu = eta k
FAILS = []
def check(name, cond, info=''):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name} {info}", flush=True)
    if not cond:
        FAILS.append(name)

# ---------------------------------------------------------------- Sym^2 V, coordinates h_{mu nu}, mu <= nu
pairs = [(i, j) for i in range(4) for j in range(i, 4)]
def to_vec(h):
    return sp.Matrix([h[i, j] for i, j in pairs])
def from_vec(v):
    h = sp.zeros(4, 4)
    for c, (i, j) in enumerate(pairs):
        h[i, j] = v[c]; h[j, i] = v[c]
    return h
def op_matrix(f):
    """10x10 matrix of a linear map f on symmetric h"""
    cols = []
    for c in range(10):
        e = sp.zeros(10, 1); e[c] = 1
        cols.append(to_vec(f(from_vec(e))))
    return sp.Matrix.hstack(*cols)
def form_matrix(f):
    return sp.Matrix(10, 10, lambda a, b: f(from_vec(sp.eye(10)[:, a]), from_vec(sp.eye(10)[:, b])))

ei = eta                       # eta^{-1} = eta numerically
tr = lambda h: (ei * h).trace()
kup = ei * k                   # k^mu
def sym(a, b):                 # a (.) b = a b^T + b a^T
    return a * b.T + b * a.T
# five covariant quadratic maps on Sym^2
O1 = op_matrix(lambda h: k2 * h)
O2 = op_matrix(lambda h: k2 * eta * tr(h))
O3 = op_matrix(lambda h: k * k.T * tr(h))
O4 = op_matrix(lambda h: eta * (kup.T * h * kup)[0])
O5 = op_matrix(lambda h: sym(k, h * kup))
OPS = [O1, O2, O3, O4, O5]

def G(lam):
    return form_matrix(lambda h, hp: (ei * h * ei * hp).trace() + lam * tr(h) * tr(hp))

print("=== (1) de Donder / Fierz-Pauli")
B = G(sp.Rational(-1, 2))
# de Donder: F_mu = k^nu h_{mu nu} - 1/2 k_mu tr h ; N(h,h') = 2 F.F'  (normalisation fixed by N = k^2 B on gauge directions)
Fmat = sp.Matrix.hstack(*[(from_vec(sp.eye(10)[:, c]) * kup - sp.Rational(1, 2) * k * tr(from_vec(sp.eye(10)[:, c]))) for c in range(10)])
N = sp.simplify(2 * Fmat.T * ei * Fmat)
Binv = B.inv()
check("N B^-1 N = k^2 N (de Donder, B = G_{-1/2})", sp.simplify(N * Binv * N - k2 * N) == sp.zeros(10, 10))
Pi_dD = sp.simplify(Binv * N)
check("Pi = B^-1 N satisfies Pi^2 = k^2 Pi", sp.simplify(Pi_dD * Pi_dD - k2 * Pi_dD) == sp.zeros(10, 10))
# Pi_dD h = k (.) (h k - 1/2 k tr h) ?
Pi_formula = O5 - O3
check("Pi_dD h = k(.)(h.k - 1/2 k tr h) = O5 - O3", sp.simplify(Pi_dD - Pi_formula) == sp.zeros(10, 10))
K = sp.simplify(k2 * B - N)
xi = sp.Matrix(sp.symbols('x0:4'))
check("K kills k(.)xi", sp.simplify(K * to_vec(sym(k, xi))) == sp.zeros(10, 1))
# Fierz-Pauli symbol built independently: L = -1/2 dh.dh + d.h.d.h - d.h.d tr h + 1/2 d trh d trh  (mostly-plus), symbol up to overall sign/scale
def FP(h, hp):
    t1 = k2 * (ei * h * ei * hp).trace()
    t2 = ((h * kup).T * ei * (hp * kup))[0]
    t3 = (kup.T * h * kup)[0] * tr(hp) + (kup.T * hp * kup)[0] * tr(h)
    t4 = k2 * tr(h) * tr(hp)
    return t1 - 2 * t2 + t3 - t4
KFP = form_matrix(FP)
check("K = k^2 G_{-1/2} - N equals the Fierz-Pauli symbol (same normalisation)", sp.simplify(K - KFP) == sp.zeros(10, 10))
numk = {k[0]: 2, k[1]: 1, k[2]: 0, k[3]: 0}
for lam in (0, sp.Rational(-3, 4), -1):
    M1 = (N * G(lam).inv() * N).subs(numk); N0 = N.subs(numk)
    check(f"control: for lambda = {lam}, N B^-1 N is not proportional to N (no rescaled de Donder term works)",
          sp.Matrix.hstack(M1.reshape(100, 1), N0.reshape(100, 1)).rank() == 2)

print("\n=== (2) all projector structures on Sym^2, by the little-group block form (hand classification, verified here)")
# For k^2 != 0, Pi/k^2 commutes with the stabiliser of k, so it is a on spin 2 (5 dims), b on spin 1 (3 dims) and a
# 2x2 matrix C on the spin-0 plane span(eta, w = kk/k^2).  Hand formulas for Pi = sum c_i O_i:
#   a = c1,  b = c1 + c5,  C = [[c1 + 4 c2 + c4, c2 + c4], [4 c3 + 2 c5, c1 + c3 + 2 c5]]   (columns = images of eta, w)
c = sp.symbols('c1:6')
Pi = sum((ci * Oi for ci, Oi in zip(c, OPS)), sp.zeros(10, 10))
kt = {k[0]: 3, k[1]: 1, k[2]: 0, k[3]: 0}                      # timelike, k^2 = -8
ktv = sp.Matrix([3, 1, 0, 0]); k2t = k2.subs(kt)
Pt = Pi.subs(kt) / k2t
v_eta = to_vec(eta); v_w = to_vec(ktv * ktv.T) / k2t
e2 = sp.Matrix([0, 0, 1, 0]); e3 = sp.Matrix([0, 0, 0, 1])
v_s2 = to_vec(sym(e2, e3)); v_s1 = to_vec(sym(ktv, e2))
check("spin 2: Pi/k^2 acts as c1", sp.expand(Pt * v_s2 - c[0] * v_s2) == sp.zeros(10, 1))
check("spin 1: Pi/k^2 acts as c1 + c5", sp.expand(Pt * v_s1 - (c[0] + c[4]) * v_s1) == sp.zeros(10, 1))
C = sp.Matrix([[c[0] + 4 * c[1] + c[3], c[1] + c[3]], [4 * c[2] + 2 * c[4], c[0] + c[2] + 2 * c[4]]])
check("spin 0: Pi/k^2 acts on (eta, w) by the matrix C",
      sp.expand(Pt * v_eta - (C[0, 0] * v_eta + C[1, 0] * v_w)) == sp.zeros(10, 1)
      and sp.expand(Pt * v_w - (C[0, 1] * v_eta + C[1, 1] * v_w)) == sp.zeros(10, 1))
print("    => Pi^2 = k^2 Pi  iff  a, b in {0,1} and C^2 = C.  Generic rank = 5a + 3b + rank C.")
print("    => generic rank 4  iff  a = 0, b = 1, rank C = 1:  c1 = 0, c5 = 1, tr C = 1, det C = 0, i.e.")
print("       c2 = c3 c4 / 2 and c4 = -(1 + c3)/(1 + 2 c3): ONE one-parameter family.")
c3 = sp.symbols('c3')
c4v = -(1 + c3) / (1 + 2 * c3)
fam = {c[0]: 0, c[4]: 1, c[2]: c3, c[3]: c4v, c[1]: c3 * c4v / 2}
Cf = C.subs(fam)
check("family: tr C = 1 and det C = 0", sp.simplify(Cf.trace() - 1) == 0 and sp.simplify(Cf.det()) == 0)
Pf = Pi.subs(fam)
check("family: Pi^2 = k^2 Pi identically in k and c3", sp.simplify(Pf * Pf - k2 * Pf) == sp.zeros(10, 10))
dd = sp.expand(C.subs({c[0]: 0, c[4]: 1}).det()); tt = sp.expand(C.subs({c[0]: 0, c[4]: 1}).trace() - 1)
print("    det C =", dd, ";  tr C - 1 =", tt)
check("det C = 6 c2 - 3 c3 c4 and tr C - 1 = 4 c2 + c3 + c4 + 1 (so the family above is the whole solution set; c3 = -1/2 has none)",
      sp.expand(dd - (6 * c[1] - 3 * c[2] * c[3])) == 0 and sp.expand(tt - (4 * c[1] + c[2] + c[3] + 1)) == 0
      and sp.expand((2 * c[2] * c[3] + c[2] + c[3] + 1).subs(c[2], sp.Rational(-1, 2))) != 0)
# the family is the Aut_L(Y+1)-orbit of de Donder: E_b = (traceless part) + b (trace part), b = -1/(1 + 2 c3)
bb = sp.symbols('b', nonzero=True)
TrP = op_matrix(lambda h: eta * tr(h) / 4)
E = sp.eye(10) - TrP + bb * TrP
Einv = sp.eye(10) - TrP + TrP / bb
conj = sp.simplify(E * Pi_dD * Einv)
check("family = { E_b Pi_dD E_b^-1 : b != 0 } with b = -1/(1 + 2 c3): every generic-rank-4 structure is a conjugate of de Donder",
      sp.simplify(conj - Pf.subs(c3, -(1 + 1 / bb) / 2)) == sp.zeros(10, 10))
null_k = {k[0]: 1, k[1]: 0, k[2]: 0, k[3]: 1}
gen_k = {k[0]: 3, k[1]: 1, k[2]: 2, k[3]: 1}
check("so every generic-rank-4 structure on Y+1 has rank 4 at null k (no rank-dropping one exists)",
      Pf.subs(c3, sp.Rational(2, 7)).subs(null_k).rank() == 4 and Pi_dD.subs(null_k).rank() == 4)
lam = sp.symbols('lam')
M = (G(lam) * Pi_dD - (G(lam) * Pi_dD).T).subs(gen_k)
sl = sp.solve([sp.expand(e) for e in M if sp.expand(e) != 0], [lam], dict=True)
check("G_lam Pi_dD symmetric iff lam = -1/2 (so (F3) alone already fixes B o E_b = c G_{-1/2}; nullness is not needed)",
      sl == [{lam: sp.Rational(-1, 2)}])
# structures of generic rank > 4 with null rank 4: the complement k^2 - Pi_dD
Pc = k2 * sp.eye(10) - Pi_dD
check("complement k^2 - Pi_dD: Pi^2 = k^2 Pi, B Pi symmetric", sp.simplify(Pc * Pc - k2 * Pc) == sp.zeros(10, 10)
      and sp.simplify(B * Pc - (B * Pc).T) == sp.zeros(10, 10))
print("    complement: generic rank", Pc.subs(gen_k).rank(), ", null rank", Pc.subs(null_k).rank())
check("complement has generic rank 6 and null rank 4 with the SAME null image k(.)V: it meets every stated hypothesis of Theorem RV",
      Pc.subs(gen_k).rank() == 6 and Pc.subs(null_k).rank() == 4
      and sp.Matrix.hstack(Pc.subs(null_k), Pi_dD.subs(null_k)).rank() == 4)

print("\n=== (3) Maxwell and Kalb-Ramond")
PiM = k * kup.T                       # on covectors A_mu: (Pi A)_mu = k_mu k^nu A_nu
check("Maxwell Pi^2 = k^2 Pi", sp.simplify(PiM * PiM - k2 * PiM) == sp.zeros(4, 4))
check("Maxwell eta^-1 Pi symmetric", sp.simplify(ei * PiM - (ei * PiM).T) == sp.zeros(4, 4))
apairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
def a_to_vec(b):
    return sp.Matrix([b[i, j] for i, j in apairs])
def a_from_vec(v):
    b = sp.zeros(4, 4)
    for cc, (i, j) in enumerate(apairs):
        b[i, j] = v[cc]; b[j, i] = -v[cc]
    return b
def a_op(f):
    return sp.Matrix.hstack(*[a_to_vec(f(a_from_vec(sp.eye(6)[:, cc]))) for cc in range(6)])
def wedge(a, b_):
    return a * b_.T - b_ * a.T
PiKR = a_op(lambda b: wedge(k, -(b * kup)))          # b -> k ^ (i_k b), (i_k b)_nu = k^mu b_{mu nu} = -(b k)_nu
BKR = sp.Matrix(6, 6, lambda a, b_: -(ei * a_from_vec(sp.eye(6)[:, a]) * ei * a_from_vec(sp.eye(6)[:, b_])).trace() / 2)
check("KR Pi^2 = k^2 Pi", sp.simplify(PiKR * PiKR - k2 * PiKR) == sp.zeros(6, 6))
check("KR B Pi symmetric (B = metric form on 2-forms)", sp.simplify(BKR * PiKR - (BKR * PiKR).T) == sp.zeros(6, 6))
print("    KR: generic rank", PiKR.subs(gen_k).rank(), ", null rank", PiKR.subs(null_k).rank(),
      "; signature of the metric form on 2-forms (eigenvalue signs):", sorted(BKR.eigenvals().items()))
kn = sp.Matrix([1, 0, 0, 1]); ln = sp.Matrix([1, 0, 0, -1]); e1 = sp.Matrix([0, 1, 0, 0]); e2 = sp.Matrix([0, 0, 1, 0])
v_kl = a_to_vec(wedge(kn, ln)); v_k1 = a_to_vec(wedge(kn, e1)); v_k2 = a_to_vec(wedge(kn, e2)); v_12 = a_to_vec(wedge(e1, e2))
PKn = PiKR.subs(null_k)
check("KR at null k: k^l, k^e1, k^e2, e1^e2 all lie in ker Pi(k) (dim 4)", all(PKn * v == sp.zeros(6, 1) for v in (v_kl, v_k1, v_k2, v_12)) and PKn.rank() == 2)
nkl = (v_kl.T * BKR * v_kl)[0]; n12 = (v_12.T * BKR * v_12)[0]
print("    norms: <k^l,k^l> =", nkl, "; <e1^e2,e1^e2> =", n12, "; <k^e1,k^e1> =", (v_k1.T * BKR * v_k1)[0])
check("KR: the on-shell gauge direction k^l is NOT null (negative norm), the physical e1^e2 is positive", nkl < 0 and n12 > 0)
# Maxwell + KR on L2 + V: form eta^-1 (+) BKR, Pi block diagonal
Btot = sp.diag(ei, BKR); Pitot = sp.diag(PiM, PiKR)
ev = Btot.eigenvals()
pos = sum(m for e, m in ev.items() if e > 0); neg = sum(m for e, m in ev.items() if e < 0)
print(f"    Maxwell + Kalb-Ramond: rank 10, signature ({pos},{neg}); generic rank {Pitot.subs(gen_k).rank()}, null rank {Pitot.subs(null_k).rank()}")
check("Maxwell + KR: ultralocal Feynman form has signature (6,4)", (pos, neg) == (6, 4))
check("Maxwell + KR: generic rank 4, null rank 3 (fails P_k = im Pi(k) of dim 4)", Pitot.subs(gen_k).rank() == 4 and Pitot.subs(null_k).rank() == 3)

print(f"\nFAILS: {len(FAILS)} {FAILS}")
