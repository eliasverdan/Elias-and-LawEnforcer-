"""Exact checks for Lemma F of the doors H4/H7 scoping note (3 Nov 2026).

Lemma F uses one record fact (RS prop:centraliser; BP l.499-500): the centraliser of the
Lorentz image rho_V(so(1,3)) on V = Sym^2(R^4) is zero in so(V, G_lambda) and abelian in gl(V).
This script recomputes it in exact arithmetic and adds the two numbers Lemma F's last step needs:

  F1  dim of the commutant of rho_V(so(1,3)) in gl(V)            (expected 2: the identity on the
      trace line and on the 9-dimensional traceless part)
  F2  that commutant is spanned by the two projectors P_1, P_9    (so it is abelian, R + R)
  F3  dim of the commutant in so(V, G_{-1/2})                     (expected 0)
  F4  the DeWitt form G_{-1/2} has inertia (6,4)                   (control)

Run: python -I lemma_f_checks.py   (sympy only; no files are read or written)
"""
import itertools
import sympy as sp

n = 4
eta = sp.diag(-1, 1, 1, 1)

# basis of V = Sym^2(R^4): E_ab = e_a (x) e_b + e_b (x) e_a (a <= b), as 4x4 symmetric matrices
pairs = [(a, b) for a in range(n) for b in range(a, n)]
def E(a, b):
    M = sp.zeros(n, n)
    M[a, b] += 1
    M[b, a] += 1
    if a == b:
        M = M / 2  # E_aa = e_a (x) e_a
    return M
basis = [E(a, b) for (a, b) in pairs]
dimV = len(basis)  # 10

def coords(S):
    """coordinates of a symmetric matrix S in the basis above"""
    return sp.Matrix([S[a, b] for (a, b) in pairs])

# so(1,3) generators L with L^T eta + eta L = 0; they act on covariant symmetric tensors h_ab by
# h -> -(L^T h + h L) (the sign is irrelevant for commutants)
gens = []
for i, j in itertools.combinations(range(n), 2):
    L = sp.zeros(n, n)
    L[i, j] = 1
    L[j, i] = -eta[i, i] * eta[j, j]
    assert sp.simplify(L.T * eta + eta * L) == sp.zeros(n, n)
    gens.append(L)
assert len(gens) == 6

def rho(L):
    cols = [coords(-(L.T * S + S * L)) for S in basis]
    return sp.Matrix.hstack(*cols)
rhos = [rho(L) for L in gens]

def commutant(mats):
    """basis of {X in gl(10): X M = M X for all M}"""
    xs = sp.symbols('x0:%d' % (dimV * dimV))
    X = sp.Matrix(dimV, dimV, xs)
    eqs = []
    for M in mats:
        eqs += list(X * M - M * X)
    A, _ = sp.linear_eq_to_matrix(eqs, xs)
    ns = A.nullspace()
    return [sp.Matrix(dimV, dimV, list(v)) for v in ns]

C = commutant(rhos)
print("F1 dim commutant of rho_V(so(1,3)) in gl(V):", len(C))

# projectors onto the trace line (spanned by eta itself, as a covariant tensor) and the traceless part
eta_c = coords(eta)
# trace functional on covariant h: tr(eta^{-1} h)
tr_row = sp.Matrix([[ (eta.inv() * S).trace() for S in basis ]])
P1 = (eta_c * tr_row) / (tr_row * eta_c)[0, 0]
P9 = sp.eye(dimV) - P1
assert sp.simplify(P1 * P1 - P1) == sp.zeros(dimV, dimV)
span_ok = all(sp.Matrix.hstack(P1.reshape(dimV*dimV, 1), P9.reshape(dimV*dimV, 1), X.reshape(dimV*dimV, 1)).rank() == 2 for X in C)
comm_ok = all(sp.simplify(X * Y - Y * X) == sp.zeros(dimV, dimV) for X in C for Y in C)
print("F2 commutant = span{P_1, P_9}:", span_ok, "| abelian:", comm_ok)

# DeWitt form at lambda: G(h,k) = tr(eta^-1 h eta^-1 k) + lambda tr(eta^-1 h) tr(eta^-1 k)
def dewitt(lam):
    ei = eta.inv()
    G = sp.zeros(dimV, dimV)
    for p, S in enumerate(basis):
        for q, T in enumerate(basis):
            G[p, q] = (ei * S * ei * T).trace() + lam * (ei * S).trace() * (ei * T).trace()
    return G
G = dewitt(sp.Rational(-1, 2))
ev = G.eigenvals()
pos = sum(m for e, m in ev.items() if e > 0)
neg = sum(m for e, m in ev.items() if e < 0)
print("F4 inertia of G_{-1/2}:", (pos, neg))

# F3: X in the gl(V) commutant with X^T G + G X = 0
cs = sp.symbols('c0:%d' % len(C))
Xg = sum((c * M for c, M in zip(cs, C)), sp.zeros(dimV, dimV))
eqs = list(Xg.T * G + G * Xg)
A, _ = sp.linear_eq_to_matrix(eqs, cs)
print("F3 dim commutant in so(V, G_{-1/2}):", len(C) - A.rank())

ok = (len(C) == 2) and span_ok and comm_ok and (pos, neg) == (6, 4) and (len(C) - A.rank() == 0)
print("ALL PASS" if ok else "FAIL")
