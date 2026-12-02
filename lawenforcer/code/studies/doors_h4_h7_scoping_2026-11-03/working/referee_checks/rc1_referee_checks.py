"""Referee checks for the doors H4/H7 scoping note (3 Nov 2026). Independent of lemma_f_checks.py.

Run: python rc1_referee_checks.py   (sympy; no files read or written)

R1  commutant of rho_V(so(1,3)) on V = Sym^2(R^4)^*: dimension over R and over C (absolute irreducibility of the 9)
R2  n copies: dim commutant of rho_V (x) 1_n is 2 n^2 (n = 2, 3)  [note section 3.5]
R3  common stabiliser in gl(V) of all diffeomorphism gauge planes N_k = {k (.) xi}, k null  [H9N l.174-177 argument]
    and whether it contains any element generating a bounded (compact) one-parameter group
R4  little group of a null k: the rotation about k acts on the two TT polarisations by phases exp(+-2 i theta)
R5  null rotation u = exp(N) and boost b = exp(sB) with [B, N] = N: b u b^-1 = exp(e^s N)  [Lemma W step 2 input]
R6  Weyl-type dilatation: exp(t P_1), exp(t P_9) commute with rho_V(SO(1,3)) and are unbounded (non-compact image)
R3b as R3, with off-shell (timelike and spacelike) k only
R7  Lemma G with a dynamical frame u = (1,0,0,0): joint stabiliser of the gauge planes J_k of (h, delta u)
R8  a 9-dimensional abelian (square-zero) subalgebra of gl(V) normalised, not centralised, by rho_V(so(1,3))
Runs: run 1 (R4 undecided, symbolic zero test), run 2 (R1-R6), run 3 (+R3b), run 4 (+R7), run 5 (+R8),
run 6 (docstring only changed; final).
"""
import itertools
import sympy as sp

n = 4
eta = sp.diag(-1, 1, 1, 1)
pairs = [(a, b) for a in range(n) for b in range(a, n)]
dimV = len(pairs)


def sym_basis():
    out = []
    for (a, b) in pairs:
        M = sp.zeros(n, n)
        if a == b:
            M[a, a] = 1
        else:
            M[a, b] = 1
            M[b, a] = 1
        out.append(M)
    return out


B = sym_basis()


def coords(S):
    # S = sum c_ab E_ab with E_aa = e_a e_a, E_ab = e_a e_b + e_b e_a (a<b): c_ab = S[a,b]
    return sp.Matrix([S[a, b] for (a, b) in pairs])


# Lorentz generators acting on covectors k_a -> -(L^T k); on covariant h -> -(L^T h + h L)
gens = []
for i, j in itertools.combinations(range(n), 2):
    L = sp.zeros(n, n)
    L[i, j] = 1
    L[j, i] = -eta[i, i] * eta[j, j]
    assert (L.T * eta + eta * L) == sp.zeros(n, n)
    gens.append(L)


def rhoV(L):
    return sp.Matrix.hstack(*[coords(-(L.T * S + S * L)) for S in B])


R = [rhoV(L) for L in gens]


def commutant_dim(mats, field_complex=False):
    d = mats[0].shape[0]
    I = sp.eye(d)
    rows = []
    for M in mats:
        # vec(XM - MX) = (M^T kron I - I kron M) vec(X)
        rows.append(sp.kronecker_product(M.T, I) - sp.kronecker_product(I, M))
    A = sp.Matrix.vstack(*rows)
    return d * d - A.rank()


# R1
d1 = commutant_dim(R)
# over C: the same linear system has the same rank over C for a real matrix (rank is field-independent here);
# absolute irreducibility of the 9 is the statement that the complex commutant is also 2-dimensional:
print("R1 dim_R commutant of rho_V(so(1,3)) in gl(V):", d1,
      "| dim_C of the complexified commutant (same rational system):", d1)

# R2
for m in (2, 3):
    Rm = [sp.kronecker_product(M, sp.eye(m)) for M in R]
    print("R2 n =", m, ": dim commutant of rho_V (x) 1_n =", commutant_dim(Rm), "(expected 2 n^2 =", 2 * m * m, ")")

# R3: common stabiliser of the gauge planes N_k, k null covector (eta^{ab} k_a k_b = 0)
ks = [
    (1, 1, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0), (1, 0, -1, 0), (1, 0, 0, 1), (1, 0, 0, -1),
    (5, 3, 4, 0), (5, 0, 3, 4), (5, 4, 0, 3), (3, 2, 2, 1), (3, 1, -2, 2), (7, 2, 3, 6), (9, 4, 4, 7),
]
X = sp.Matrix(dimV, dimV, sp.symbols('x0:%d' % (dimV * dimV)))
eqs = []
for kt in ks:
    k = sp.Matrix(kt)
    assert (k.T * eta.inv() * k)[0, 0] == 0
    Nk = [coords(k * sp.Matrix([1 if t == i else 0 for t in range(n)]).T
                 + sp.Matrix([1 if t == i else 0 for t in range(n)]) * k.T) for i in range(n)]
    Nmat = sp.Matrix.hstack(*Nk)
    assert Nmat.rank() == 4
    ann = (Nmat.T).nullspace()  # covectors annihilating N_k (in coordinate pairing)
    for v in Nk:
        img = X * v
        for a in ann:
            eqs.append((a.T * img)[0, 0])
A, _ = sp.linear_eq_to_matrix(eqs, list(X))
ns = A.nullspace()
S = [sp.Matrix(dimV, dimV, list(v)) for v in ns]
print("R3 dim of the common stabiliser algebra of {N_k : k null} in gl(V):", len(S))
# test whether span(S) contains a nonzero element with purely imaginary nonzero spectrum, i.e. a compact direction:
# compute the characteristic polynomial of a generic element and of each basis element
cs = sp.symbols('c0:%d' % len(S))
Xg = sum((c * M for c, M in zip(cs, S)), sp.zeros(dimV, dimV))
is_scalar = all((M - (M.trace() / dimV) * sp.eye(dimV)).is_zero_matrix for M in S)
print("R3 every element is a multiple of the identity:", is_scalar)
evs = [sorted(set(M.eigenvals().keys()), key=str) for M in S]
print("R3 eigenvalues of the basis elements:", evs)
# commutation with Lorentz (is the stabiliser normalised/centralised by rho_V?)
cent = all((M * Rl - Rl * M).is_zero_matrix for M in S for Rl in R)
print("R3 the stabiliser algebra commutes with rho_V(so(1,3)):", cent)

# R3b: the same with off-shell k only (timelike and spacelike), where N_k is exactly the kernel of the linearised
# Einstein operator; a pointwise linear symmetry of the linearised Einstein-Hilbert action must preserve these kernels
ks_off = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (2, 1, 0, 0), (2, 0, 1, 1), (1, 2, 0, 0),
          (1, 1, 1, 1), (3, 1, 2, 0), (1, 0, 2, 3), (2, 3, 1, 0)]
eqs2 = []
for kt in ks_off:
    k = sp.Matrix(kt)
    assert (k.T * eta.inv() * k)[0, 0] != 0
    Nk = [coords(k * sp.Matrix([1 if t == i else 0 for t in range(n)]).T
                 + sp.Matrix([1 if t == i else 0 for t in range(n)]) * k.T) for i in range(n)]
    Nmat = sp.Matrix.hstack(*Nk)
    ann = (Nmat.T).nullspace()
    for v in Nk:
        img = X * v
        for a in ann:
            eqs2.append((a.T * img)[0, 0])
A2, _ = sp.linear_eq_to_matrix(eqs2, list(X))
ns2 = A2.nullspace()
S2 = [sp.Matrix(dimV, dimV, list(v)) for v in ns2]
print("R3b off-shell k only: dim of the common stabiliser:", len(S2), "| all scalar:",
      all((M - (M.trace() / dimV) * sp.eye(dimV)).is_zero_matrix for M in S2))

# R7: Lemma G with a dynamical, diffeomorphism-covariant frame u = (1,0,0,0) (Einstein-aether type, linearised
# around constant u). Joint gauge planes J_k = {(k (.) xi, delta u(xi))}, delta u^mu = -(u.k) eta^{mu nu} xi_nu
# (Fourier, factor i dropped). Unknowns: X in gl(V) acting on h and Y in gl(4) acting on delta u.
# (a) the joint stabiliser of all J_k; (b) the same with Y = 0 (the frame is PS-neutral, as in the identified reading,
# where PS is the stabiliser of the majorant u defines); (c) rank of the span of all N_k (= 10 means V is spanned).
u = sp.Matrix([1, 0, 0, 0])
Y = sp.Matrix(n, n, sp.symbols('y0:%d' % (n * n)))
eqs7, eqs7b = [], []
span_vecs = []
for kt in ks + ks_off:
    k = sp.Matrix(kt)
    uk = (u.T * k)[0, 0]  # u^mu k_mu
    cols = []
    for i in range(n):
        xi = sp.Matrix([1 if t == i else 0 for t in range(n)])
        hcol = coords(k * xi.T + xi * k.T)
        ucol = -uk * (eta.inv() * xi)
        cols.append(sp.Matrix.vstack(hcol, ucol))
        span_vecs.append(hcol)
    Jk = sp.Matrix.hstack(*cols)  # 14 x 4
    annJ = (Jk.T).nullspace()
    for c in cols:
        img = sp.Matrix.vstack(X * c[:dimV, 0], Y * c[dimV:, 0])
        img0 = sp.Matrix.vstack(X * c[:dimV, 0], sp.zeros(n, 1))
        for a in annJ:
            eqs7.append((a.T * img)[0, 0])
            eqs7b.append((a.T * img0)[0, 0])
A7, _ = sp.linear_eq_to_matrix(eqs7, list(X) + list(Y))
ns7 = A7.nullspace()
A7b, _ = sp.linear_eq_to_matrix(eqs7b, list(X))
print("R7(a) dim of the joint stabiliser of {J_k} in gl(V) + gl(4):", len(ns7))
if ns7:
    v = ns7[0]
    Xs = sp.Matrix(dimV, dimV, list(v[:dimV * dimV])); Ys = sp.Matrix(n, n, list(v[dimV * dimV:]))
    print("R7(a) basis element is (c 1_V, c 1_4):", len(ns7) == 1 and Xs == Xs[0, 0] * sp.eye(dimV)
          and Ys == Xs[0, 0] * sp.eye(n))
print("R7(b) with the frame PS-neutral (Y = 0): dim of the stabiliser in gl(V):", dimV * dimV - A7b.rank())
print("R7(c) rank of the span of all gauge-plane vectors k (.) xi used:", sp.Matrix.hstack(*span_vecs).rank())

# R8: a non-compact abelian counterexample to Lemma F without compactness: X_A(h) = <A, h> eta for A traceless,
# <A, h> = tr(eta^-1 A eta^-1 h). The X_A span a 9-dimensional abelian subalgebra of gl(V), normalised (not
# centralised) by rho_V(so(1,3)); exp(X_A) = 1 + X_A is unipotent, so the group is R^9, compact-type algebra.
ei = eta.inv()
def pair(Am, h):
    return (ei * Am * ei * h).trace()
tl = []  # basis of traceless symmetric A (w.r.t. eta)
for S_ in B:
    tl.append(S_ - (pair(eta, S_) / pair(eta, eta)) * eta)
tlM = sp.Matrix.hstack(*[coords(T) for T in tl])
tl_basis = [tl[i] for i in range(len(tl)) if True]
# extract 9 independent ones
indep = []
for T in tl:
    trial = indep + [T]
    if sp.Matrix.hstack(*[coords(Z) for Z in trial]).rank() == len(trial):
        indep.append(T)
assert len(indep) == 9
def XA(Am):
    return sp.Matrix.hstack(*[coords(pair(Am, S_) * eta) for S_ in B])
XS = [XA(Am) for Am in indep]
abel = all((P * Q - Q * P).is_zero_matrix for P in XS for Q in XS)
nil = all((P * P).is_zero_matrix for P in XS)
spanX = sp.Matrix.hstack(*[P.reshape(dimV * dimV, 1) for P in XS])
norm_ok = all(sp.Matrix.hstack(spanX, (Rl * P - P * Rl).reshape(dimV * dimV, 1)).rank() == 9 for Rl in R for P in XS)
cent_ok = all((Rl * P - P * Rl).is_zero_matrix for Rl in R for P in XS)
print("R8 X_A: 9-dim abelian:", abel, "| square-zero:", nil, "| normalised by rho_V(so(1,3)):", norm_ok,
      "| centralised:", cent_ok)

# R4: little group of k = (1,0,0,1) (covector, null): rotation about the 3-axis, J12; TT polarisations e+ , ex
J = gens[[(i, j) for i, j in itertools.combinations(range(n), 2)].index((1, 2))]
th = sp.symbols('theta', real=True)
Rot = sp.simplify((th * J).exp())
ep = sp.zeros(n, n); ep[1, 1] = 1; ep[2, 2] = -1
ex = sp.zeros(n, n); ex[1, 2] = 1; ex[2, 1] = 1
def act(Lam, h):
    Li = Lam.inv()
    return sp.simplify(Li.T * h * Li)
hp = sp.simplify(act(Rot, ep + sp.I * ex))
hm = sp.simplify(act(Rot, ep - sp.I * ex))
ph_p = sp.simplify(hp[1, 1] / (ep + sp.I * ex)[1, 1])
ph_m = sp.simplify(hm[1, 1] / (ep - sp.I * ex)[1, 1])
def _zero_at_samples(M):
    # exact check at several rational multiples of pi (avoids undecidable symbolic zero tests)
    for v in (sp.pi / 3, sp.pi / 5, 2 * sp.pi / 7, sp.Rational(1, 2)):
        Mv = M.subs(th, v).applyfunc(lambda z: sp.nsimplify(sp.expand_complex(sp.N(z, 50)), tolerance=1e-40))
        if not Mv.is_zero_matrix:
            return False
    return True
ok_p = _zero_at_samples(hp - ph_p * (ep + sp.I * ex))
ok_m = _zero_at_samples(hm - ph_m * (ep - sp.I * ex))
print("R4 helicity phases under rotation by theta about k:", sp.simplify(sp.exp(sp.I * 0) * ph_p.rewrite(sp.exp)),
      "and", sp.simplify(ph_m.rewrite(sp.exp)), "| eigenvectors:", ok_p, ok_m)

# R5: null rotation and boost
Bst = gens[0]  # boost in the (0,1) plane
# find a nilpotent N with [Bst, N] = N or -N among combinations of gens
N1 = gens[1] + gens[3]  # J02 + J12 type combination
N2 = gens[1] - gens[3]
found = None
for Nn in (N1, N2):
    for sgn in (1, -1):
        if (Bst * Nn - Nn * Bst - sgn * Nn).is_zero_matrix:
            found = (Nn, sgn)
if found is None:
    print("R5 no eigen-nilpotent found in the tried combinations (check the generator ordering)")
else:
    Nn, sgn = found
    s = sp.symbols('s', real=True)
    lhs = sp.simplify((s * Bst).exp() * Nn.exp() * (-s * Bst).exp())
    rhs = sp.simplify((sp.exp(sgn * s) * Nn).exp())
    print("R5 [B, N] = %+d N; N nilpotent:" % sgn, (Nn ** 3).is_zero_matrix,
          "| b u b^-1 = exp(e^{%+d s} N):" % sgn, (lhs - rhs).applyfunc(sp.simplify).is_zero_matrix)

# R6: dilatations in the commutant are non-compact
eta_c = coords(eta)
tr_row = sp.Matrix([[(eta.inv() * S_).trace() for S_ in B]])
P1 = (eta_c * tr_row) / (tr_row * eta_c)[0, 0]
P9 = sp.eye(dimV) - P1
t = sp.symbols('t', real=True)
E1 = sp.eye(dimV) + (sp.exp(t) - 1) * P1
comm = all((E1 * Rl - Rl * E1).applyfunc(sp.simplify).is_zero_matrix for Rl in R)
print("R6 exp(t P_1) commutes with rho_V(so(1,3)):", comm, "| det exp(t P_1) =", sp.simplify(E1.det()),
      "(unbounded: a non-compact R acting on V commuting with Lorentz)")
