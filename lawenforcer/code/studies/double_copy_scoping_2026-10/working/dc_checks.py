"""dc_checks.py -- computations for the double-copy scoping note (14 Oct 2026).

C1  Field-space forms at a Minkowski point (mostly-plus eta).
    eta(x)eta on gl(D) is the double copy's factorised field-space form (the product of two Feynman-gauge gluon
    metrics, i.e. the 'fat graviton' form). Compare it with the DeWitt forms G_lam on Sym^2; compute inverses
    (co-metrics) and the dilaton difference.
C2  Signature is multiplicative under tensor products. Colour slot: definite Killing form. Kinematic slot:
    indefinite, with p - q equal to the physical count.
C3  Symmetries. Which part of so(1,3)_L + so(1,3)_R preserves Sym^2; the centraliser of Lorentz in
    so(Sym^2, G_-1/2) = so(6,4) and in so(gl(4), eta x eta) = so(10,6).
C4  Costello's twistor-anomaly condition (arXiv:2111.08879, eq. (1.2.2): Tr_adj X^4 - tr_R X^4 = lambda^2 (tr X^2)^2)
    for SU(4) x SU(2) x SU(2) with n_g families of 16 Weyl fermions. Calibrated on sl2, sl3, so(8) and SU(N)
    with N_f = N.

Run with the Codex 3.12 runtime (numpy only). Output saved as dc_checks_output.txt beside this file.
"""
import numpy as np

rng = np.random.default_rng(20261014)
TOL = 1e-8


def sig(M, tol=TOL):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    return (int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum()))


def eta_m(D):
    return np.diag([-1.0] + [1.0] * (D - 1))


def sym_basis(D):
    out = []
    for i in range(D):
        for j in range(i, D):
            h = np.zeros((D, D)); h[i, j] = h[j, i] = 1.0; out.append(h)
    return out


def sym_coords(h):
    D = h.shape[0]
    return np.array([h[i, j] for i in range(D) for j in range(i, D)])


def asym_basis(D):
    out = []
    for i in range(D):
        for j in range(i + 1, D):
            b = np.zeros((D, D)); b[i, j] = 1.0; b[j, i] = -1.0; out.append(b)
    return out


def asym_coords(b):
    D = b.shape[0]
    return np.array([b[i, j] for i in range(D) for j in range(i + 1, D)])


def full_basis(D):
    out = []
    for i in range(D):
        for j in range(D):
            e = np.zeros((D, D)); e[i, j] = 1.0; out.append(e)
    return out


def fat_form(eta, h, hp):
    """(eta x eta)(h,h') = eta^{mr} eta^{ns} h_{mn} h'_{rs}"""
    ei = np.linalg.inv(eta)
    return float(np.einsum('mr,ns,mn,rs->', ei, ei, h, hp))


def dewitt(eta, lam, h, hp):
    ei = np.linalg.inv(eta)
    return float(np.trace(ei @ h @ ei @ hp) + lam * np.trace(ei @ h) * np.trace(ei @ hp))


def codewitt(eta, lam, k, kp):
    """the DeWitt form on upper-index symmetric tensors k^{mn}"""
    return float(np.trace(eta @ k @ eta @ kp) + lam * np.trace(eta @ k) * np.trace(eta @ kp))


def gram(f, basis):
    return np.array([[f(a, b) for b in basis] for a in basis])


def nullspace_dim(cols):
    """cols: list of constraint-output vectors, one per unknown; returns dim of the solution space"""
    A = np.array(cols).T
    s = np.linalg.svd(A, compute_uv=False)
    return int(A.shape[1] - (s > 1e-9 * max(1.0, s[0])).sum())


print("=" * 104)
print("C1  FIELD-SPACE FORMS AT A MINKOWSKI POINT")
print("=" * 104)
D = 4
eta = eta_m(D); S = sym_basis(D); A = asym_basis(D); F = full_basis(D)
Gfat_full = gram(lambda a, b: fat_form(eta, a, b), F)
Gfat_S = gram(lambda a, b: fat_form(eta, a, b), S)
Gfat_A = gram(lambda a, b: fat_form(eta, a, b), A)
cross = max(abs(fat_form(eta, a, b)) for a in S for b in A)
print(f"D=4. eta(x)eta on gl(4) (16 dims): (+,-,0) = {sig(Gfat_full)}")
print(f"     restricted to Sym^2 (10): {sig(Gfat_S)};  to Lambda^2 (6): {sig(Gfat_A)};  max |Sym^2 x Lambda^2 cross term| = {cross}")
G0 = gram(lambda a, b: dewitt(eta, 0.0, a, b), S)
Gh = gram(lambda a, b: dewitt(eta, -0.5, a, b), S)
print(f"     eta(x)eta restricted to Sym^2 equals the DeWitt form G_0: {np.allclose(Gfat_S, G0)}")
print(f"     DeWitt G_0 on Sym^2: {sig(G0)};   DeWitt G_-1/2 on Sym^2: {sig(Gh)}")
t = np.array([np.trace(np.linalg.inv(eta) @ b) for b in S])
diff = G0 - Gh
print(f"     G_0 - G_-1/2 = (1/2) tr(x)tr: {np.allclose(diff, 0.5 * np.outer(t, t))};  rank of the difference = "
      f"{np.linalg.matrix_rank(diff, tol=1e-9)}")
print(f"     norm of the conformal direction h = eta:  G_0 -> {dewitt(eta, 0.0, eta, eta):+.1f};  "
      f"G_-1/2 -> {dewitt(eta, -0.5, eta, eta):+.1f}")
print()
print("Inverses. For a form with Gram M in the basis b_I, the inverse form on upper-index tensors k = sum k^I b_I has")
print("Gram C M^-1 C, where C_IJ = sum_mn (b_I)_mn (b_J)_mn. Claim: inverse(G_lam) = co-DeWitt(lam'), lam' = -lam/(1+D lam);")
print("so G_lam is self-inverse iff lam = 0 or lam = -2/D. The de Donder propagator numerator is inverse(G_-1/2) = co-DeWitt(-1/(D-2)).")
for DD in (3, 4, 5, 6):
    e = eta_m(DD); SS = sym_basis(DD)
    C = np.array([[float(np.sum(a * b)) for b in SS] for a in SS])
    line = []
    for lam in (0.0, -0.5, -2.0 / DD, 0.3):
        M = gram(lambda a, b: dewitt(e, lam, a, b), SS)
        N = C @ np.linalg.inv(M) @ C
        lp = -lam / (1 + DD * lam)
        ok = np.allclose(N, gram(lambda a, b: codewitt(e, lp, a, b), SS))
        selfinv = np.allclose(N, gram(lambda a, b: codewitt(e, lam, a, b), SS))
        line.append(f"lam={lam:+.3f} -> lam'={lp:+.3f} [{ok}], self-inverse {selfinv}")
    print(f"  D={DD}: " + ";  ".join(line))
for DD in (4, 5):
    e = eta_m(DD); SS = sym_basis(DD); tt = np.array([np.trace(e @ b) for b in SS])
    fat_co = gram(lambda a, b: codewitt(e, 0.0, a, b), SS)
    dd_co = gram(lambda a, b: codewitt(e, -1.0 / (DD - 2), a, b), SS)
    print(f"  D={DD}: co-G_0 (fat numerator on Sym^2) - co-G_-1/(D-2) (de Donder numerator) = (1/(D-2)) tr(x)tr "
          f"(the dilaton exchange): {np.allclose(fat_co - dd_co, np.outer(tt, tt) / (DD - 2))}")

print()
print("=" * 104)
print("C2  p - q UNDER TENSOR PRODUCTS: COLOUR SLOT VERSUS KINEMATIC SLOT")
print("=" * 104)
for DD in (4, 5, 6):
    e = eta_m(DD)
    p1, q1, _ = sig(e)
    p2, q2, _ = sig(gram(lambda a, b: fat_form(e, a, b), full_basis(DD)))
    p3, q3, _ = sig(gram(lambda a, b: dewitt(e, -0.5, a, b), sym_basis(DD)))
    print(f"  D={DD}: gluon eta {(p1, q1)}, p-q = {p1 - q1} [gluon states D-2 = {DD - 2}];  "
          f"fat eta(x)eta {(p2, q2)}, p-q = {p2 - q2} [(D-2)^2 = {(DD - 2) ** 2} = graviton {DD * (DD - 3) // 2} "
          f"+ B {(DD - 2) * (DD - 3) // 2} + dilaton 1];  de Donder G_-1/2 {(p3, q3)}, p-q = {p3 - q3} "
          f"[graviton {DD * (DD - 3) // 2}], q = {q3} = D")


def su_basis(N):
    """anti-Hermitian traceless basis of su(N)"""
    out = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = 1; m[j, i] = -1; out.append(m)
            m = np.zeros((N, N), complex); m[i, j] = 1j; m[j, i] = 1j; out.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k):
            m[i, i] = 1j
        m[k, k] = -1j * k
        out.append(m)
    return out


eta4 = eta_m(4)
for N in (2, 3):
    B = su_basis(N)
    kappa = np.array([[-2 * N * np.trace(a @ b).real for b in B] for a in B])  # minus the Killing form: definite
    pk, qk, _ = sig(kappa)
    pg, qg, _ = sig(np.kron(eta4, kappa))
    print(f"  colour slot su({N}): -Killing {(pk, qk)} (definite);  gluon field space eta(x)kappa {(pg, qg)}, "
          f"p-q = {pg - qg} = 2 dim g")
# a colour slot carrying the (6,4) form: the non-compact algebra so(6,4)
J = np.diag([1.0] * 6 + [-1.0] * 4)
so64 = []
for i in range(10):
    for j in range(i + 1, 10):
        X = np.zeros((10, 10)); X[i, j] = 1.0; X[j, i] = -J[i, i] * J[j, j]
        so64.append(X)
assert all(np.allclose(X.T @ J + J @ X, 0) for X in so64)
kil = np.array([[-8.0 * np.trace(a @ b) for b in so64] for a in so64])  # minus Killing form of so(10 dims)
print(f"  colour slot so(6,4) (dim {len(so64)}): -Killing {sig(kil)[:2]} -> {sig(kil)[1]} colour directions with "
      f"wrong-sign Yang-Mills kinetic terms (no gauge redundancy in a colour index pairs them away)")

print()
print("=" * 104)
print("C3  SYMMETRIES: THE DOUBLE COPY'S MANIFEST GROUP AND THE FIBRE'S O(6,4)")
print("=" * 104)
lor = []
for i in range(4):
    for j in range(i + 1, 4):
        Aij = np.zeros((4, 4)); Aij[i, j] = 1.0; Aij[j, i] = -1.0
        lor.append(np.linalg.inv(eta4) @ Aij)
assert all(np.allclose(X.T @ eta4 + eta4 @ X, 0) for X in lor)


def rho_LR(XL, XR, h):
    """two-sided action on lower-index h: left index by X_L, right index by X_R"""
    return -(XL.T @ h + h @ XR)


# (a) which (X_L, X_R) in so(1,3)+so(1,3) preserve Sym^2
cols = []
for side in ("L", "R"):
    for X in lor:
        out = []
        for h in S:
            r = rho_LR(X, np.zeros((4, 4)), h) if side == "L" else rho_LR(np.zeros((4, 4)), X, h)
            out.append(asym_coords(r - r.T))
        cols.append(np.concatenate(out))
print(f"  dim of the part of so(1,3)_L + so(1,3)_R (dim 12) that preserves Sym^2: {nullspace_dim(cols)} "
      f"(the diagonal Lorentz algebra)")


def matrix_on(basis, coords, L):
    return np.array([coords(L(b)) for b in basis]).T


R_sym = [matrix_on(S, sym_coords, lambda h, X=X: rho_LR(X, X, h)) for X in lor]
R_full_diag = [matrix_on(F, lambda h: h.flatten(), lambda h, X=X: rho_LR(X, X, h)) for X in lor]
R_full_LR = ([matrix_on(F, lambda h: h.flatten(), lambda h, X=X: rho_LR(X, np.zeros((4, 4)), h)) for X in lor]
             + [matrix_on(F, lambda h: h.flatten(), lambda h, X=X: rho_LR(np.zeros((4, 4)), X, h)) for X in lor])


def centraliser_dim(R_list, Mform=None):
    n = R_list[0].shape[0]
    cols = []
    for a in range(n):
        for b in range(n):
            Z = np.zeros((n, n)); Z[a, b] = 1.0
            out = [(Z @ R - R @ Z).flatten() for R in R_list]
            if Mform is not None:
                out.append((Z.T @ Mform + Mform @ Z).flatten())
            cols.append(np.concatenate(out))
    return nullspace_dim(cols)


print(f"  centraliser of Lorentz on Sym^2:   in gl(10): {centraliser_dim(R_sym)};   "
      f"in so(Sym^2, G_-1/2) = so(6,4): {centraliser_dim(R_sym, Gh)}   [record: restatement prop:centraliser]")
print(f"  centraliser of Lorentz on gl(4):   in gl(16): {centraliser_dim(R_full_diag)};   "
      f"in so(gl(4), eta x eta) = so(10,6): {centraliser_dim(R_full_diag, Gfat_full)}")
print(f"  centraliser of so(1,3)_L + so(1,3)_R on gl(4):  in gl(16): {centraliser_dim(R_full_LR)};   "
      f"in so(10,6): {centraliser_dim(R_full_LR, Gfat_full)}")

print()
print("=" * 104)
print("C4  COSTELLO'S TWISTOR-ANOMALY CONDITION (2111.08879 eq. (1.2.2)) FOR PATI-SALAM WITH n_g FAMILIES OF 16")
print("=" * 104)


def rand_sl(N):
    X = rng.normal(size=(N, N))
    return X - np.trace(X) / N * np.eye(N)


def tr_adj_sl(X):
    N = X.shape[0]
    ad = np.kron(X, np.eye(N)) - np.kron(np.eye(N), X.T)  # Y -> XY - YX on gl(N); the identity drops out
    return float(np.trace(np.linalg.matrix_power(ad, 4)))


def tr4(X):
    return float(np.trace(np.linalg.matrix_power(X, 4)))


def tr2(X):
    return float(np.trace(X @ X))


# calibration
for N in (2, 3, 4, 5):
    errs = []
    for _ in range(5):
        X = rand_sl(N)
        errs.append(abs(tr_adj_sl(X) - 2 * N * tr4(X) - 6 * tr2(X) ** 2) / (1 + abs(tr_adj_sl(X))))
    print(f"  SU({N}): Tr_adj X^4 = 2N tr X^4 + 6 (tr X^2)^2, max rel. error {max(errs):.1e}")
for N, lam2 in ((2, 8.0), (3, 9.0)):
    errs = [abs(tr_adj_sl(X) - lam2 * tr2(X) ** 2) / abs(tr_adj_sl(X)) for X in (rand_sl(N) for _ in range(5))]
    print(f"  sl{N}: Tr_adj X^4 = {lam2:g} (tr_F X^2)^2 [Costello lambda^2 = {lam2:g}], max rel. error {max(errs):.1e}")
ratios = [tr_adj_sl(X) / tr2(X) ** 2 for X in (rand_sl(4) for _ in range(4))]
print(f"  sl4 alone: Tr_adj X^4 / (tr X^2)^2 over random X = {np.round(ratios, 3)} (not constant: needs matter)")
errs = []
for _ in range(5):
    X = rand_sl(4)
    errs.append(abs(tr_adj_sl(X) - 4 * 2 * tr4(X) - 6 * tr2(X) ** 2) / abs(tr_adj_sl(X)))
print(f"  SU(4) with N_f = 4 Dirac fundamentals (R = 4(F+Fbar), each Weyl fermion counted once): "
      f"Tr_adj - tr_R = 6 (tr X^2)^2, max rel. error {max(errs):.1e}  [calibrates weight w = 1 per Weyl fermion]")
# so(8): adjoint = antisymmetric matrices
A8 = asym_basis(8)
errs = []
for _ in range(5):
    Y = rng.normal(size=(8, 8)); X = Y - Y.T
    ad = matrix_on(A8, asym_coords, lambda b, X=X: X @ b - b @ X)
    v = float(np.trace(np.linalg.matrix_power(ad, 4)))
    errs.append(abs(v - 3 * tr2(X) ** 2) / abs(v))
print(f"  so(8): Tr_adj X^4 = 3 (tr_V X^2)^2, max rel. error {max(errs):.1e}  "
      f"[Costello quotes lambda^2 = 3/2 in his normalisation of tr; only proportionality matters]")
errs = [abs(tr4(X) - 0.5 * tr2(X) ** 2) for X in (rand_sl(3) for _ in range(5))]
errs += [abs(tr4(X) - 0.5 * tr2(X) ** 2) for X in (rand_sl(2) for _ in range(5))]
print(f"  SU(2), SU(3): tr X^4 = (1/2)(tr X^2)^2 identically (max error {max(errs):.1e}): no independent quartic Casimir")
print()


def ps_sample():
    Am, Bm, Cm = rand_sl(4), rand_sl(2), rand_sl(2)
    adj = tr_adj_sl(Am) + tr_adj_sl(Bm) + tr_adj_sl(Cm)
    R1 = np.kron(Am, np.eye(2)) + np.kron(np.eye(4), Bm)        # (4,2,1)
    R2 = np.kron(-Am.T, np.eye(2)) + np.kron(np.eye(4), Cm)     # (4bar,1,2)
    m16 = tr4(R1) + tr4(R2)
    ta, tb, tc = tr2(Am), tr2(Bm), tr2(Cm)
    mono = [tr4(Am), ta ** 2, ta * tb, ta * tc, tb ** 2, tc ** 2, tb * tc]
    return mono, adj, m16


rows = [ps_sample() for _ in range(60)]
Mx = np.array([r[0] for r in rows]); yadj = np.array([r[1] for r in rows]); y16 = np.array([r[2] for r in rows])
names = ["tr A^4", "(tr A^2)^2", "trA^2 trB^2", "trA^2 trC^2", "(tr B^2)^2", "(tr C^2)^2", "trB^2 trC^2"]
print(f"  monomial basis {names}; design-matrix rank {np.linalg.matrix_rank(Mx)} of 7 (independent)")
cadj, res1, _, _ = np.linalg.lstsq(Mx, yadj, rcond=None)
c16, res2, _, _ = np.linalg.lstsq(Mx, y16, rcond=None)
fit_err = max(np.max(abs(Mx @ cadj - yadj) / abs(yadj)), np.max(abs(Mx @ c16 - y16) / abs(y16)))
print(f"  Tr_adj X^4 coefficients: {np.round(cadj, 6)}")
print(f"  tr_16 X^4  coefficients: {np.round(c16, 6)}   (max relative fit residual {fit_err:.1e})")
print("  Anomaly = Tr_adj X^4 - s tr_16 X^4 with s = w n_g (w = weight per Weyl fermion, n_g families).")
s_star = cadj[0] / c16[0]
print(f"  single-trace tr A^4 cancels iff s = {s_star:.6f}  (w = 1: n_g = 2;  w = 1/2: n_g = 4;  never n_g = 3)")
for s in (s_star, 3.0, 1.5):
    c = cadj - s * c16
    Q = np.array([[c[1], c[2] / 2, c[3] / 2], [c[2] / 2, c[4], c[6] / 2], [c[3] / 2, c[6] / 2, c[5]]])
    ev = np.linalg.eigvalsh(Q)
    print(f"  s = {s:.3f}: single-trace coefficient {c[0]:+.3f};  double-trace form in (tr A^2, tr B^2, tr C^2) = "
          f"{np.round(Q, 3).tolist()}, eigenvalues {np.round(ev, 3)}, rank {np.linalg.matrix_rank(Q, tol=1e-8)}")
print("  One axion cancels only a rank-one (perfect-square) double-trace form, and only once the single-trace term is gone.")
