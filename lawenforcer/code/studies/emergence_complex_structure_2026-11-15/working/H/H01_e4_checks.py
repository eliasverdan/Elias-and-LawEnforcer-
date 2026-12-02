"""H01 - Scoping EMJ, Agent H, question E4: numerical checks (15 Nov 2026).

Plain numpy. No inputs, writes only its own log next to it (H01_run1_output.txt via shell redirect).

Conventions. V = Sym^2(R^4) at a point, DeWitt lambda = -1/2:
    G_g(h,k) = tr(g^-1 h g^-1 k) - 1/2 tr(g^-1 h) tr(g^-1 k).
In a Q_E-orthonormal basis of the Lorentzian fibre, G = diag(+1 x6, -1 x4) = R_n (observer majorant) and Q_E = 1.
A complex structure J on a real quadratic space (W, B) is "B-orthogonal" if J^2 = -1 and J^T B J = B.

Checks:
 C1  signature parity: B-orthogonal J exist iff both inertia numbers are even. Numerical search for (10,0), (6,4),
     (9,1), (5,5) (gradient descent on |J^2+1|^2 + |J^T B J - B|^2, many starts).
 C2  real index r = dim_C(W cap sigma W) of random maximal isotropic W in C^10 for the real forms (10,0), (9,1),
     (6,4), (5,5): generic values and parity r = q mod 2.
 C3  the geometric slice of the 13 Oct KSW path g = diag(e^{i th},1,1,1), F = e^{i th/2} G_g on real h:
     inertia of Re F and Im F, and whether some non-degenerate real combination cos(a) Re F + sin(a) Im F has
     odd-odd inertia (then no real F-orthogonal J exists at that theta).
 C4  convergent-slice ball (13 Oct sec. 4.1): Gamma_Y = (1 + iY) Gamma_0 with E = 1. For Y = tJ, J E-orthogonal:
     Re F|Gamma = (1 - t^2) 1; at t = 1 F|Gamma = 0, the holomorphic volume factor det(1 + iJ) = 0 and Gamma_J is a
     complex subspace (i Gamma_J = Gamma_J); the Gaussian times det(1+itJ) is t-independent (= pi^5).
 C5  D5's class inside SO(10)/U(5): tangent dimensions at a block J (20 vs 8), J-stabiliser in PS (13), and for
     Haar-random E-orthogonal J: |[J, R_n]| and dim(PS cap u(5)_J), both orientation components.
 C6  Einstein instantons at fixed Lambda: |S_E| in units Mbar^4/V for S^4, CP^2, S^2 x S^2, and the S^4 advantage
     at the record's V_0 = 1.1156e-10 Mbar^4.
"""
import numpy as np

rng = np.random.default_rng(20261115)
np.set_printoptions(precision=4, suppress=True)
OUT = []


def say(s=""):
    print(s)


def check(cid, statement, passed, measured=""):
    flag = "PASS" if passed else "FAIL"
    OUT.append((cid, passed))
    say(f"[{flag}] {cid}: {statement}")
    if measured:
        say(f"        measured: {measured}")


def inertia(S, tol=1e-9):
    w = np.linalg.eigvalsh((S + S.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


# ----------------------------------------------------------------------------- C1
def search_orthogonal_J(p, q, starts=24, iters=4000):
    n = p + q
    B = np.diag([1.0] * p + [-1.0] * q)
    best = np.inf
    for s in range(starts):
        M = rng.normal(size=(n, n)) / np.sqrt(n)
        lr = 0.02
        f_old = np.inf
        for it in range(iters):
            A = M @ M + np.eye(n)
            C = M.T @ B @ M - B
            f = (A * A).sum() + (C * C).sum()
            gA = 2 * (A @ M.T + M.T @ A)
            gC = 4 * (B @ M @ C)
            g = gA + gC
            # simple backtracking
            step = lr
            while True:
                Mn = M - step * g
                An = Mn @ Mn + np.eye(n)
                Cn = Mn.T @ B @ Mn - B
                fn = (An * An).sum() + (Cn * Cn).sum()
                if fn <= f or step < 1e-8:
                    break
                step *= 0.5
            M = Mn
            lr = min(step * 1.5, 0.2)
            if abs(f_old - fn) < 1e-16 and fn < 1e-20:
                break
            f_old = fn
        best = min(best, fn)
    return best


say("=" * 100)
say("C1  signature parity of orthogonal complex structures")
res = {}
for (p, q) in [(10, 0), (6, 4), (9, 1), (5, 5)]:
    res[(p, q)] = search_orthogonal_J(p, q)
    say(f"    ({p},{q}): best residual |J^2+1|^2+|J^T B J - B|^2 over 24 starts = {res[(p, q)]:.3e}")
check("C1.a", "(10,0) and (6,4) admit B-orthogonal J (residual < 1e-12)",
      res[(10, 0)] < 1e-12 and res[(6, 4)] < 1e-12, f"{res[(10, 0)]:.2e}, {res[(6, 4)]:.2e}")
check("C1.b", "(9,1) and (5,5) admit none (residual stays > 1e-2; proof: Re of a Hermitian form has even-even "
      "inertia)", res[(9, 1)] > 1e-2 and res[(5, 5)] > 1e-2, f"{res[(9, 1)]:.3e}, {res[(5, 5)]:.3e}")

# ----------------------------------------------------------------------------- C2
say("=" * 100)
say("C2  real index of maximal isotropic subspaces (pure spinors) for each real form of (C^10, sum z^2)")


def cayley_complex_orthogonal(n):
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    A = (A - A.T) / 2 * 0.7
    I = np.eye(n)
    return (I - A) @ np.linalg.inv(I + A)


def sigma(p, q):
    # conjugation fixing {(x_1..x_p, i y_1..i y_q)}: z_j -> conj(z_j) (j<=p), -conj(z_j) (j>p)
    s = np.array([1.0] * p + [-1.0] * q)
    return lambda W: (s[:, None] * W.conj())


def real_index(W, p, q, tol=1e-8):
    SW = sigma(p, q)(W)
    sv = np.linalg.svd(np.hstack([W, SW]), compute_uv=False)
    rank = int((sv > tol * sv[0]).sum())
    return W.shape[1] + SW.shape[1] - rank


n = 10
W0 = np.zeros((n, 5), dtype=complex)
for k in range(5):
    W0[2 * k, k] = 1
    W0[2 * k + 1, k] = 1j
O = cayley_complex_orthogonal(n)
print("    isotropy check |W^T W| for a sample:", np.abs((O @ W0).T @ (O @ W0)).max())
counts = {}
for (p, q) in [(10, 0), (9, 1), (6, 4), (5, 5)]:
    vals = []
    for s in range(300):
        O = cayley_complex_orthogonal(n)
        W = O @ W0
        vals.append(real_index(W, p, q))
    counts[(p, q)] = {v: vals.count(v) for v in sorted(set(vals))}
    say(f"    ({p},{q}): real indices over 300 random pure spinors: {counts[(p, q)]}")
check("C2.a", "(10,0): every pure spinor has real index 0", set(counts[(10, 0)]) == {0})
check("C2.b", "(9,1): every pure spinor has real index 1 (no real-index-0 pure spinor exists)",
      set(counts[(9, 1)]) == {1})
check("C2.c", "(5,5): generic real index 1 (odd)", all(v % 2 == 1 for v in counts[(5, 5)]))
check("C2.d", "(6,4): generic real index 0 (even values only)", all(v % 2 == 0 for v in counts[(6, 4)]))

# block (majorant-commuting) J on (6,4): +i eigenspace, real index 0
J6 = np.kron(np.eye(3), np.array([[0, -1], [1, 0]]))
J4 = np.kron(np.eye(2), np.array([[0, -1], [1, 0]]))
Jb = np.block([[J6, np.zeros((6, 4))], [np.zeros((4, 6)), J4]]).astype(float)
G64 = np.diag([1.0] * 6 + [-1.0] * 4)
D = np.diag([1] * 6 + [1j] * 4)  # x,y real coords -> z = (x, i y)
w, v = np.linalg.eig(Jb.astype(complex))
Wp = v[:, np.abs(w - 1j) < 1e-9]
Wz = D @ Wp
check("C2.e", "block J (J6+J4) is G-orthogonal on (6,4) and its pure spinor has real index 0",
      np.allclose(Jb.T @ G64 @ Jb, G64) and real_index(Wz, 6, 4) == 0 and np.abs(Wz.T @ Wz).max() < 1e-12,
      f"real index {real_index(Wz, 6, 4)}")

# ----------------------------------------------------------------------------- C3
say("=" * 100)
say("C3  geometric slice of the KSW path: F = e^{i th/2} G_g on real symmetric h, g = diag(e^{i th},1,1,1)")


def sym_basis():
    B = []
    for a in range(4):
        for b in range(a, 4):
            M = np.zeros((4, 4))
            if a == b:
                M[a, a] = 1.0
            else:
                M[a, b] = M[b, a] = 1 / np.sqrt(2)
            B.append(M)
    return B


SB = sym_basis()


def F_geom(th):
    g = np.diag([np.exp(1j * th), 1, 1, 1])
    gi = np.linalg.inv(g)
    Fm = np.zeros((10, 10), dtype=complex)
    for a in range(10):
        for b in range(10):
            h, k = SB[a], SB[b]
            Fm[a, b] = np.trace(gi @ h @ gi @ k) - 0.5 * np.trace(gi @ h) * np.trace(gi @ k)
    return np.exp(1j * th / 2) * Fm


ok_re, ok_im, ok_none = True, True, True
for th in np.linspace(0, np.pi, 181):
    Fm = F_geom(th)
    ire, iim = inertia(Fm.real), inertia(Fm.imag)
    if th < np.pi - 1e-9 and ire[:2] != (9, 1):
        ok_re = False
    if th > 1e-9 and iim[:2] != (6, 4):
        ok_im = False
    # existence obstruction: some non-degenerate real combination with odd-odd inertia
    obstructed = False
    for a in np.linspace(0, np.pi, 90, endpoint=False):
        S = np.cos(a) * Fm.real + np.sin(a) * Fm.imag
        pp, qq, zz = inertia(S)
        if zz == 0 and pp % 2 == 1 and qq % 2 == 1:
            obstructed = True
            break
    if th < np.pi - 1e-9 and not obstructed:
        ok_none = False
    if abs(th - np.pi) < 1e-9:
        end_obstructed = obstructed
say(f"    theta = 0: Re F inertia {inertia(F_geom(0.0).real)};  theta = pi/2: Re {inertia(F_geom(np.pi/2).real)}, "
    f"Im {inertia(F_geom(np.pi/2).imag)};  theta = pi: Im F inertia {inertia(F_geom(np.pi).imag)}")
check("C3.a", "Re F has inertia (9,1) on [0, pi) (record ST02)", ok_re)
check("C3.b", "Im F has inertia (6,4) on (0, pi] (record ST02)", ok_im)
check("C3.c", "for every theta in [0, pi) a non-degenerate real combination has odd-odd inertia, so no real "
      "F-orthogonal complex structure exists anywhere on the geometric path except the Lorentzian end", ok_none)
check("C3.d", "at theta = pi (F = i G_Lorentz) no such obstruction: (6,4) admits orthogonal J", not end_obstructed)


def F_general(g):
    gi = np.linalg.inv(g)
    Fm = np.zeros((10, 10), dtype=complex)
    for a in range(10):
        for b in range(10):
            h, k = SB[a], SB[b]
            Fm[a, b] = np.trace(gi @ h @ gi @ k) - 0.5 * np.trace(gi @ h) * np.trace(gi @ k)
    return Fm  # the overall weight sqrt(det g) is a phase times a modulus: irrelevant for the obstruction


def obstructed_form(Fm, na=180):
    for a in np.linspace(0, np.pi, na, endpoint=False):
        S = np.cos(a) * Fm.real + np.sin(a) * Fm.imag
        pp, qq, zz = inertia(S)
        if zz == 0 and pp % 2 == 1 and qq % 2 == 1:
            return True
    return False


# random KSW-allowable complex metrics g = R diag(e^{i t_k}) R^T, R real orthogonal, sum |t_k| < pi
n_ok, n_tot, worst = 0, 0, None
for s in range(400):
    t = rng.uniform(-1, 1, size=4)
    t = t / np.abs(t).sum() * rng.uniform(0.0, 0.999) * np.pi
    Q, _ = np.linalg.qr(rng.normal(size=(4, 4)))
    g = Q @ np.diag(np.exp(1j * t)) @ Q.T
    n_tot += 1
    if obstructed_form(F_general(g)):
        n_ok += 1
    else:
        worst = (np.abs(t).sum(), t)
say(f"    random allowable complex metrics: obstruction found in {n_ok}/{n_tot}"
    + ("" if worst is None else f"; unobstructed example sum|arg| = {worst[0]:.4f}, args {worst[1]}"))
check("C3.e", "sampled interior of the KSW domain (400 random allowable complex metrics): a non-degenerate "
      "odd-odd real combination of Re F, Im F exists, so no real F-orthogonal J", n_ok == n_tot,
      f"{n_ok}/{n_tot}")

# extreme corners of the KSW domain (phases concentrated, close to the boundary sum |arg| = pi)
corners = []
for d in (0.05, 0.01, 0.002):
    corners += [(np.pi - d, 0, 0, 0), (np.pi / 2 - d, np.pi / 2 - d, 0, 0), (np.pi / 2 - d, -(np.pi / 2 - d), 0, 0),
                (np.pi / 3, np.pi / 3, np.pi / 3 - d, 0), (np.pi / 4, np.pi / 4, np.pi / 4, np.pi / 4 - d),
                (np.pi / 4, -np.pi / 4, np.pi / 4, -(np.pi / 4 - d)), (2 * np.pi / 3 - d, -np.pi / 3, 0, 0)]
res_c = []
for t in corners:
    g = np.diag(np.exp(1j * np.array(t)))
    res_c.append(obstructed_form(F_general(g), na=720))
say(f"    INFO (not a check): the sufficient odd-odd test finds an obstruction at {sum(res_c)}/{len(res_c)} corner "
    f"metrics (sum |arg| up to pi - 0.002). The test is sufficient, not necessary; the corners it leaves open are "
    f"decided by the direct minimisation in H02_ksw_corners.py (run 1: no F-orthogonal J at any of them, residuals "
    f"0.64-0.98 against 7e-25 at the Lorentzian control).")

# ----------------------------------------------------------------------------- C4
say("=" * 100)
say("C4  the convergent-slice ball and its pure-spinor boundary points (E = 1 on Gamma_0 = tetrad slice)")


def random_SO(n):
    Q, R = np.linalg.qr(rng.normal(size=(n, n)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q


Jstd = np.kron(np.eye(5), np.array([[0, -1], [1, 0]])).astype(float)
Om = random_SO(10)
J = Om @ Jstd @ Om.T
I10 = np.eye(10)
okA, okB = True, True
vals = []
for t in [0.0, 0.5, 0.9, 0.99, 0.999]:
    P = I10 + 1j * t * J                     # basis of Gamma_{tJ} (columns), real coordinates x in R^10
    Gram = P.T @ P                           # F restricted (complex bilinear)
    okA &= np.allclose(Gram.real, (1 - t * t) * I10, atol=1e-10) and np.allclose(Gram.imag, 0, atol=1e-10)
    hv = np.linalg.det(P)                    # holomorphic volume factor
    okB &= abs(hv - (1 - t * t) ** 5) < 1e-9
    if t < 1:
        # Gaussian int exp(-x^T Gram x) dx = pi^5 / sqrt(det Gram); Gram real here
        gauss = np.pi ** 5 / np.sqrt(np.linalg.det(Gram.real))
        vals.append(gauss * hv.real)
check("C4.a", "Re F|Gamma_{tJ} = (1 - t^2) 1 and Im F|Gamma_{tJ} = 0 (convergent for t < 1)", okA)
check("C4.b", "holomorphic volume factor det(1 + i t J) = (1 - t^2)^5", okB)
check("C4.c", "Gaussian x holomorphic measure is t-independent (= pi^5)", np.allclose(vals, np.pi ** 5),
      f"{np.array(vals) / np.pi ** 5}")
P1 = I10 + 1j * J
GJ = np.vstack([P1.real, P1.imag])           # real 20 x 10 basis of Gamma_J
GiJ = np.vstack([(1j * P1).real, (1j * P1).imag])
rk = np.linalg.matrix_rank(np.hstack([GJ, GiJ]), tol=1e-9)
check("C4.d", "at t = 1: F|Gamma_J = 0, det(1 + iJ) = 0 and i Gamma_J = Gamma_J (real rank of Gamma_J + i Gamma_J "
      "is 10, not 20): a complex isotropic 5-plane = the pure spinor of J, not a totally real cycle",
      np.allclose(P1.T @ P1, 0, atol=1e-10) and abs(np.linalg.det(P1)) < 1e-10 and rk == 10, f"rank {rk}")

# ----------------------------------------------------------------------------- C5
say("=" * 100)
say("C5  D5's class inside SO(10)/U(5) (Q_E-orthonormal basis, R_n = diag(1x6, -1x4))")


def so_basis(n):
    B = []
    for a in range(n):
        for b in range(a + 1, n):
            M = np.zeros((n, n))
            M[a, b], M[b, a] = 1, -1
            B.append(M)
    return B


so10 = so_basis(10)
Rn = np.diag([1.0] * 6 + [-1.0] * 4)
PS = [X for X in so10 if np.allclose(X @ Rn, Rn @ X)]
say(f"    dim so(10) = {len(so10)}, dim PS = so(6)+so(4) = {len(PS)}")


def null_dim(basis, fmap, tol=1e-9):
    Mx = np.array([fmap(X).ravel() for X in basis]).T
    sv = np.linalg.svd(Mx, compute_uv=False)
    return len(basis) - int((sv > tol * max(1.0, sv[0])).sum())


def rank_of(basis, fmap, tol=1e-9):
    return len(basis) - null_dim(basis, fmap, tol)


# tangent of SO(10)/U(5) at J: image of X -> [X, J] (dimension 45 - 25 = 20)
tan_full = rank_of(so10, lambda X: X @ Jb - Jb @ X)
tan_block = rank_of(PS, lambda X: X @ Jb - Jb @ X)
stab_PS = null_dim(PS, lambda X: X @ Jb - Jb @ X)
check("C5.a", "at a block J: orbit dimension 20 in SO(10)/U(5), 8 in the majorant-compatible family "
      "(CP^3 x CP^1); codimension 12", tan_full == 20 and tan_block == 8, f"{tan_full}, {tan_block}")
check("C5.b", "J-stabiliser of a block J in PS has dimension 13 = u(3)+u(2) (record: Test U, line stabiliser)",
      stab_PS == 13, f"{stab_PS}")

Jstd_m = Jstd.copy()
Jstd_m[0:2, 0:2] *= -1                      # opposite orientation component
dims = {"+": [], "-": []}
comms = []
for s in range(200):
    Om = random_SO(10)
    for lab, J0 in (("+", Jstd), ("-", Jstd_m)):
        Jr = Om @ J0 @ Om.T
        dims[lab].append(null_dim(PS, lambda X: X @ Jr - Jr @ X))
        comms.append(np.linalg.norm(Jr @ Rn - Rn @ Jr))
say(f"    Haar-random E-orthogonal J: dim(PS cap u(5)_J) counts: + {dict((d, dims['+'].count(d)) for d in set(dims['+']))}"
    f",  - {dict((d, dims['-'].count(d)) for d in set(dims['-']))};  min |[J,R_n]| = {min(comms):.3f}")
check("C5.c", "a Haar-random (SO(10)-invariant) choice of J is never majorant-compatible (min |[J,R_n]| > 0.5 in "
      "400 draws) and keeps only a small PS stabiliser", min(comms) > 0.5 and max(dims["+"] + dims["-"]) <= 3,
      f"max stabiliser dim {max(dims['+'] + dims['-'])}")

# ----------------------------------------------------------------------------- C6
say("=" * 100)
say("C6  Einstein instantons at fixed Lambda (Ric = Lambda g): volumes and |S_E| in units of Mbar^4 / V")
vol = {"S^4": 24 * np.pi ** 2, "CP^2": 18 * np.pi ** 2, "S^2xS^2": 16 * np.pi ** 2}   # times Lambda^-2
# S_E = -Lambda Vol / (8 pi G) = -Vol(Lambda=1 units) * Mbar^4/V  with Lambda = V/Mbar^2, 8 pi G = 1/Mbar^2
V0 = 1.1156e-10
for k, c in vol.items():
    say(f"    {k:8s}: Vol = {c / np.pi ** 2:.0f} pi^2 / Lambda^2, |S_E| = {c / np.pi ** 2:.0f} pi^2 Mbar^4/V"
        f" = {c / V0:.3e} at V0")
dCP2 = (vol["S^4"] - vol["CP^2"]) / V0
dS2S2 = (vol["S^4"] - vol["S^2xS^2"]) / V0
say(f"    S^4 beats CP^2 by exp({dCP2:.3e}) and S^2xS^2 by exp({dS2S2:.3e}) at V0 = {V0}")
check("C6.a", "S^4 (no almost complex structure) dominates the Kaehler-Einstein instantons CP^2, S^2xS^2 "
      "(ratios 3/4, 2/3 of the exponent)", dCP2 > 1e11 and dS2S2 > 1e11, f"{dCP2:.2e}, {dS2S2:.2e}")

say("=" * 100)
npass = sum(1 for _, p in OUT if p)
say(f"TOTAL: {npass}/{len(OUT)} checks pass")
