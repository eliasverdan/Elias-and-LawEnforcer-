"""Inventory check (28 Sep 2026, agent 'inventory'): family structure of the KO-6 finite Dirac menu.

Question: the one-family menu (odd, Hermitian, J_+-real operators on S = C^32) is Sym^2(16) = 10 + 126 (272 real);
the 120 is absent. Does that survive with N_f families, H_F = S (x) C^{N_f}, J = J_S (x) (complex conjugation)?

Analytic expectation: the menu on S (x) C^N is Sym^2(16 (x) C^N) = Sym^2(16)(x)Sym^2(C^N) + Lambda^2(16)(x)Lambda^2(C^N),
real dimension 272*N(N+1)/2 + 240*N(N-1)/2; for N = 2: 816 + 240 = 1056.  The family-antisymmetric part is 120-type.

Checks (N = 2 to keep the SVD small):
  K1 one-family menu dimension 272 (control, reproduces step2_result.md / Reading A Thm menu);
  K2 two-family menu dimension 1056;
  K3 family-symmetric part spans 3*272 = 816, family-antisymmetric part spans 240, and each antisymmetric
     family block A_01 is odd, anti-Hermitian and J_+-real (i.e. i*A_01 lies in the Lambda^2(16) = 120 menu);
  K4 the colour-universal Dirac direction (1 (x) gamma, the (1,2,2) channel of dirac_menu.py) with a purely
     antisymmetric complex family matrix Y (the Chamseddine-Connes form X_LR (x) Y + X_RL (x) Y^dag + J-image)
     is odd, Hermitian and J-real on S (x) C^2, i.e. an admissible finite Dirac operator: the (1,2,2) Yukawa of
     several families is an arbitrary complex matrix (10-type symmetric part + 120-type antisymmetric part).
Imports scripts/fst_check2.py unchanged (prints its own control lines).  No existing file is modified.
"""
import sys, pathlib
import numpy as np

SCRIPTS = pathlib.Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import fst_check2 as F2  # noqa: E402

N = 32
chi, C, Cinv = F2.chi, F2.C, F2.Cinv
chi_p, PL, PR = F2.chi_p, F2.PL, F2.PR
I8, g4 = F2.I8, F2.g4
P4 = (np.eye(N) + chi_p) / 2          # particle ("4") colour-chirality half
TOL = 1e-9


def close(a, b, tol=TOL):
    return np.max(np.abs(a - b)) < tol


def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def rank_real(mats, tol=1e-8):
    if not mats:
        return 0
    A = np.array([vec(m) for m in mats])
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


def menu_basis(nf):
    n = N * nf
    chib = np.kron(chi, np.eye(nf))
    Cb, Cbi = np.kron(C, np.eye(nf)), np.kron(Cinv, np.eye(nf))
    Pp = np.where(np.diag(chib).real > 0.5)[0]
    Pm = np.where(np.diag(chib).real < -0.5)[0]
    gens = []
    for r in Pp:
        for c in Pm:
            E = np.zeros((n, n), complex)
            E[r, c] = 1.0
            for Y in (E, 1j * E):
                Z = (Y + Y.conj().T) / 2
                Z = (Z + Cb @ np.conj(Z) @ Cbi) / 2
                gens.append(Z)
    A = np.array([vec(z) for z in gens])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > 1e-8 * max(1.0, s[0])))
    basis = [b[:n * n].reshape(n, n) + 1j * b[n * n:].reshape(n, n) for b in vt[:k]]
    return basis, chib, Cb, Cbi


print("\n=== K1: one-family menu ===")
W1, _, _, _ = menu_basis(1)
print("real dim (expect 272):", len(W1))

print("\n=== K2: two-family menu, H_F = S (x) C^2, J = J_S (x) conj ===")
W2, chib, Cb, Cbi = menu_basis(2)
print("real dim (expect 272*3 + 240*1 = 1056):", len(W2))
print("all odd:", all(close(w @ chib + chib @ w, 0 * w) for w in W2[:50]),
      " Hermitian:", all(close(w, w.conj().T) for w in W2[:50]),
      " J-real:", all(close(Cb @ np.conj(w) @ Cbi, w) for w in W2[:50]), "(first 50 checked)")


def fam_block(D, a, b, nf=2):
    return D[a::nf, b::nf]          # kron(S_op, fam_op): index = s*nf + f


print("\n=== K3: split into family-symmetric and family-antisymmetric parts ===")
sym_ops, anti_ops, anti_blocks = [], [], []
E = [[np.zeros((2, 2)) for _ in range(2)] for _ in range(2)]
for a in range(2):
    for b in range(2):
        E[a][b][a, b] = 1.0
for D in W2:
    S = sum(np.kron((fam_block(D, a, b) + fam_block(D, b, a)) / 2, E[a][b]) for a in range(2) for b in range(2))
    A = sum(np.kron((fam_block(D, a, b) - fam_block(D, b, a)) / 2, E[a][b]) for a in range(2) for b in range(2))
    sym_ops.append(S)
    anti_ops.append(A)
    anti_blocks.append((fam_block(D, 0, 1) - fam_block(D, 1, 0)) / 2)
print("span of family-symmetric parts (expect 816):", rank_real(sym_ops))
print("span of family-antisymmetric parts (expect 240):", rank_real(anti_ops))
nz = [x for x in anti_blocks if np.max(np.abs(x)) > 1e-8]
print("antisymmetric blocks A_01: odd", all(close(x @ chi + chi @ x, 0 * x) for x in nz),
      "; anti-Hermitian", all(close(x, -x.conj().T) for x in nz),
      "; J_+-real", all(close(C @ np.conj(x) @ Cinv, x) for x in nz),
      "; span (expect 240 = real dim of Lambda^2(16)):", rank_real(anti_blocks))
# i*A_01 must NOT be J_+-real (it is anti-J-real): the Lambda^2 menu is i x (odd anti-Hermitian J_+-real)
x0 = nz[0]
print("i*A_01 Hermitian:", close(1j * x0, (1j * x0).conj().T), "; i*A_01 anti-J_+-real:",
      close(C @ np.conj(1j * x0) @ Cinv, -(1j * x0)))

print("\n=== K4: colour-universal (1,2,2) Dirac direction with an antisymmetric complex family matrix ===")
X = 1j * np.kron(I8, g4[3])            # dirac_menu.py's colour-diagonal Dirac direction (odd, Hermitian, J-real)
print("one-family direction: odd", close(X @ chi + chi @ X, 0 * X), " Hermitian", close(X, X.conj().T),
      " J-real", close(C @ np.conj(X) @ Cinv, X))
X_LR = PL @ P4 @ X @ P4 @ PR           # particle L <- R block
X_RL = X_LR.conj().T
rng = np.random.default_rng(20260928)
z = rng.normal() + 1j * rng.normal()
Y = np.array([[0, z], [-z, 0]])        # antisymmetric, complex
Dp = np.kron(X_LR, Y) + np.kron(X_RL, Y.conj().T)
D = Dp + Cb @ np.conj(Dp) @ Cbi        # add the J-image (antiparticle sector)
print("D odd:", close(D @ chib + chib @ D, 0 * D), " Hermitian:", close(D, D.conj().T),
      " J-real:", close(Cb @ np.conj(D) @ Cbi, D), " norm:", round(float(np.linalg.norm(D)), 6))
# projection onto the menu (should reproduce D) and its family-antisymmetric part (should be all of D)
coef = np.array([np.real(np.vdot(w, D)) for w in W2])
Dproj = sum(c * w for c, w in zip(coef, W2))
print("D lies in the two-family menu (projection residual):", float(np.max(np.abs(D - Dproj))))
Aof = sum(np.kron((fam_block(D, a, b) - fam_block(D, b, a)) / 2, E[a][b]) for a in range(2) for b in range(2))
print("|family-antisymmetric part| / |D| (expect 1):", round(float(np.linalg.norm(Aof) / np.linalg.norm(D)), 12))
# a symmetric complex Y gives a purely family-symmetric operator (control)
Ys = np.array([[z, 0.3], [0.3, 1.0]])
Dps = np.kron(X_LR, Ys) + np.kron(X_RL, Ys.conj().T)
Ds = Dps + Cb @ np.conj(Dps) @ Cbi
Aofs = sum(np.kron((fam_block(Ds, a, b) - fam_block(Ds, b, a)) / 2, E[a][b]) for a in range(2) for b in range(2))
print("control, symmetric Y: J-real", close(Cb @ np.conj(Ds) @ Cbi, Ds), "; |antisym part|/|D| (expect 0):",
      round(float(np.linalg.norm(Aofs) / np.linalg.norm(Ds)), 12))
print("\nDONE")
