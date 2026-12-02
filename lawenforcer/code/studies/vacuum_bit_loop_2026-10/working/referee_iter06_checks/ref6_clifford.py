"""Referee check for ITER_06 card I6-04 (the full even Clifford algebra Cl^0(V), V = R^{6,4}).

Claims checked:
 C1  Cl^0(6,4) has real dimension 512; its centre is spanned by 1 and the volume element w, with w^2 = -1;
     complexified it is M_16(C) + M_16(C) (block-diagonal on the two w-eigenspaces 16 and 16').
 C2  As a REAL algebra it maps onto M_16(C) on the 16 (so Cl^0(V) = M_16(C) as a real algebra, centre R + Rw = C),
     and it is closed under the Hilbert adjoint, so its unitary group is ONE U(16), acting on the 16 by u and on the
     16' by a representation equivalent to conj(u) (checked: the 16' restriction is the conjugate representation).
 C3  Cl^0(V) commutes with w (total chirality) but its cross bivectors Gamma_i Gamma'_a (i in V+, a in V-) anticommute
     with the block chiralities chi_+ and chi_-; Cl^0(V+) (x) Cl^0(V-) = M_8(C) + M_8(C) (real dim 256) contains
     End(C^4 (x) C^2_R) = M_8(C) on the right-handed half of the 16, whose unitary group is the accidental U(8).
 C4  Odd fluctuations: for a, b in Cl^0(V) and any D odd under gamma = -i w, a[D, b] is odd.
 C5  Order zero: with the real structure J of Cl(6,4) = M_32(R) (J Gamma' J^-1 = Gamma', J swaps 16 and 16'), the
     natural unital action of Cl^0(V) violates [a, J b^* J^-1] = 0; and for ANY unital action of the simple algebra
     M_16(C) on the 32 with J exchanging the halves, the right action restricted to the 16 is a full matrix algebra, so
     it cannot commute with the left action (commutant of M_16(C) on C^16 is C).
Conventions: Euclidean Cl(10) gammas G_1..G_10 (Hermitian, square +1), V+ = 1..6, V- = 7..10, (6,4) generators
G'_i = G_i (i <= 6), G'_a = i G_a (a >= 7).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import itertools
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
from scipy.linalg import null_space  # noqa: E402

T0 = time.time()
rng = np.random.default_rng(61018)
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron_all(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


G = []
for k in range(5):
    pre = [s3] * k
    post = [I2] * (4 - k)
    G.append(kron_all(pre + [s1] + post))
    G.append(kron_all(pre + [s2] + post))
N = 32
Id = np.eye(N, dtype=complex)
ok = all(np.allclose(G[i] @ G[j] + G[j] @ G[i], 2 * Id * (i == j)) for i in range(10) for j in range(10))
check("Euclidean Cl(10) gammas anticommute, square +1", ok)
Gp = [G[i] if i < 6 else 1j * G[i] for i in range(10)]
ok = all(np.allclose(Gp[i] @ Gp[i], (1 if i < 6 else -1) * Id) for i in range(10))
check("(6,4) generators: six square +1, four square -1", ok)

# ---------------------------------------------------------------- C1: Cl^0, centre, complexification
basis = []
labels = []
for r in range(0, 11, 2):
    for I in itertools.combinations(range(10), r):
        m = Id.copy()
        for i in I:
            m = m @ Gp[i]
        basis.append(m)
        labels.append(I)
B = np.array([np.concatenate([b.real.ravel(), b.imag.ravel()]) for b in basis])
rk = np.linalg.matrix_rank(B, tol=1e-9)
check("C1 Cl^0(6,4): 512 even products, real rank 512", len(basis) == 512 and rk == 512, f"rank {rk}")
w = Id.copy()
for i in range(10):
    w = w @ Gp[i]
check("C1 volume element w' = G'_1...G'_10 equals the Euclidean G_1...G_10", np.allclose(w, np.linalg.multi_dot(G)))
check("C1 w^2 = -1", np.allclose(w @ w, -Id))
comm_ok = all(np.allclose(w @ b, b @ w) for b in basis)
check("C1 w commutes with every element of Cl^0 (central)", comm_ok)
# centre of the real algebra: solve [z, b] = 0 for z in real span of basis, for b over generators of Cl^0 (bivectors)
biv = [basis[k] for k, I in enumerate(labels) if len(I) == 2]
Az = np.zeros((512, 512))
for b in biv:
    Rb = np.array([np.concatenate([(x @ b - b @ x).real.ravel(), (x @ b - b @ x).imag.ravel()]) for x in basis]).T
    Az += Rb.T @ Rb
evz = np.linalg.eigvalsh(Az)
ns = np.zeros((512, int(np.sum(evz < 1e-8 * evz.max()))))
check("C1 centre of the real algebra Cl^0(6,4) has real dimension 2 (spanned by 1 and w)", ns.shape[1] == 2,
      f"dim {ns.shape[1]}")
ev, U = np.linalg.eig(w)
Pp = U[:, np.isclose(ev, 1j)]
Pm = U[:, np.isclose(ev, -1j)]
Qp, _ = np.linalg.qr(Pp)
Qm, _ = np.linalg.qr(Pm)
check("C1 w-eigenspaces +i and -i have dimension 16 each", Qp.shape[1] == 16 and Qm.shape[1] == 16)
off = max(np.abs(Qm.conj().T @ b @ Qp).max() for b in basis)
check("C1 Cl^0 is block-diagonal on 16 (+) 16' (no element maps 16 to 16')", off < 1e-12, f"max {off:.1e}")
Cp = np.array([(Qp.conj().T @ b @ Qp).ravel() for b in basis])
Cm = np.array([(Qm.conj().T @ b @ Qm).ravel() for b in basis])
rkCp = np.linalg.matrix_rank(Cp, tol=1e-9)
rkC = np.linalg.matrix_rank(np.hstack([Cp, Cm]), tol=1e-9)
check("C1 complex span of Cl^0 restricted to 16 is all of M_16(C) (complex rank 256)", rkCp == 256, f"{rkCp}")
check("C1 complexification: complex span on 16 (+) 16' has complex rank 512 = M_16(C) + M_16(C)", rkC == 512,
      f"{rkC}")

# ---------------------------------------------------------------- C2: the real algebra on the 16; unitary group
Rp = np.array([np.concatenate([(Qp.conj().T @ b @ Qp).real.ravel(), (Qp.conj().T @ b @ Qp).imag.ravel()])
               for b in basis])
rkR = np.linalg.matrix_rank(Rp, tol=1e-9)
check("C2 the REAL algebra Cl^0(6,4) restricted to the 16 has real rank 512 = dim_R M_16(C): onto, injective",
      rkR == 512, f"{rkR}")
adj_ok = True
for b in biv:
    if not np.allclose(b.conj().T, b) and not np.allclose(b.conj().T, -b):
        adj_ok = False
check("C2 every bivector is Hermitian or anti-Hermitian: Cl^0 is a *-subalgebra (closed under Hilbert adjoint)", adj_ok)
# Is the 16' representation the conjugate of the 16 one? Test: the map b|16 -> b|16' is C-linear or C-antilinear
# w.r.t. the complex structure given by w (w = +i on 16, -i on 16'). Equivalent: there is an invertible S with
# S conj(b|16) S^-1 = b|16' for all b. Solve S conj(X_b) - Y_b S = 0 on bivectors.
Xs = [Qp.conj().T @ b @ Qp for b in biv]
Ys = [Qm.conj().T @ b @ Qm for b in biv]
rowsS = []
n16 = 16
for X, Y in zip(Xs, Ys):
    # vec(S conj(X)) - vec(Y S) = (conj(X)^T (x) I - I (x) Y) vec(S)  (column-major vec)
    rowsS.append(np.kron(np.conj(X).T, np.eye(n16)) - np.kron(np.eye(n16), Y))
nsS = null_space(np.vstack(rowsS), rcond=1e-10)
rowsL = []
for X, Y in zip(Xs, Ys):
    rowsL.append(np.kron(X.T, np.eye(n16)) - np.kron(np.eye(n16), Y))
nsL = null_space(np.vstack(rowsL), rcond=1e-10)
check("C2 the 16' carries the CONJUGATE representation (intertwiner S conj(b) = b S exists, dim 1)",
      nsS.shape[1] == 1, f"conj-intertwiners {nsS.shape[1]}, linear intertwiners {nsL.shape[1]}")
check("C2 ... and not the same one (no C-linear intertwiner)", nsL.shape[1] == 0)
print("     => U(Cl^0(V)) = U(16), one copy, acting as u on the 16 and as conj(u) on the 16'.")

# ---------------------------------------------------------------- C3: block chiralities, U(8) on C^4 (x) C^2_R
chip = np.linalg.multi_dot(Gp[:6])           # V+ volume element
chim = np.linalg.multi_dot(Gp[6:])           # V- volume element
check("C3 chi_+^2 = -1 (V+ volume element, +-i on 4 / 4bar), chi_-^2 = +1 (+-1 on L / R)",
      np.allclose(chip @ chip, -Id) and np.allclose(chim @ chim, Id))
cross = [basis[k] for k, I in enumerate(labels) if len(I) == 2 and I[0] < 6 <= I[1]]
anti_p = all(np.allclose(c @ chip, -chip @ c) for c in cross)
anti_m = all(np.allclose(c @ chim, -chim @ c) for c in cross)
check("C3 the 24 cross bivectors G'_i G'_a anticommute with chi_+ and with chi_-", len(cross) == 24 and anti_p and anti_m)
check("C3 ... and commute with w = chi_+ chi_- (up to a constant)",
      all(np.allclose(c @ w, w @ c) for c in cross) and np.allclose(w, chip @ chim))
evenpm = [b for b, I in zip(basis, labels) if sum(1 for i in I if i < 6) % 2 == 0]
check("C3 the even-even elements number 32 x 8 = 256", len(evenpm) == 256)
Ree = np.array([np.concatenate([(Qp.conj().T @ b @ Qp).real.ravel(), (Qp.conj().T @ b @ Qp).imag.ravel()])
                for b in evenpm])
check("C3 Cl^0(V+) (x) Cl^0(V-) restricted to the 16 has real rank 256 (= M_8(C) + M_8(C))",
      np.linalg.matrix_rank(Ree, tol=1e-9) == 256)
chim16 = Qp.conj().T @ chim @ Qp
evm, Um = np.linalg.eigh((chim16 + chim16.conj().T) / 2)
PR = Um[:, evm < 0]
PL = Um[:, evm > 0]
check("C3 on the 16, chi_- splits it 8 + 8 (the (4,2,1) and the right-handed (4bar,1,2) = C^4 (x) C^2_R)",
      PR.shape[1] == 8 and PL.shape[1] == 8)
# block of the algebra on the right-handed 8: P_R a P_R for a in Cl^0(V+) (x) Cl^0(V-) -- should be all of M_8(C)
blocks = np.array([np.concatenate([(PR.conj().T @ Qp.conj().T @ b @ Qp @ PR).real.ravel(),
                                   (PR.conj().T @ Qp.conj().T @ b @ Qp @ PR).imag.ravel()]) for b in evenpm])
# elements of the even-even algebra preserve chi_- (they commute with it), so these compressions are restrictions
check("C3 Cl^0(V+) (x) Cl^0(V-) restricted to C^4 (x) C^2_R is all of M_8(C) (real rank 128): it contains U(8)",
      np.linalg.matrix_rank(blocks, tol=1e-9) == 128)
dsum = [b for b, I in zip(basis, labels) if all(i < 6 for i in I) or all(i >= 6 for i in I)]
blocks2 = np.array([np.concatenate([(PR.conj().T @ Qp.conj().T @ b @ Qp @ PR).real.ravel(),
                                    (PR.conj().T @ Qp.conj().T @ b @ Qp @ PR).imag.ravel()]) for b in dsum])
r2 = np.linalg.matrix_rank(blocks2, tol=1e-9)
print(f"     control: the span of Cl^0(V+) u Cl^0(V-) (no cross products) on C^4 (x) C^2_R has real rank {r2} "
      f"(M_4(C) (x) 1 + 1 (x) H acting; the direct-sum algebra is much smaller than M_8(C))")

# ---------------------------------------------------------------- C4: odd fluctuations
gam = -1j * w
check("C4 gamma = -i w is a grading (gamma^2 = 1, Hermitian)", np.allclose(gam @ gam, Id) and np.allclose(gam, gam.conj().T))
Dr = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
Dr = Dr + Dr.conj().T
D = (Dr - gam @ Dr @ gam) / 2                # odd part: anticommutes with gamma
check("C4 test D is odd", np.allclose(D @ gam, -gam @ D))
worst = 0.0
for _ in range(20):
    ca = rng.normal(size=512)
    cb = rng.normal(size=512)
    a = np.tensordot(ca, np.array(basis), axes=1)
    b = np.tensordot(cb, np.array(basis), axes=1)
    f = a @ (D @ b - b @ D)
    worst = max(worst, np.abs(f @ gam + gam @ f).max() / max(1.0, np.abs(f).max()))
check("C4 a[D, b] is odd for random a, b in Cl^0(V)", worst < 1e-10, f"max rel. even part {worst:.1e}")

# ---------------------------------------------------------------- C5: order zero
AJ = np.zeros((N * N, N * N), complex)
for g in Gp:
    RJ = np.kron(np.conj(g).T, np.eye(N)) - np.kron(np.eye(N), g)   # vec(B conj(g) - g B), column-major
    AJ += RJ.conj().T @ RJ
evJ, UJ = np.linalg.eigh(AJ)
nsJ = UJ[:, evJ < 1e-8 * evJ.max()]
check("C5 a real structure exists: B conj(G'_mu) B^-1 = G'_mu for all ten (Cl(6,4) = M_32(R)), unique up to scale",
      nsJ.shape[1] == 1, f"dim {nsJ.shape[1]}")
Bm = nsJ[:, 0].reshape(N, N, order='F')
uni = Bm @ Bm.conj().T
lam = uni[0, 0]
check("C5 B is unitary up to scale", np.allclose(uni, lam * Id))
Bm = Bm / np.sqrt(lam.real)
# fix the phase so that J^2 is real
ph = (Bm @ np.conj(Bm))[0, 0]
Bm = Bm * np.exp(-0.5j * np.angle(ph))
JJ = Bm @ np.conj(Bm)
check("C5 J = B K squares to +-1", np.allclose(JJ, Id) or np.allclose(JJ, -Id), f"J^2 = {JJ[0,0].real:+.0f}")
# J maps the +i eigenspace of w to the -i one
Jp = Bm @ np.conj(Qp)
check("C5 J exchanges the 16 and the 16' (J gamma = -gamma J, the KO-6 sign)",
      np.abs(Qp.conj().T @ Jp).max() < 1e-10 and np.allclose(Bm @ np.conj(gam) @ np.linalg.inv(Bm), -gam))
worst0 = 0.0
for _ in range(20):
    ca = rng.normal(size=512)
    cb = rng.normal(size=512)
    a = np.tensordot(ca, np.array(basis), axes=1)
    b = np.tensordot(cb, np.array(basis), axes=1)
    bo = Bm @ np.conj(b.conj().T) @ np.linalg.inv(Bm)       # J b^* J^-1
    worst0 = max(worst0, np.abs(a @ bo - bo @ a).max() / (np.abs(a).max() * np.abs(b).max()))
check("C5 order zero FAILS for the natural unital action: max |[a, J b* J^-1]| / (|a||b|) is O(1)", worst0 > 0.1,
      f"{worst0:.3f}")
# right action restricted to the 16: full matrix algebra?
Ro = []
for b in basis:
    bo = Bm @ np.conj(b.conj().T) @ np.linalg.inv(Bm)
    Ro.append((Qp.conj().T @ bo @ Qp).ravel())
rkRo = np.linalg.matrix_rank(np.array(Ro), tol=1e-9)
check("C5 the right action J b* J^-1 restricted to the 16 spans all of M_16(C) (complex rank 256)", rkRo == 256,
      f"{rkRo}")
print("     => for any unital action of the simple algebra M_16(C) on 16 (+) 16' with J exchanging the halves, left and")
print("        right actions are both full matrix algebras on the 16 and cannot commute: order zero needs a")
print("        non-unital (degenerate) action, against RS thm:reconstruction's D4 (carrier nondegeneracy).")

print(f"\n{sum(checks)}/{len(checks)} checks passed ({time.time() - T0:.1f} s)")
