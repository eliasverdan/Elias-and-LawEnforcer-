"""Norm signs of the Pati-Salam pieces of Sym^2(16) = 10 + 126 under the (6,4) fibre form (min-max scoping, 9 Nov 2026).

Two readings:
  (1) 5-form reading: the 126 is the self-dual part of Lambda^5 of R^{6,4}, with the form induced from
      eta = diag(+1 x 6, -1 x 4); the 10 is Lambda^1 = V6 + V4.
  (2) spinor reading: the Spin(6,4)-invariant Hermitian (Krein) form on the 32 restricted to the Weyl 16 and to its two
      chiral halves; the induced form on Sym^2 of the right-handed half.
For each PS isotypic piece the script prints its Casimir labels (su(4) on the C2(4) = 15/8 scale, j_L(j_L+1),
j_R(j_R+1)), its complex dimension and the signature of the induced Hermitian form.
Run: py -3.11 -B norm_signs.py > norm_signs_output.txt
"""
import itertools
import numpy as np

np.set_printoptions(precision=6, suppress=True)
TOL = 1e-9
ETA = np.array([1.0] * 6 + [-1.0] * 4)
V6, V4 = list(range(6)), list(range(6, 10))


def sig(h):
    """Signature (n+, n-, n0) of a Hermitian matrix."""
    w = np.linalg.eigvalsh((h + h.conj().T) / 2)
    return int((w > TOL).sum()), int((w < -TOL).sum()), int((abs(w) <= TOL).sum())


# ---------------------------------------------------------------- the compact generators on the vector R^{6,4}
def gen_vec(a, b):
    """M_ab e_c = eta_bc e_a - eta_ac e_b (a, b of the same type: compact so(6) + so(4))."""
    m = np.zeros((10, 10))
    m[a, b] += ETA[b]
    m[b, a] -= ETA[a]
    return m


so6 = [gen_vec(a, b) for a, b in itertools.combinations(V6, 2)]
# su(2)_L, su(2)_R inside so(4) on V4 = (6,7,8,9): J^+-_i = (M_jk +- M_i9)/2, (i,j,k) cyclic in (6,7,8)
cyc = [(6, 7, 8), (7, 8, 6), (8, 6, 7)]
JP = [0.5 * (gen_vec(j, k) + gen_vec(i, 9)) for (i, j, k) in cyc]
JM = [0.5 * (gen_vec(j, k) - gen_vec(i, 9)) for (i, j, k) in cyc]
for A in JP:
    for B in JM:
        assert np.allclose(A @ B, B @ A), "su(2)_+ and su(2)_- must commute"

# ---------------------------------------------------------------- Lambda^k with the induced form, the Hodge star
def basis(k):
    return list(itertools.combinations(range(10), k))


def perm_sign(seq):
    seq = list(seq)
    s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def ext_rep(m, k):
    """Derivation action of a 10x10 generator on Lambda^k (basis of sorted k-subsets)."""
    B = basis(k)
    idx = {I: n for n, I in enumerate(B)}
    R = np.zeros((len(B), len(B)))
    for n, I in enumerate(B):
        for pos, i in enumerate(I):
            for c in range(10):
                coef = m[c, i]
                if abs(coef) < 1e-14 or (c in I and c != i):
                    continue
                J = list(I)
                J[pos] = c
                s = perm_sign(J)
                R[idx[tuple(sorted(J))], n] += coef * s
    return R


def induced_form(k):
    return np.diag([np.prod(ETA[list(I)]) for I in basis(k)]).astype(complex)


def hodge5():
    """*e_I = sign(I, I^c) eta_I e_{I^c} on Lambda^5 (one standard convention)."""
    B = basis(5)
    idx = {I: n for n, I in enumerate(B)}
    S = np.zeros((252, 252))
    for n, I in enumerate(B):
        Ic = tuple(c for c in range(10) if c not in I)
        S[idx[Ic], n] = perm_sign(list(I) + list(Ic)) * np.prod(ETA[list(I)])
    return S


def casimirs_on(rep_k, P):
    """Casimir labels on the column space P (orthonormal in the Euclidean sense) of Lambda^k."""
    def proj(gens):
        Rs = [ext_rep(g, rep_k) for g in gens]
        return -sum(P.conj().T @ R @ R @ P for R in Rs)
    return proj(so6), proj(JP), proj(JM)


def decompose(rep_k, P, h):
    """Simultaneously diagonalise the three Casimirs on span(P); report labels, dims, signatures of h."""
    c6, cp, cm = casimirs_on(rep_k, P)
    # su(4) scale: C2(4) = 15/8, so the so(6) vector (the 6) has 5/2; so(6) Casimir on the vector is 5 here.
    c6 = c6 / 2.0
    w, U = np.linalg.eigh(c6 + 1e3 * cp + 1e6 * cm)  # generic combination separates the joint eigenspaces
    rows = []
    keys = np.round(w, 6)
    for key in sorted(set(keys)):
        sel = U[:, keys == key]  # exact match of rounded keys (referee MM-12; isclose's rtol could merge blocks)
        Q = P @ sel
        lab = tuple(np.round(np.real(np.diag(sel.conj().T @ M @ sel)).mean(), 4) for M in (c6, cp, cm))
        rows.append((lab, Q.shape[1], sig(Q.conj().T @ h @ Q)))
    return rows


out = []
# ---------------------------------------------------------------- reading (1a): the 10 = Lambda^1
h1 = induced_form(1)
P1 = np.eye(10, dtype=complex)
out.append("READING 1a: the 10 = Lambda^1 = V6 + V4, induced (6,4) form")
for lab, d, s in decompose(1, P1, h1):
    out.append(f"  labels (C2 su4, C2 L, C2 R) = {lab}  dim_C {d}  signature (+,-,0) = {s}")

# ---------------------------------------------------------------- reading (1b): the 126 = self-dual Lambda^5
star = hodge5()
out.append("")
out.append(f"Hodge star on Lambda^5: *^2 = -1 ? {np.allclose(star @ star, -np.eye(252))}")
proj_sd = 0.5 * (np.eye(252) - 1j * star)  # projector onto the +i eigenspace of * (since *^2 = -1)
uu, ss, _ = np.linalg.svd(proj_sd)
Psd = uu[:, ss > 0.5]
out.append(f"self-dual (+i) eigenspace dimension: {Psd.shape[1]}")
h5 = induced_form(5)
# consistency: the PS generators preserve the self-dual space and the form
for g in so6[:3] + JP[:1] + JM[:1]:
    R = ext_rep(g, 5)
    leak = np.linalg.norm(R @ Psd - Psd @ (Psd.conj().T @ R @ Psd))
    inv = np.linalg.norm(R.T @ h5 + h5 @ R)
    assert leak < 1e-8 and inv < 1e-8, (leak, inv)
out.append("PS generators preserve the 126 and the induced form: True")
out.append("READING 1b: the 126 = self-dual part of Lambda^5, induced (6,4) form")
for lab, d, s in decompose(5, Psd, h5):
    out.append(f"  labels (C2 su4, C2 L, C2 R) = {lab}  dim_C {d}  signature (+,-,0) = {s}")

# ---------------------------------------------------------------- reading (2): the spinor Krein form
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]], complex)
sz = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    o = np.array([[1.0 + 0j]])
    for m in ms:
        o = np.kron(o, m)
    return o


E = []
for k in range(5):
    pre, post = [sz] * k, [I2] * (4 - k)
    E.append(kron(*pre, sx, *post))
    E.append(kron(*pre, sy, *post))
for a in range(10):
    for b in range(10):
        ac = E[a] @ E[b] + E[b] @ E[a]
        assert np.allclose(ac, 2 * np.eye(32) * (a == b))
G = [E[a] if ETA[a] > 0 else 1j * E[a] for a in range(10)]  # gamma_a^2 = eta_a
Gam = (-1j) ** 5 * np.linalg.multi_dot(E)  # Euclidean chirality, Gam^2 = 1
assert np.allclose(Gam @ Gam, np.eye(32))
A = np.linalg.multi_dot([E[6], E[7], E[8], E[9]])  # product of the four timelike Euclidean gammas
ok_herm = np.allclose(A, A.conj().T) and np.allclose(A @ A, np.eye(32))
ok_inv = True
for a in range(10):
    for b in range(a + 1, 10):
        S_ab = 0.25 * (G[a] @ G[b] - G[b] @ G[a])
        ok_inv &= np.allclose(S_ab.conj().T @ A + A @ S_ab, 0)
out.append("")
out.append("READING 2: Spin(6,4)-invariant Hermitian form psi^dag A psi on the 32, A = E7 E8 E9 E10")
out.append(f"  A Hermitian with A^2 = 1: {ok_herm};  Sigma_ab^dag A + A Sigma_ab = 0 for all 45 generators: {ok_inv}")
w, U = np.linalg.eigh(Gam)
W16 = U[:, w > 0]  # Weyl 16
hA = W16.conj().T @ A @ W16
out.append(f"  on the Weyl 16: signature {sig(hA)}")
# chiral halves of the 16 under so(4): eigenspaces of A itself (A is the so(4) chirality up to a phase)
wa, Ua = np.linalg.eigh(hA)
for s_val in (+1, -1):
    half = W16 @ Ua[:, np.isclose(wa, s_val)]
    # su(2) content: Casimir of su(2)_+ built from the spinor generators of so(4)
    def spin_gen(a, b):
        return 0.5 * G[a] @ G[b]
    Jp = [0.5 * (spin_gen(j, k) + spin_gen(i, 9)) for (i, j, k) in cyc]
    Jm = [0.5 * (spin_gen(j, k) - spin_gen(i, 9)) for (i, j, k) in cyc]
    cpl = np.real(np.trace(-sum(half.conj().T @ J @ J @ half for J in Jp))) / half.shape[1]
    cmi = np.real(np.trace(-sum(half.conj().T @ J @ J @ half for J in Jm))) / half.shape[1]
    out.append(f"  half with A = {s_val:+d}: dim_C {half.shape[1]}, mean su(2)_+ Casimir {cpl:.4f}, "
               f"su(2)_- Casimir {cmi:.4f}, form signature {sig(half.conj().T @ A @ half)}")
    if s_val == -1:
        # induced form on Sym^2 of this half: (A tensor A) restricted to symmetric tensors
        d = half.shape[1]
        hh = half.conj().T @ A @ half
        big = np.kron(hh, hh)
        sym = []
        for i in range(d):
            for j in range(i, d):
                v = np.zeros(d * d, complex)
                v[i * d + j] += 1
                v[j * d + i] += 1
                sym.append(v / np.linalg.norm(v))
        Ssym = np.array(sym).T
        out.append(f"    induced form on Sym^2 of this half (dim_C {Ssym.shape[1]}): signature "
                   f"{sig(Ssym.conj().T @ big @ Ssym)}")

print("\n".join(out))
