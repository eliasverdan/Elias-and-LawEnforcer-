# c2_symbols.py  --  Test CFO, question C2 (metric + independent Pati-Salam connection)
# Run:  py -3.11 c2_symbols.py
#
# EXPECTED OUTCOME (written before the first run; hand computation by characters / Clebsch-Gordan):
#  Notation: S+ = (1/2,0), S- = (0,1/2) = conj(S+), T = (1/2,1/2), 16 = L + R, L=(4,2,1), R=(4bar,1,2),
#  group G = Spin(1,3) x K, K = (Spin(6)xSpin(4))/Z2 (connected, so Lie-algebra equivariance suffices).
#  E1  dim Hom_K(16,16) = 2 (16 is the sum of two inequivalent K-irreducibles); Hom_K(16,16bar) = 0;
#      K-invariant bilinear forms on 16: 0  (so 16 is of complex type under K).
#  E2  linear symbols T (x) S+ (x) 16 -> target:   S-(x)16 : 2 ;  S-(x)16bar : 0 ;  S+(x)16 : 0 ;  S+(x)16bar : 0.
#      antilinear symbols (f(v) = M conj(v)):       S-(x)16 : 0 ;  S-(x)16bar : 0 ;  S+(x)16 : 0 ;  S+(x)16bar : 2
#      (the last is the complex conjugate of the first and is not a new operator).
#      So the symbol space is 2-dimensional: one scale for L and one for R; NOT 1-dimensional.
#  E3  the two symbols are eps-contraction (x) P_L and (x) P_R (checked: they are equivariant and span the space),
#      and sigma(xi) sigmabar(xi) = <xi,xi> (Dirac type).
#  E4  zeroth order, no further field: linear S+(x)16 -> S-(x)16: 0; -> S-(x)16bar: 0;
#      antilinear S+(x)16 -> S-(x)16 (Majorana type): 0;  antilinear S+(x)16 -> S-(x)16bar: 0 by Lorentz? NO:
#      antilinear S+ -> S- exists (1), and antilinear 16 -> 16bar exists (2), so this count is 2; it is the map
#      psi -> conj(psi) read as a map to the conjugate bundle (a relabelling, not a mass term).  Expected 2.
#  E5  Sym^2(16) under K (Casimir triples (C_so6, jL, jR): dim):  (9,1,0):30, (9,0,1):30, (5,0,0):12, (8,1/2,1/2):60,
#      (0,1/2,1/2):4   i.e. (10,3,1)+(10bar,1,3)+2(6,1,1)+(15,2,2)+(1,2,2) = 10 + 126 of Spin(10).
#      Lambda^2(16): (9,0,0):20, (5,1,0):18, (5,0,1):18, (8,1/2,1/2):60, (0,1/2,1/2):4  = 120 of Spin(10).
#      dim End_K(Sym^2 16) = 1+1+4+1+1 = 8 ; dim End_K(Lambda^2 16) = 6.
#  E6  Pauli type: Hom_Lor(Lambda^2 T (x) S+, S-) = 0 ; Hom_Lor(Lambda^2 T (x) S+, S+) = 1 ;
#      antilinear Lambda^2 T (x) S+ -> S- : 1 (Majorana dipole) but then K needs Hom_K(adj (x) 16 (x) 16, 1) = 0.
#      Hom_K(adj (x) 16, 16) = 4 (su4 on L, su4 on R, su2L on L, su2R on R); Hom_K(adj (x) 16, 16bar) = 0.
#      Order-3 current term: Hom_Lor(T (x) S+, S-) = 1 with K factor 4 -> gamma^nu (D^mu F_mu nu) allowed (dim 4).
#  E7  K-invariant Hermitian forms on 16: 2 real parameters (a on L, b on R).  so(6,4)-invariant Hermitian
#      forms on the half-spin module: 1, of signature (8,8).  Antilinear K-maps 16 -> 16: 0 (no real structure on
#      16 alone); antilinear K-maps 16 -> 16bar: 2 (complex).
#  E8  The character (Weyl integration) computation gives the same numbers as the matrix computation.
#  E9  full check without factorisation: nullity of the 128 -> 32 intertwiner system for two random elements
#      of so(1,3)+k is 2.
import itertools, sys
from collections import Counter
import numpy as np

np.set_printoptions(linewidth=150, suppress=True)
rng = np.random.default_rng(20261120)
TOL = 1e-9
results = []

def report(tag, got, exp):
    ok = (got == exp)
    results.append(ok)
    sys.stdout.flush()
    print(f"{tag:<78s} got {got!s:<28s} expected {exp!s:<28s} {'OK' if ok else 'MISMATCH'}")

# ---------------------------------------------------------------- matrices
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
sig = [s1, s2, s3]

def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out

# Lorentz: real Lie algebra so(1,3), basis R_1..3 (rotations), N_1..3 (boosts)
Sp = [-0.5j * s for s in sig] + [0.5 * s for s in sig]          # S+ = (1/2,0)
Sm = [m.conj() for m in Sp]                                      # S- := conj(S+) = (0,1/2)
def tens(A, B):
    da, db = A[0].shape[0], B[0].shape[0]
    return [np.kron(a, np.eye(db)) + np.kron(np.eye(da), b) for a, b in zip(A, B)]
def conj(A):
    return [a.conj() for a in A]
def dual(A):
    return [-a.T for a in A]
def triv(n, d=1):
    return [np.zeros((d, d), dtype=complex) for _ in range(n)]
T = tens(Sp, Sm)                                                 # complexified (co)vector

def restrict(A, basis):
    # basis: columns orthonormal, invariant subspace
    return [basis.conj().T @ a @ basis for a in A]

# antisymmetric square of T (6-dim)
TT = tens(T, T)
P = np.zeros((16, 16))
for i in range(4):
    for j in range(4):
        P[i * 4 + j, j * 4 + i] = 1
w, v = np.linalg.eigh((np.eye(16) - P) / 2)
L2basis = v[:, w > 0.5]
L2T = restrict(TT, L2basis)
assert L2T[0].shape == (6, 6)

# Clifford algebra Cl(6,4): 32x32
def gammas10():
    g = []
    for k in range(5):
        pre = [s3] * k
        post = [s0] * (4 - k)
        g.append(kron(*pre, s1, *post))
        g.append(kron(*pre, s2, *post))
    return g
gE = gammas10()
for a in range(10):
    for b in range(10):
        ac = gE[a] @ gE[b] + gE[b] @ gE[a]
        assert np.allclose(ac, 2 * (a == b) * np.eye(32))
G = [gE[a] if a < 6 else 1j * gE[a] for a in range(10)]          # signature (6,4): first six +, last four -
chi = np.eye(32, dtype=complex)
for a in range(10):
    chi = chi @ gE[a]
chi = (-1j) ** 5 * chi
assert np.allclose(chi @ chi, np.eye(32))
w, v = np.linalg.eigh(chi)
B16 = v[:, w > 0]
assert B16.shape == (32, 16)
def X(a, b):
    return 0.5 * G[a] @ G[b]
pairs6 = [(a, b) for a in range(6) for b in range(a + 1, 6)]
pairs4 = [(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
pairsNC = [(a, b) for a in range(6) for b in range(6, 10)]
so6 = restrict([X(a, b) for a, b in pairs6], B16)
so4 = restrict([X(a, b) for a, b in pairs4], B16)
boosts64 = restrict([X(a, b) for a, b in pairsNC], B16)
Kgen = so6 + so4                                                 # 21 compact generators on the 16
for m in Kgen:
    assert np.allclose(m.conj().T, -m)                           # unitary on the 16
for m in boosts64:
    assert np.allclose(m.conj().T, m)                            # non-compact: Hermitian
# su(2)_L, su(2)_R inside so(4) on directions 6,7,8,9
def X16(a, b):
    return restrict([X(a, b)], B16)[0]
Jp = [0.5 * (X16(7, 8) + X16(6, 9)), 0.5 * (X16(8, 6) + X16(7, 9)), 0.5 * (X16(6, 7) + X16(8, 9))]
Jm = [0.5 * (X16(7, 8) - X16(6, 9)), 0.5 * (X16(8, 6) - X16(7, 9)), 0.5 * (X16(6, 7) - X16(8, 9))]
# NOTE: with timelike G's (factor i) products of two of them carry i*i = -1; the so(4) algebra is still compact.
def casimir(gens):
    return -sum(g @ g for g in gens)
C6 = casimir(so6)
CJp = casimir(Jp)
CJm = casimir(Jm)

def joint_spectrum(ops, dim):
    # ops commute; return Counter of rounded eigenvalue tuples
    comb = sum(c * o for c, o in zip([1.0, np.pi, np.e * 7], ops))
    w, v = np.linalg.eigh((comb + comb.conj().T) / 2)
    out = Counter()
    for k in range(dim):
        vec = v[:, k]
        key = tuple(round(float(np.real(vec.conj() @ o @ vec)), 4) for o in ops)
        out[key] += 1
    return out

print("== 16 under K: (C_so6, C_su2+, C_su2-) : multiplicity")
spec16 = joint_spectrum([C6, CJp, CJm], 16)
print(dict(spec16))
# projectors on L and R within the 16
PL = (CJp / 0.75) if np.allclose(CJp @ CJp, 0.75 * CJp) else None
assert PL is not None
PR = CJm / 0.75
assert np.allclose(PL + PR, np.eye(16)) and np.allclose(PL @ PR, 0)

# ---------------------------------------------------------------- Hom dimensions by linear algebra
def hom_system(A, B):
    # M: A -> B with M XA = XB M ; vec column-major: (XA^T (x) I_B - I_A (x) XB) vec(M) = 0
    da, db = A[0].shape[0], B[0].shape[0]
    return np.vstack([np.kron(a.T, np.eye(db)) - np.kron(np.eye(da), b) for a, b in zip(A, B)])
def hom_dim(A, B):
    # IMPLEMENTATION (changed after run 1, which was stopped for memory before printing anything; see CHOICES):
    # small problems use every generator; large ones use the Gram matrix of the intertwiner system for three random
    # elements of the Lie algebra (a generic pair generates a semisimple algebra, so the nullity is the same; in
    # general the nullity for a subset is an upper bound for the true dimension).
    da, db = A[0].shape[0], B[0].shape[0]
    n = da * db
    if n <= 1024:
        sys_ = hom_system(A, B)
        s = np.linalg.svd(sys_, compute_uv=False)
        rank = int(np.sum(s > TOL * max(1.0, s[0])))
        return n - rank
    gram = np.zeros((n, n), dtype=complex)
    for _ in range(3):
        c = rng.normal(size=len(A))
        xa = sum(ci * g for ci, g in zip(c, A))
        xb = sum(ci * g for ci, g in zip(c, B))
        S = np.kron(xa.T, np.eye(db)) - np.kron(np.eye(da), xb)
        gram += S.conj().T @ S
    ev = np.linalg.eigvalsh(gram)
    return int(np.sum(ev < 1e-9 * ev[-1]))
def end_dim_blockwise(reps, ops):
    # End_K(V) = sum over joint Casimir eigenspaces of End_K(block) (an intertwiner commutes with the Casimirs)
    comb = sum(c * o for c, o in zip([1.0, np.pi, np.e * 7], ops))
    w, v = np.linalg.eigh((comb + comb.conj().T) / 2)
    total, i = 0, 0
    while i < len(w):
        j = i
        while j < len(w) and abs(w[j] - w[i]) < 1e-6:
            j += 1
        blk = restrict(reps, v[:, i:j])
        total += hom_dim(blk, blk)
        i = j
    return total
def hom_basis(A, B):
    sys_ = hom_system(A, B)
    u, s, vh = np.linalg.svd(sys_)
    n = sys_.shape[1]
    rank = int(np.sum(s > TOL * max(1.0, s[0])))
    return vh[rank:].conj().T

R16 = Kgen
R16b = conj(R16)                                                # 16bar (K compact: conj = dual)
print("\n== E1: K-equivariant maps on the 16")
report("E1 dim Hom_K(16,16)", hom_dim(R16, R16), 2)
report("E1 dim Hom_K(16,16bar)", hom_dim(R16, R16b), 0)
report("E1 K-invariant bilinear forms on 16 = Hom_K(16, dual 16)", hom_dim(R16, dual(R16)), 0)

print("\n== E2: symbols, factorised (Lorentz factor x K factor)")
TSp = tens(T, Sp)
lor_lin = {"S-": hom_dim(TSp, Sm), "S+": hom_dim(TSp, Sp)}
lor_anti = {"S-": hom_dim(conj(TSp), Sm), "S+": hom_dim(conj(TSp), Sp)}
k_lin = {"16": hom_dim(R16, R16), "16bar": hom_dim(R16, R16b)}
k_anti = {"16": hom_dim(conj(R16), R16), "16bar": hom_dim(conj(R16), R16b)}
print("Lorentz linear", lor_lin, " antilinear", lor_anti)
print("K linear", k_lin, " antilinear", k_anti)
exp_lin = {("S-", "16"): 2, ("S-", "16bar"): 0, ("S+", "16"): 0, ("S+", "16bar"): 0}
exp_anti = {("S-", "16"): 0, ("S-", "16bar"): 0, ("S+", "16"): 0, ("S+", "16bar"): 2}
for (s, r), e in exp_lin.items():
    report(f"E2 linear symbols T(x)S+(x)16 -> {s}(x){r}", lor_lin[s] * k_lin[r], e)
for (s, r), e in exp_anti.items():
    report(f"E2 antilinear symbols T(x)S+(x)16 -> {s}(x){r}", lor_anti[s] * k_anti[r], e)
# other first-order target: the twistor (Penrose) part (1,1/2)
report("E2 dim End_Lor(T(x)S+) (number of Stein-Weiss summands, mult-free)", hom_dim(TSp, TSp), 2)

print("\n== E3: explicit symbols")
eps = np.array([[0, 1], [-1, 0]], dtype=complex)
# T (x) S+ = (S+ (x) S-) (x) S+ -> S- : contract the two S+ slots with eps
Mlor = np.zeros((2, 8), dtype=complex)
for a in range(2):
    for bd in range(2):
        for c in range(2):
            Mlor[bd, (a * 2 + bd) * 2 + c] = eps[a, c]
res = max(np.abs(Mlor @ x - y @ Mlor).max() for x, y in zip(TSp, Sm))
report("E3 eps-contraction is Lorentz equivariant (residual < 1e-12)", bool(res < 1e-12), True)
basis = hom_basis(tens(TSp + triv(21, 8), triv(6, 16) + R16), tens(Sm + triv(21, 2), triv(6, 16) + R16)) if False else None
symL = np.kron(Mlor, PL)
symR = np.kron(Mlor, PR)
src = [np.kron(x, np.eye(16)) for x in TSp] + [np.kron(np.eye(8), k) for k in R16]
tgt = [np.kron(x, np.eye(16)) for x in Sm] + [np.kron(np.eye(2), k) for k in R16]
resL = max(np.abs(symL @ x - y @ symL).max() for x, y in zip(src, tgt))
resR = max(np.abs(symR @ x - y @ symR).max() for x, y in zip(src, tgt))
report("E3 eps(x)P_L and eps(x)P_R equivariant under so(1,3)+k (residual < 1e-12)", bool(max(resL, resR) < 1e-12), True)
report("E3 rank of span{eps(x)P_L, eps(x)P_R}", int(np.linalg.matrix_rank(np.vstack([symL.ravel(), symR.ravel()]))), 2)
# Dirac type: sigma(xi) = xi_mu sigmabar^mu : S+ -> S-, with sigma^mu = (1, s_i), sigmabar^mu = (1, -s_i)
xi = rng.normal(size=4)
sg = xi[0] * s0 + sum(xi[i + 1] * sig[i] for i in range(3))
sgb = xi[0] * s0 - sum(xi[i + 1] * sig[i] for i in range(3))
q = xi[0] ** 2 - sum(xi[1:] ** 2)
report("E3 sigma(xi) sigmabar(xi) = <xi,xi> 1 (Dirac type)", bool(np.allclose(sg @ sgb, q * s0)), True)

print("\n== E9: full unfactorised check, 128 -> 32, two random elements of so(1,3)+k")
def rand_comb(gs):
    c = rng.normal(size=len(gs))
    return sum(ci * g for ci, g in zip(c, gs))
rows = []
for _ in range(2):
    cl = rng.normal(size=6)
    ck = rng.normal(size=21)
    xa = sum(c * g for c, g in zip(cl, src[:6])) + sum(c * g for c, g in zip(ck, src[6:]))
    xb = sum(c * g for c, g in zip(cl, tgt[:6])) + sum(c * g for c, g in zip(ck, tgt[6:]))
    rows.append(np.kron(xa.T, np.eye(32)) - np.kron(np.eye(128), xb))
big = np.vstack(rows)
gram = big.conj().T @ big
ev = np.linalg.eigvalsh(gram)
nul = int(np.sum(ev < 1e-8 * ev[-1]))
print("smallest eigenvalues of the Gram matrix:", ev[:5])
report("E9 nullity of the full intertwiner system (two random generators)", nul, 2)

print("\n== E4: zeroth-order terms with no further field")
report("E4 linear S+(x)16 -> S-(x)16", hom_dim(Sp, Sm) * hom_dim(R16, R16), 0)
report("E4 linear S+(x)16 -> S-(x)16bar", hom_dim(Sp, Sm) * hom_dim(R16, R16b), 0)
report("E4 Lorentz antilinear S+ -> S-", hom_dim(conj(Sp), Sm), 1)
report("E4 antilinear S+(x)16 -> S-(x)16 (Majorana type; needs K-bilinear on 16)", hom_dim(conj(Sp), Sm) * hom_dim(conj(R16), R16), 0)
report("E4 antilinear S+(x)16 -> S-(x)16bar (conjugation; a relabelling)", hom_dim(conj(Sp), Sm) * hom_dim(conj(R16), R16b), 2)
report("E4 linear S+(x)16 -> S+(x)16 (identity maps; wrong target for a Weyl equation)", hom_dim(Sp, Sp) * hom_dim(R16, R16), 2)

print("\n== E5: 16 (x) 16 under K")
R1616 = tens(R16, R16)
Psw = np.zeros((256, 256))
for i in range(16):
    for j in range(16):
        Psw[i * 16 + j, j * 16 + i] = 1
w, v = np.linalg.eigh(Psw)
Sbasis, Abasis = v[:, w > 0], v[:, w < 0]
report("E5 dim Sym^2 16, Lambda^2 16", (Sbasis.shape[1], Abasis.shape[1]), (136, 120))
def cas_on(basis):
    so6r = restrict(R1616[:15], basis)
    I = np.eye(16)
    jp = restrict([np.kron(j, I) + np.kron(I, j) for j in Jp], basis)
    jm = restrict([np.kron(j, I) + np.kron(I, j) for j in Jm], basis)
    return [casimir(so6r), casimir(jp), casimir(jm)], restrict(R1616, basis)
def label(spec):
    out = {}
    for (c6, cp, cm), n in sorted(spec.items()):
        jp = (-1 + np.sqrt(1 + 4 * cp)) / 2
        jm = (-1 + np.sqrt(1 + 4 * cm)) / 2
        out[(round(c6, 3), round(jp, 3), round(jm, 3))] = n
    return out
opsS, RS = cas_on(Sbasis)
opsA, RA = cas_on(Abasis)
specS = label(joint_spectrum(opsS, 136))
specA = label(joint_spectrum(opsA, 120))
print("Sym^2 16   (C_so6, j+, j-): dim ", specS)
print("Lambda^2 16 (C_so6, j+, j-): dim ", specA)
# which of j+, j- is "L" is a convention; report as an unordered check
expS = {(0.0, 0.5, 0.5): 4, (5.0, 0.0, 0.0): 12, (8.0, 0.5, 0.5): 60, (9.0, 0.0, 1.0): 30, (9.0, 1.0, 0.0): 30}
expA = {(0.0, 0.5, 0.5): 4, (5.0, 0.0, 1.0): 18, (5.0, 1.0, 0.0): 18, (8.0, 0.5, 0.5): 60, (9.0, 0.0, 0.0): 20}
report("E5 Sym^2 16 Casimir content", specS == expS, True)
report("E5 Lambda^2 16 Casimir content", specA == expA, True)
report("E5 dim End_K(Sym^2 16)", end_dim_blockwise(RS, opsS), 8)
report("E5 dim End_K(Lambda^2 16)", end_dim_blockwise(RA, opsA), 6)
report("E5 K-invariants in 16(x)16", hom_dim(triv(21), R1616), 0)
# so(10)-compact check: the Sym^2 splits as 10 + 126 under the compact so(10) built from the Euclidean gammas
so10 = restrict([0.5 * gE[a] @ gE[b] for a in range(10) for b in range(a + 1, 10)], B16)
so10_2 = tens(so10, so10)
cS = casimir(restrict(so10_2, Sbasis))
cA = casimir(restrict(so10_2, Abasis))
evS = Counter(np.round(np.linalg.eigvalsh((cS + cS.conj().T) / 2), 4))
evA = Counter(np.round(np.linalg.eigvalsh((cA + cA.conj().T) / 2), 4))
print("so(10) Casimir on Sym^2 16:", dict(evS), "  on Lambda^2 16:", dict(evA))
report("E5 Sym^2 16 = 10 + 126, Lambda^2 16 = 120 under so(10) (dims of Casimir eigenspaces)",
       (sorted(evS.values()), sorted(evA.values())), ([10, 126], [120]))

print("\n== E6: curvature (Pauli-type and current-type) terms")
L2Sp = tens(L2T, Sp)
report("E6 Lorentz linear Lambda^2T(x)S+ -> S- (Pauli into the Weyl equation)", hom_dim(L2Sp, Sm), 0)
report("E6 Lorentz linear Lambda^2T(x)S+ -> S+", hom_dim(L2Sp, Sp), 1)
report("E6 Lorentz antilinear Lambda^2T(x)S+ -> S- (Majorana dipole)", hom_dim(conj(L2Sp), Sm), 1)
# adjoint of k: block-diagonal ad on the 21 generators
def adjoint(gens):
    n = len(gens)
    Gm = np.array([g.ravel() for g in gens]).T
    ad = []
    for g in gens:
        cols = []
        for h in gens:
            br = g @ h - h @ g
            coef, *_ = np.linalg.lstsq(Gm, br.ravel(), rcond=None)
            assert np.allclose(Gm @ coef, br.ravel())
            cols.append(coef)
        ad.append(np.array(cols).T)
    return ad
adK = adjoint(Kgen)
# run 3: the adjoint is block-diagonal (so(6): first 15 coordinates, so(4): last 6); the two blocks are treated
# separately to keep the linear systems small.  Hom_K(adj (x) V, W) is the sum over the blocks.
assert all(np.allclose(a[:15, 15:], 0) and np.allclose(a[15:, :15], 0) for a in adK)
ad6 = [a[:15, :15] for a in adK]
ad4 = [a[15:, 15:] for a in adK]
def hom_adj(V, W):
    return hom_dim(tens(ad6, V), W) + hom_dim(tens(ad4, V), W)
nadj = hom_adj(R16, R16)
report("E6 dim Hom_K(adj(x)16, 16)", nadj, 4)
report("E6 dim Hom_K(adj(x)16, 16bar)", hom_adj(R16, R16b), 0)
report("E6 dim Hom_K(adj(x)conj16, 16) (K factor of the Majorana dipole)", hom_adj(R16b, R16), 0)
report("E6 order-3 current term gamma^nu D^mu F_mu nu : Lorentz 1 x K 4", hom_dim(TSp, Sm) * nadj, 4)

print("\n== E7: Hermitian forms and real structures")
def herm_forms(gens):
    # H with X^dagger H + H X = 0
    n = gens[0].shape[0]
    rows = [np.kron(np.eye(n), g.conj().T) + np.kron(g.T, np.eye(n)) for g in gens]
    sys_ = np.vstack(rows)
    u, s, vh = np.linalg.svd(sys_)
    rank = int(np.sum(s > TOL * s[0]))
    return [vh[k].conj().reshape(n, n, order="F") for k in range(rank, n * n)]
hK = herm_forms(Kgen)
report("E7 K-invariant sesquilinear forms on 16 (complex dim = real dim of Hermitian ones)", len(hK), 2)
h64 = herm_forms(Kgen + boosts64)
report("E7 so(6,4)-invariant sesquilinear forms on the half-spin module", len(h64), 1)
H = h64[0]
ph = H[np.unravel_index(np.argmax(np.abs(H)), H.shape)]
H = H / ph
H = (H + H.conj().T) / 2
evH = np.linalg.eigvalsh(H)
report("E7 signature of the so(6,4)-invariant form", (int(np.sum(evH > 1e-9)), int(np.sum(evH < -1e-9))), (8, 8))
report("E7 that form is proportional to P_L - P_R", bool(np.allclose(H / H[np.nonzero(PL)[0][0], np.nonzero(PL)[0][0]] if False else np.abs(np.trace(H @ (PL - PR))) / np.sqrt(np.trace(H @ H).real * 16), 1.0)), True)
report("E7 antilinear K-maps 16 -> 16 (real/quaternionic structures on 16)", hom_dim(conj(R16), R16), 0)
report("E7 antilinear K-maps 16 -> 16bar", hom_dim(conj(R16), R16b), 2)

# ---------------------------------------------------------------- characters (Weyl integration)
print("\n== E8: the same numbers by characters (Weyl integration formula, constant term)")
# weight coordinates (doubled, integers): (2mA, 2mB, 2e1, 2e2, 2e3, 2e4, 2e5)
def pmul(p, q):
    out = Counter()
    for a, ca in p.items():
        for b, cb in q.items():
            out[tuple(x + y for x, y in zip(a, b))] += ca * cb
    return Counter({k: v for k, v in out.items() if v != 0})
def pconj(p):
    return Counter({tuple(-x for x in k): v for k, v in p.items()})
def padams2(p):
    return Counter({tuple(2 * x for x in k): v for k, v in p.items()})
def padd(p, q, cq=1):
    out = Counter(p)
    for k, v in q.items():
        out[k] += cq * v
    return Counter({k: v for k, v in out.items() if v != 0})
def pscale(p, c):
    return Counter({k: v * c for k, v in p.items()})
Z = (0,) * 7
one = Counter({Z: 1})
def e(*pos_val):
    k = [0] * 7
    for pos, val in pos_val:
        k[pos] = val
    return tuple(k)
roots = [e((0, 2)), e((0, -2)), e((1, 2)), e((1, -2))]
for i, j in [(2, 3), (2, 4), (3, 4)]:
    for si in (2, -2):
        for sj in (2, -2):
            roots.append(e((i, si), (j, sj)))
for si in (2, -2):
    for sj in (2, -2):
        roots.append(e((5, si), (6, sj)))
assert len(roots) == 4 + 12 + 4
Delta = one
for r in roots:
    Delta = pmul(Delta, Counter({Z: 1, r: -1}))
WEYL = 2 * 2 * 24 * 4
def inner(pA, pB):
    # constant term of pA * conj(pB) * Delta, computed as sum_k h[-k] Delta[k] (run 3: avoids the full product)
    h = pmul(pA, pconj(pB))
    val = sum(c * h.get(tuple(-x for x in k), 0) for k, c in Delta.items())
    assert val % WEYL == 0
    return val // WEYL
chSp = Counter({e((0, 1)): 1, e((0, -1)): 1})
chSm = Counter({e((1, 1)): 1, e((1, -1)): 1})
chT = pmul(chSp, chSm)
ch16, ch16b = Counter(), Counter()
for signs in itertools.product((1, -1), repeat=5):
    k = e(*[(2 + i, s) for i, s in enumerate(signs)])
    if np.prod(signs) > 0:
        ch16[k] += 1
    else:
        ch16b[k] += 1
chTriv = one
chL2T = pscale(padd(pmul(chT, chT), padams2(chT), -1), 1)
assert all(v % 2 == 0 for v in chL2T.values())
chL2T = Counter({k: v // 2 for k, v in chL2T.items()})
sq = pmul(ch16, ch16)
chS2 = padd(sq, padams2(ch16))
chS2 = Counter({k: v // 2 for k, v in chS2.items()})
chA2 = padd(sq, padams2(ch16), -1)
chA2 = Counter({k: v // 2 for k, v in chA2.items()})
chAdj = Counter({Z: 5})
for r in roots[4:]:
    chAdj[r] += 1
src_ch = pmul(pmul(chT, chSp), ch16)
report("E8 <T S+ 16, S- 16>", inner(src_ch, pmul(chSm, ch16)), 2)
report("E8 <T S+ 16, S- 16bar>", inner(src_ch, pmul(chSm, ch16b)), 0)
report("E8 <T S+ 16, S+ 16>", inner(src_ch, pmul(chSp, ch16)), 0)
report("E8 <T S+ 16, S+ 16bar>", inner(src_ch, pmul(chSp, ch16b)), 0)
# antilinear: conj of source as a real-group rep: conj(S+) = S-, conj(T) = T, conj(16) = 16bar
src_conj = pmul(pmul(chT, chSm), ch16b)
report("E8 antilinear -> S- 16  = <T S- 16bar, S- 16>", inner(src_conj, pmul(chSm, ch16)), 0)
report("E8 antilinear -> S+ 16bar = <T S- 16bar, S+ 16bar>", inner(src_conj, pmul(chSp, ch16b)), 2)
report("E8 <16,16>", inner(ch16, ch16), 2)
report("E8 invariants in 16(x)16 = <16 16, 1>", inner(sq, chTriv), 0)
report("E8 Majorana mass <S- 16bar, S- 16> (antilinear zeroth order)", inner(pmul(chSm, ch16b), pmul(chSm, ch16)), 0)
report("E8 <Sym2 16, Sym2 16>", inner(chS2, chS2), 8)
report("E8 <Lambda2 16, Lambda2 16>", inner(chA2, chA2), 6)
report("E8 Pauli <Lambda2T S+, S->", inner(pmul(chL2T, chSp), chSm), 0)
report("E8 <Lambda2T S+, S+>", inner(pmul(chL2T, chSp), chSp), 1)
report("E8 <adj 16, 16>", inner(pmul(chAdj, ch16), ch16), 4)
report("E8 <adj 16, 16bar>", inner(pmul(chAdj, ch16), ch16b), 0)
report("E8 Pauli full: <Lambda2T S+ adj 16, S- 16>", inner(pmul(pmul(pmul(chL2T, chSp), chAdj), ch16), pmul(chSm, ch16)), 0)
report("E8 Majorana dipole full: <Lambda2T S- adj 16bar, S- 16>", inner(pmul(pmul(pmul(chL2T, chSm), chAdj), ch16b), pmul(chSm, ch16)), 0)
report("E8 current term full: <T S+ adj 16, S- 16>", inner(pmul(pmul(pmul(chT, chSp), chAdj), ch16), pmul(chSm, ch16)), 4)

print("\nSUMMARY: %d checks, %d OK, %d MISMATCH" % (len(results), sum(results), len(results) - sum(results)))
sys.exit(0 if all(results) else 1)
