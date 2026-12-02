"""Referee check (18 Nov 2026) of the representation theory in vertical_spinor_bundle_2026-11-17/NOTE.md.
Explicit matrices throughout; nothing is taken from the note's weight tables.
 (1) DeWitt form G_{-1/2} on Sym^2 (R^{1,3})*, its signature, the observer's blocks.
 (2) so(1,3) acting on Sym^2, conjugated to a G-orthonormal basis: elements of so(6,4).
 (3) Cl(6,4) on C^32, the spin lift, chirality.
 (4) so(3) content of each half-spin 16 (Casimir), the 2*pi rotation, so(1,3) content (j_L, j_R).
 (5) centralisers of the so(1,3) and so(3) images in so(6,4) and in so(6)+so(4).
 (6) the eight SO(3) structures (R6, R4), and two Spin(3) structures that do not factor through SO(3).
Run: py -3.11 ref_vsb_clifford.py > ref_vsb_clifford_output.txt
"""
import itertools
from collections import Counter
import numpy as np
from scipy.linalg import expm, null_space

np.set_printoptions(linewidth=160, precision=4, suppress=True)
TOL = 1e-9
eta4 = np.diag([-1.0, 1, 1, 1])

# ---------- (1) Sym^2 and the DeWitt form ----------
pairs = [(m, n) for m in range(4) for n in range(m, 4)]


def basis_mat(k):
    m, n = pairs[k]
    B = np.zeros((4, 4))
    if m == n:
        B[m, m] = 1
    else:
        B[m, n] = B[n, m] = 1 / np.sqrt(2)
    return B


BAS = [basis_mat(k) for k in range(10)]            # orthonormal for tr(hk)


def coords(h):
    return np.array([np.trace(h @ B) for B in BAS])


def G(h, k, lam=-0.5):
    return np.trace(eta4 @ h @ eta4 @ k) + lam * np.trace(eta4 @ h) * np.trace(eta4 @ k)


Gm = np.array([[G(a, b) for b in BAS] for a in BAS])
ev, U = np.linalg.eigh(Gm)
order = np.argsort(-ev)
ev, U = ev[order], U[:, order]
print("(1) eigenvalues of G_{-1/2} on Sym^2:", np.round(ev, 4), " signature:", (int((ev > 0).sum()), int((ev < 0).sum())))
P = U / np.sqrt(np.abs(ev))
eta10 = np.diag([1.0] * 6 + [-1.0] * 4)
assert np.allclose(P.T @ Gm @ P, eta10, atol=TOL)

# ---------- (2) Lorentz algebra on Sym^2 ----------


def gen4(a, b):
    """so(1,3) generator: M = E_ab eta-antisymmetrised, M^T eta + eta M = 0"""
    W = np.zeros((4, 4)); W[a, b] = 1; W[b, a] = -1
    return eta4 @ W          # M^mu_nu = eta^{mu a} W_{a nu};  (eta M) antisymmetric


J4 = [gen4(2, 3), gen4(3, 1), gen4(1, 2)]
K4 = [gen4(0, 1), gen4(0, 2), gen4(0, 3)]
for M in J4 + K4:
    assert np.allclose(M.T @ eta4 + eta4 @ M, 0)


def rho(M):
    """action on covariant symmetric tensors, h -> -(M^T h + h M), as a 10x10 matrix in BAS"""
    return np.array([coords(-(M.T @ B + B @ M)) for B in BAS]).T


def comm(a, b):
    return a @ b - b @ a


for a, b in itertools.combinations(J4 + K4, 2):
    assert np.allclose(rho(comm(a, b)), comm(rho(a), rho(b)), atol=TOL)
Pinv = np.linalg.inv(P)
A = lambda M: Pinv @ rho(M) @ P
AJ, AK = [A(M) for M in J4], [A(M) for M in K4]
for X in AJ + AK:
    assert np.allclose(X.T @ eta10 + eta10 @ X, 0, atol=1e-8)
offblock = lambda X: max(np.abs(X[:6, 6:]).max(), np.abs(X[6:, :6]).max())
inblock = lambda X: max(np.abs(X[:6, :6]).max(), np.abs(X[6:, 6:]).max())
print("(2) rotations preserve the blocks (max off-block entry):", round(max(offblock(X) for X in AJ), 12),
      "; boosts are purely off-block, i.e. in the non-compact part p (max in-block entry):", round(max(inblock(X) for X in AK), 12))
w6 = np.sort(np.abs(np.linalg.eigvals(AJ[2][:6, :6]).imag))
w4 = np.sort(np.abs(np.linalg.eigvals(AJ[2][6:, 6:]).imag))
print("    |weights| of J_3 on V+:", np.round(w6, 6), " on V-:", np.round(w4, 6))
cas = lambda gens: -sum(g @ g for g in gens)
print("    rotation Casimir on V+:", np.round(np.sort(np.linalg.eigvalsh((cas(AJ)[:6, :6] + cas(AJ)[:6, :6].T) / 2)), 6),
      " on V-:", np.round(np.sort(np.linalg.eigvalsh((cas(AJ)[6:, 6:] + cas(AJ)[6:, 6:].T) / 2)), 6))

# ---------- (3) Cl(6,4) ----------
X2 = np.array([[0, 1], [1, 0]], dtype=complex); Y2 = np.array([[0, -1j], [1j, 0]]); Z2 = np.diag([1.0 + 0j, -1]); I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


gam = []
for k in range(5):
    gam.append(kron(*([Z2] * k + [X2] + [I2] * (4 - k))))
    gam.append(kron(*([Z2] * k + [Y2] + [I2] * (4 - k))))
gam = [g if a < 6 else 1j * g for a, g in enumerate(gam)]       # gamma_a^2 = eta10_aa
for a in range(10):
    for b in range(10):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * eta10[a, b] * np.eye(32))
chi = np.eye(32, dtype=complex)
for g in gam:
    chi = chi @ g
chi = chi / np.sqrt((chi @ chi)[0, 0])
assert np.allclose(chi @ chi, np.eye(32))
ce, cv = np.linalg.eigh((chi + chi.conj().T) / 2)
Vp, Vm = cv[:, ce > 0], cv[:, ce < 0]
assert Vp.shape[1] == 16 and Vm.shape[1] == 16


def lift(Am):
    """S with [S, gamma_c] = sum_a gamma_a Am[a,c]"""
    om = Am @ eta10          # omega^{ab} = A^a_c eta^{cb}
    assert np.allclose(om, -om.T, atol=1e-8)
    S = np.zeros((32, 32), dtype=complex)
    for a in range(10):
        for b in range(10):
            if abs(om[a, b]) > 1e-13:
                S += 0.25 * om[a, b] * gam[a] @ gam[b]
    return S


def check_lift(Am, S):
    for c in range(10):
        assert np.allclose(comm(S, gam[c]), sum(gam[a] * Am[a, c] for a in range(10)), atol=1e-8)
    assert np.allclose(comm(S, chi), 0, atol=1e-8)


SJ, SK = [lift(X) for X in AJ], [lift(X) for X in AK]
for Am, S in zip(AJ + AK, SJ + SK):
    check_lift(Am, S)
for (A1, S1), (A2, S2) in itertools.combinations(list(zip(AJ + AK, SJ + SK)), 2):
    assert np.allclose(lift(comm(A1, A2)), comm(S1, S2), atol=1e-8)
print("(3) Cl(6,4) built on C^32; spin lift is a homomorphism and commutes with the chirality: True")
print("    rotation lifts anti-Hermitian:", all(np.allclose(S, -S.conj().T) for S in SJ),
      "; boost lifts Hermitian (non-unitary):", all(np.allclose(S, S.conj().T) for S in SK))


def spin_content(Sgens, V):
    """multiplicities of spins j from the Casimir -sum S_i^2 restricted to the subspace with basis V"""
    C = V.conj().T @ (-sum(S @ S for S in Sgens)) @ V
    e = np.linalg.eigvalsh((C + C.conj().T) / 2)
    out = Counter()
    for v in e:
        j = (-1 + np.sqrt(1 + 4 * max(v, 0))) / 2
        j2 = int(round(2 * j))
        assert abs(2 * j - j2) < 1e-6, v
        out[j2] += 1
    return {(f"{j2 // 2}" if j2 % 2 == 0 else f"{j2}/2"): n // (j2 + 1) for j2, n in sorted(out.items())}


# ---------- (4) content of the 16 ----------
print("(4) DeWitt structure, observer's so(3):")
print("    16  (chi=+1):", spin_content(SJ, Vp), "   16' (chi=-1):", spin_content(SJ, Vm))
R = expm(2 * np.pi * SJ[2])
print("    exp(2 pi S_3) on the 32 = +1:", np.allclose(R, np.eye(32)), "  = -1:", np.allclose(R, -np.eye(32)))
Aplus = AJ[2].copy(); Aplus[6:, 6:] = 0
Aminus = AJ[2].copy(); Aminus[:6, :6] = 0
print("    separately: exp(2 pi S_3|so(6)) = -1:", np.allclose(expm(2 * np.pi * lift(Aplus)), -np.eye(32)),
      "; exp(2 pi S_3|so(4)) = -1:", np.allclose(expm(2 * np.pi * lift(Aminus)), -np.eye(32)), "  => loop class (1,1)")
# so(1,3): N^pm = (J -+ iK)/2 ; fix the sign so that both are su(2) and commute
for sgn in (+1, -1):
    NL = [(SJ[i] + sgn * 1j * SK[i]) / 2 for i in range(3)]
    NR = [(SJ[i] - sgn * 1j * SK[i]) / 2 for i in range(3)]
    ok = np.allclose(comm(NL[0], NL[1]), NL[2], atol=1e-8) or np.allclose(comm(NL[0], NL[1]), -NL[2], atol=1e-8)
    ok = ok and all(np.allclose(comm(a, b), 0, atol=1e-8) for a in NL for b in NR)
    if ok:
        break
assert ok
CL, CR = -sum(n @ n for n in NL), -sum(n @ n for n in NR)
for name, V in (("16 ", Vp), ("16'", Vm)):
    cl, cr = V.conj().T @ CL @ V, V.conj().T @ CR @ V
    assert np.allclose(comm(cl, cr), 0, atol=1e-8)
    e = np.linalg.eigvals(cl + np.pi * cr)        # generic combination separates the pairs
    found = Counter()
    for v in e:
        best = None
        for a in range(0, 7):
            for b in range(0, 7):
                val = (a / 2) * (a / 2 + 1) + np.pi * (b / 2) * (b / 2 + 1)
                if abs(v - val) < 1e-6:
                    best = (a, b)
        assert best is not None, v
        found[best] += 1
    print(f"    so(1,3) content of {name}:", {f"({a}/2,{b}/2)": n // ((a + 1) * (b + 1)) for (a, b), n in sorted(found.items())})

# ---------- (5) centralisers ----------
so_basis = []
for a in range(10):
    for b in range(a + 1, 10):
        W = np.zeros((10, 10)); W[a, b] = 1; W[b, a] = -1
        so_basis.append((W @ eta10, a < 6 and b < 6 or a >= 6 and b >= 6))     # A = omega eta^{-1}; compact flag


def centraliser(gens, compact_only=False):
    Bs = [B for B, c in so_basis if (c or not compact_only)]
    Mx = np.array([np.concatenate([comm(B, g).ravel() for g in gens]) for B in Bs]).T
    return null_space(Mx, rcond=1e-10).shape[1]


print("(5) dim centraliser of rho(so(1,3)) in so(6,4):", centraliser(AJ + AK),
      "; of rho(so(3)) in so(6,4):", centraliser(AJ), "; of rho(so(3)) in so(6)+so(4):", centraliser(AJ, True))

# ---------- (6) the eight structures, by explicit generators ----------
eps = np.zeros((3, 3, 3))
for i, j, k in itertools.permutations(range(3)):
    eps[i, j, k] = np.linalg.det(np.eye(3)[[i, j, k]])
L1 = [-eps[i] for i in range(3)]                                   # spin 1 on R^3
s3 = [np.zeros((3, 3)) for _ in range(5)]
s3[0][0, 1] = s3[0][1, 0] = 1 / np.sqrt(2); s3[1][0, 2] = s3[1][2, 0] = 1 / np.sqrt(2); s3[2][1, 2] = s3[2][2, 1] = 1 / np.sqrt(2)
s3[3] = np.diag([1, -1, 0]) / np.sqrt(2); s3[4] = np.diag([1, 1, -2]) / np.sqrt(6)
L2 = [np.array([[np.trace(Bq @ (Li @ Bp - Bp @ Li)) for Bp in s3] for Bq in s3]) for Li in L1]   # spin 2 on Sym^2_0
for Ls in (L1, L2):
    assert np.allclose(comm(Ls[0], Ls[1]), Ls[2]) or np.allclose(comm(Ls[0], Ls[1]), -Ls[2])
# quaternionic (spin 1/2 realified) representation on R^4: left multiplication by i/2, j/2, k/2
qi = np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], dtype=float)
qj = np.array([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]], dtype=float)
qk = qi @ qj
LH = [qi / 2, qj / 2, qk / 2]
assert np.allclose(comm(LH[0], LH[1]), LH[2])
REPS = {1: [np.zeros((1, 1))] * 3, 3: L1, 5: L2, 'H': LH}


def block(parts, i):
    mats = [REPS[p][i] for p in parts]
    n = sum(m.shape[0] for m in mats)
    out = np.zeros((n, n)); k = 0
    for m in mats:
        d = m.shape[0]; out[k:k + d, k:k + d] = m; k += d
    return out


def structure(r6, r4):
    gens = []
    for i in range(3):
        Am = np.zeros((10, 10)); Am[:6, :6] = block(r6, i); Am[6:, 6:] = block(r4, i)
        gens.append(Am)
    S = [lift(g) for g in gens]
    assert np.allclose(comm(S[0], S[1]), S[2], atol=1e-8) or np.allclose(comm(S[0], S[1]), -S[2], atol=1e-8)
    A6 = gens[2].copy(); A6[6:, 6:] = 0
    A4 = gens[2].copy(); A4[:6, :6] = 0
    a = 0 if np.allclose(expm(2 * np.pi * lift(A6)), np.eye(32)) else 1
    b = 0 if np.allclose(expm(2 * np.pi * lift(A4)), np.eye(32)) else 1
    tot = expm(2 * np.pi * S[2])
    sign = '+1' if np.allclose(tot, np.eye(32)) else ('-1' if np.allclose(tot, -np.eye(32)) else 'neither')
    return (a, b), sign, spin_content(S, Vp), spin_content(S, Vm), centraliser(gens, True)


print("(6) structures (R6, R4): loop class (a,b); exp(2 pi S_3) on the 32; 16; 16'; dim centraliser in so(6)+so(4)")
note_table = {((5, 1), (3, 1)): {'1': 2, '2': 2}, ((5, 1), (1, 1, 1, 1)): {'3/2': 4}, ((3, 3), (3, 1)): {'1/2': 4, '3/2': 2},
              ((3, 3), (1, 1, 1, 1)): {'0': 4, '1': 4}, ((3, 1, 1, 1), (3, 1)): {'0': 4, '1': 4}, ((3, 1, 1, 1), (1, 1, 1, 1)): {'1/2': 8},
              ((1,) * 6, (3, 1)): {'1/2': 8}, ((1,) * 6, (1,) * 4): {'0': 16}}
allok = True
for r6 in [(5, 1), (3, 3), (3, 1, 1, 1), (1,) * 6]:
    for r4 in [(3, 1), (1,) * 4]:
        ab, sign, c16, c16b, cen = structure(r6, r4)
        ok = (c16 == note_table[(r6, r4)]) and (c16 == c16b)
        half = all('/' in k for k in c16); integer = all('/' not in k for k in c16)
        lemma = ((sum(ab) % 2 == 1) == half) and ((sum(ab) % 2 == 0) == integer) and ((sign == '+1') == (ab[0] == ab[1]))
        allok = allok and ok and lemma
        print(f"    {'+'.join(map(str, r6)):12s} {'+'.join(map(str, r4)):8s} {ab}  {sign:3s}  {str(c16):28s} {str(c16b):28s} cen {cen:2d}"
              f"  agrees with note: {ok}  lemma: {lemma}")
print("    all eight rows agree with the note's table and the lemma:", allok)
print("    Spin(3) structures that do NOT factor through SO(3) (exist as associated bundles only on spin X):")
for r6, r4 in [((1,) * 6, ('H',)), (('H', 1, 1), (1,) * 4), (('H', 1, 1), ('H',)), (('H', 1, 1), (3, 1))]:
    ab, sign, c16, c16b, cen = structure(r6, r4)
    print(f"    {'+'.join(map(str, r6)):12s} {'+'.join(map(str, r4)):8s} exp(2 pi S_3): {sign:8s} 16: {str(c16):36s} 16': {str(c16b)}")
