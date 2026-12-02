"""rc1_so10_operator_coefficients.py -- referee check (29 Oct 2026), written from scratch (imports nothing from the
audit or the record).

Goal: the coefficients of the dimension-6 operators behind p -> e+ pi0 from tree-level exchange of the 24 (6,2,2)
vectors of SO(10) -> Pati-Salam, starting from an explicit Clifford algebra, with no reference formula as input.

Method.
1. Gamma matrices of Cl(10) (32 x 32, tensor products of Pauli matrices); the 16 = one chirality.
2. Generators Sigma_AB = (i/4)[G_A, G_B]; checked to act on G_C as the vector rep. Canonical normalisation
   T_AB = Sigma_AB / sqrt(2), so that Tr_10(T^2) = 1 and Tr_16(T^2) = 2 (SO(10) coupling g = g4 = gL = gR).
3. SM content of the 16 from the Cartan weights: B-L, T3L, T3R, Y, Q; colour labels from the SO(6) weights.
4. Heavy vectors A^a, a in (6,2,2) (A in 1..6, B in 7..10), all of mass M (the 54 vev gives the whole (6,2,2) one
   mass). Integrating them out at tree level:  L_eff = -(g^2 / 2M^2) sum_a J^a_mu J^a^mu,  J^a = psi^+ sigmabar T^a psi.
   The (6,2,2) is split by hypercharge into X,Y (|Y| = 5/6) and X',Y' (|Y| = 1/6).
5. Coefficients read off:
   (a) vector form, before any Fierz: coefficient of the monomial (u^c_1+ sigmabar u_2)(e^c+ sigmabar d_3);
       Nath-Fileviez Perez (hep-ph/0601023, eqs. 12-15) write k1^2 = g^2/(2 M^2) here.
   (b) scalar (lattice) form after the Fierz identity (chi+ sigmabar psi)(eta+ sigmabar xi) = 2 (chi+ eta+)(psi xi)
       (checked numerically below from the sigma-matrix completeness relation plus one Grassmann transposition):
       C(e^c) = coefficient of (u^c_1+ e^c+)(u_2 d_3), C(e) = coefficient of (u^c_1+ d^c_2+)(u_3 e).
   All at V_CKM = 1 (one family); the CKM weights 1 and |V_ud|^2 attach to the two SU(2)-contraction terms, which are
   printed separately so their relative sign is visible.
"""
import itertools
import math
import sys

import numpy as np

sys.stdout.reconfigure(newline="\n")
np.set_printoptions(precision=6, suppress=True)

s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


# ------------------------------------------------------------------------------------------------ 1. Clifford algebra
G = []
for k in range(5):
    pre = [s3] * k
    post = [s0] * (4 - k)
    G.append(kron(*pre, s1, *post))
    G.append(kron(*pre, s2, *post))
for A in range(10):
    for B in range(10):
        ac = G[A] @ G[B] + G[B] @ G[A]
        assert np.allclose(ac, 2 * (A == B) * np.eye(32))
G11 = kron(s3, s3, s3, s3, s3)
assert np.allclose(G11 @ G11, np.eye(32))
for A in range(10):
    assert np.allclose(G11 @ G[A] + G[A] @ G11, 0)


def Sigma(A, B):
    # sign chosen so that Sigma_AB and M_AB are the same Lie-algebra element: the gamma matrices are then an
    # intertwiner, [rho_S(X), G_C] = G_D rho_V(X)_DC (checked below). The opposite sign is the same subalgebra with
    # X -> -X; only T^a (x) T^a enters the exchange, so either sign gives the same coefficients.
    return -0.25j * (G[A] @ G[B] - G[B] @ G[A])


def Mvec(A, B):
    m = np.zeros((10, 10), dtype=complex)
    m[A, B] = -1j
    m[B, A] = 1j
    return m


# check: [Sigma_AB, G_C] = sum_D G_D (M_AB)_{DC}  (Gamma transforms as the vector representation)
worst = 0.0
for A, B in itertools.combinations(range(10), 2):
    S = Sigma(A, B)
    Mv = Mvec(A, B)
    for C in range(10):
        lhs = S @ G[C] - G[C] @ S
        rhs = sum(G[D] * Mv[D, C] for D in range(10))
        worst = max(worst, np.max(np.abs(lhs - rhs)))
print(f"[Sigma_AB, G_C] = G_D (M_AB)_DC with (M_AB)_CD = -i(d_AC d_BD - d_AD d_BC): max residual {worst:.1e}")
assert worst < 1e-12
print(f"Tr_10(M_AB^2) = {np.trace(Mvec(0, 6) @ Mvec(0, 6)).real:.1f}  -> canonical T = M/sqrt2 has Tr_10 = 1")

# the 16: G11 = +1 eigenspace (the diagonal basis of the tensor-product construction)
diag11 = np.real(np.diag(G11))
idx16 = [i for i in range(32) if diag11[i] > 0]
assert len(idx16) == 16
P16 = np.eye(32)[:, idx16]


def T16(A, B):
    """canonically normalised generator restricted to the 16."""
    return P16.T @ (Sigma(A, B) / math.sqrt(2)) @ P16


print(f"Tr_16(T^2) = {np.trace(T16(0, 6) @ T16(0, 6)).real:.4f} (expected 2 = T(16) for T(10) = 1)")

# ------------------------------------------------------------------------------------------------ 3. SM content
H = [np.real(np.diag(T16(2 * k, 2 * k + 1))) * math.sqrt(2) for k in range(5)]   # Sigma_{2k,2k+1}, diagonal
for k in range(5):
    assert np.allclose(np.diag(np.diag(T16(2 * k, 2 * k + 1))), T16(2 * k, 2 * k + 1))
cm = (H[3] - H[4]) / 2          # nonzero (+-1/2) on one SO(4) chirality class, zero on the other
cp = (H[3] + H[4]) / 2
assert all((abs(cm[i]) > 1e-9) != (abs(cp[i]) > 1e-9) for i in range(16))
h6 = H[0] + H[1] + H[2]
classL = [i for i in range(16) if abs(cm[i]) > 1e-9]      # declared (4,2,1): SU(2)_L doublets
sgn = 1.0 if sorted(set(np.round(h6[classL], 6))) == [-0.5, 1.5] else -1.0
BL = -(2.0 / 3.0) * sgn * h6
assert sorted(set(np.round(BL[classL], 6))) == sorted({round(1 / 3, 6), -1.0})
T3L = np.where(np.abs(cm) > 1e-9, cm, 0.0)
T3R = np.where(np.abs(cp) > 1e-9, cp, 0.0)
Y = T3R + BL / 2
Q = T3L + Y

states = {}
for i in range(16):
    w = (H[0][i], H[1][i], H[2][i])
    odd = [j for j in range(3) if sum(1 for k in range(3) if np.sign(w[k]) == np.sign(w[j])) == 1]
    if abs(BL[i] - 1 / 3) < 1e-9:          # quark: colour = position of the odd-one-out SO(6) weight entry
        col = odd[0] + 1
        name = ("u" if T3L[i] > 0 else "d") + str(col)
    elif abs(BL[i] + 1) < 1e-9:
        name = "nu" if T3L[i] > 0 else "e"
    elif abs(BL[i] + 1 / 3) < 1e-9:        # antiquark: weight -w of the quark of the same label -> same odd position
        col = odd[0] + 1
        name = ("uc" if T3R[i] < 0 else "dc") + str(col)
    else:
        name = "ec" if T3R[i] > 0 else "nuc"
    assert name not in states, name
    states[name] = i
assert len(states) == 16
print("16 content (name: B-L, T3L, T3R, Y, Q):")
for name, i in sorted(states.items(), key=lambda kv: kv[1]):
    print(f"  {name:4s}: B-L {BL[i]:+.3f}, T3L {T3L[i]:+.2f}, T3R {T3R[i]:+.2f}, Y {Y[i]:+.3f}, Q {Q[i]:+.3f}")
expectQ = {"u": 2 / 3, "d": -1 / 3, "nu": 0, "e": -1, "uc": -2 / 3, "dc": 1 / 3, "ec": 1, "nuc": 0}
for name, i in states.items():
    assert abs(Q[i] - expectQ[name.rstrip("123")]) < 1e-9, name

# ------------------------------------------------------------------------------------------------ 4. heavy vectors
heavy = [(A, B) for A in range(6) for B in range(6, 10)]
Tg = {ab: T16(*ab) for ab in heavy}
# hypercharge of each heavy direction (complex combinations): diagonalise ad_Y on the 24-dim real span
Ymat = np.diag(Y)
basis = [Tg[ab] for ab in heavy]
Gram = np.array([[np.trace(bi.conj().T @ bj) for bj in basis] for bi in basis])
adY = np.array([[np.trace(bi.conj().T @ (Ymat @ bj - bj @ Ymat)) for bj in basis] for bi in basis])
Mad = np.linalg.solve(Gram, adY)
evals = np.sort(np.round(np.linalg.eigvals(Mad).real, 6))
print("hypercharge eigenvalues of ad_Y on the (6,2,2):", sorted(set(evals)), "multiplicities",
      [int(np.sum(np.abs(evals - v) < 1e-6)) for v in sorted(set(evals))])
# projector onto the X,Y (|Y| = 5/6) and X',Y' (|Y| = 1/6) parts of the complexified span
w_, V_ = np.linalg.eig(Mad)


def gen_set(target):
    """an orthonormal real basis of Hermitian generators spanning the |Y| = target part."""
    cols = [V_[:, k] for k in range(24) if abs(abs(w_[k].real) - target) < 1e-6]
    mats = [sum(c[j] * basis[j] for j in range(24)) for c in cols]
    herm = []
    for m in mats:
        herm += [m + m.conj().T, 1j * (m - m.conj().T)]
    vecs = np.array([h.ravel() for h in herm])
    # Gram-Schmidt with the inner product Tr(A^+ B)/2 (so that each T has Tr_16(T^2) = 2)
    out = []
    for h in herm:
        v = h.copy()
        for o in out:
            v = v - np.trace(o.conj().T @ v) / np.trace(o.conj().T @ o) * o
        if np.linalg.norm(v) > 1e-9:
            out.append(v * math.sqrt(2.0 / np.trace(v.conj().T @ v).real))
    return out


XY = gen_set(5 / 6)
XpYp = gen_set(1 / 6)
print(f"real generators: X,Y {len(XY)}, X',Y' {len(XpYp)} (expected 12 + 12)")
assert len(XY) == 12 and len(XpYp) == 12
# completeness check: sum over the 24 of T x T equals the same sum over the (A,B) basis
full_ab = sum(np.kron(Tg[ab], Tg[ab]) for ab in heavy)
full_y = sum(np.kron(t, t) for t in XY + XpYp)
print(f"sum_a T^a (x) T^a: (A,B) basis vs hypercharge basis, max diff {np.max(np.abs(full_ab - full_y)):.1e}")
assert np.max(np.abs(full_ab - full_y)) < 1e-10


def S(gens, I, J, K, L):
    """sum_a T^a_{IJ} T^a_{KL} over a generator set (indices are state names)."""
    i, j, k, l = (states[x] for x in (I, J, K, L))
    return sum(t[i, j] * t[k, l] for t in gens)


# ------------------------------------------------------------------------------------------------ Fierz factor
# (chi+_ad sbar^{mu ad a} psi_a)(eta+_bd sbar_mu^{bd b} xi_b) = 2 eps^{ad bd} eps^{ab} chi+_ad psi_a eta+_bd xi_b
#   = -2 (chi+_ad eps^{ad bd} eta+_bd)(psi_a eps^{ab} xi_b)    [one transposition, psi_a past eta+_bd]
#   = -2 (chi+ eta+)(-(psi xi)) = +2 (chi+ eta+)(psi xi)          [psi_a xi^a = -psi^a xi_a, DHM conventions]
sb = [s0, -s1, -s2, -s3]
eta = [1, -1, -1, -1]
epsU = np.array([[0, 1], [-1, 0]], dtype=complex)
comp = sum(eta[m] * np.einsum("ij,kl->ikjl", sb[m], sb[m]) for m in range(4))   # [ad, bd, a, b]
target = 2 * np.einsum("ik,jl->ikjl", epsU, epsU)      # [ad, bd, a, b] = 2 eps^{ad bd} eps^{ab}
print(f"completeness sbar^mu_(ad a) sbar_mu(bd b) = 2 eps^(ad bd) eps^(ab): max residual {np.max(np.abs(comp - target)):.1e}")
assert np.max(np.abs(comp - target)) < 1e-12
FIERZ = 2.0

# ------------------------------------------------------------------------------------------------ 5. coefficients
# L_eff = -(g^2/2M^2) sum_a sum_{IJKL} T^a_IJ T^a_KL (psi_I+ sbar psi_J)(psi_K+ sbar psi_L); units g^2/M^2 below.
print("=" * 100)
print("Vector form, before Fierz (units g^2/M^2): coefficient of (u^c_1+ sbar u_2)(e^c+ sbar d_3)")
for lab, gens in (("X,Y only", XY), ("X',Y' only", XpYp), ("all 24", XY + XpYp)):
    c = -0.5 * (S(gens, "uc1", "u2", "ec", "d3") + S(gens, "ec", "d3", "uc1", "u2"))
    print(f"  {lab:12s}: {c.real:+.6f}{c.imag:+.6f}i   (k1^2 = g^2/(2M^2) -> magnitude 0.5)")


def scalar_coeff(gens, A_, B_, C_, D_):
    """coefficient of the monomial (psi_A+ psi_B+)(psi_C psi_D), A != B, C != D, after the Fierz map
    (psi_I+ sbar psi_J)(psi_K+ sbar psi_L) -> 2 (psi_I+ psi_K+)(psi_J psi_L) and the symmetry of both bilinears."""
    tot = 0.0
    for (I, K) in ((A_, B_), (B_, A_)):
        for (J, L) in ((C_, D_), (D_, C_)):
            tot += S(gens, I, J, K, L)
    return -0.5 * FIERZ * tot


print("=" * 100)
print("Scalar (lattice) form after Fierz (units g^2/M^2); the two SU(2)-contraction terms shown separately")
rows = {}
for lab, gens in (("X,Y only", XY), ("X',Y' only", XpYp), ("all 24", XY + XpYp)):
    # e^c channel: (u^c_1+ e^c+)(u_2 d_3); term A = (uc1 u2)(ec d3) [weight 1], term B = (uc1 d3)(ec u2) [weight |Vud|^2]
    tA = -0.5 * FIERZ * (S(gens, "uc1", "u2", "ec", "d3") + S(gens, "ec", "d3", "uc1", "u2"))
    tB = -0.5 * FIERZ * (S(gens, "uc1", "d3", "ec", "u2") + S(gens, "ec", "u2", "uc1", "d3"))
    cec = scalar_coeff(gens, "uc1", "ec", "u2", "d3")
    # e channel: (u^c_1+ d^c_2+)(u_3 e); term A = (uc1 u3)(dc2 e) [k1-type], term B = (dc2 u3)(uc1 e) [k2-type]
    sA = -0.5 * FIERZ * (S(gens, "uc1", "u3", "dc2", "e") + S(gens, "dc2", "e", "uc1", "u3"))
    sB = -0.5 * FIERZ * (S(gens, "dc2", "u3", "uc1", "e") + S(gens, "uc1", "e", "dc2", "u3"))
    ce = scalar_coeff(gens, "uc1", "dc2", "u3", "e")
    rows[lab] = (cec, ce)
    print(f"  {lab:12s}: C(e^c) = {cec.real:+.4f} (terms {tA.real:+.4f}, {tB.real:+.4f});  "
          f"C(e) = {ce.real:+.4f} (terms {sA.real:+.4f}, {sB.real:+.4f})")
# colour structure: the coefficient is eps_ijk-shaped (all permutations equal magnitude, repeated colours zero)
print("colour structure of C(e^c), all 24, coefficient of (u^c_i+ e^c+)(u_j d_k):")
for (i, j, k) in itertools.product((1, 2, 3), repeat=3):
    if len({i, j, k}) < 3 and not (i == j == k):
        pass
    c = scalar_coeff(XY + XpYp, f"uc{i}", "ec", f"u{j}", f"d{k}") if j != k or True else 0
    if abs(c) > 1e-12 or len({i, j, k}) == 3:
        print(f"   (i,j,k) = ({i},{j},{k}): {c.real:+.4f}")
cec, ce = rows["all 24"]
cec5, ce5 = rows["X,Y only"]
print("=" * 100)
print("Summary (units g^2/M^2, V = 1):")
print(f"  SO(10), all (6,2,2): |C(e^c)| = {abs(cec):.4f}, |C(e)| = {abs(ce):.4f};  expected (1+|Vud|^2) = 2 each")
print(f"  SU(5)-type, X,Y only: |C(e^c)| = {abs(cec5):.4f}, |C(e)| = {abs(ce5):.4f};  expected 2 and 1")
print(f"  record's implicit lattice coefficient k1^2 (1+|Vud|^2) = 0.5 x 2 = 1.0 (no Fierz factor) -> ratio "
      f"{abs(cec) / 1.0:.4f} in amplitude")
print(f"  bracket |C(e^c)|^2 + |C(e)|^2: SO(10) {abs(cec) ** 2 + abs(ce) ** 2:.4f}, SU(5)-type "
      f"{abs(cec5) ** 2 + abs(ce5) ** 2:.4f}; X' factor at V = 1: {(abs(cec) ** 2 + abs(ce) ** 2) / (abs(cec5) ** 2 + abs(ce5) ** 2):.4f}")
V = 0.97367
print(f"  X' factor at |Vud| = {V}: 2(1+V^2)^2 / [(1+V^2)^2 + 1] = {2 * (1 + V * V) ** 2 / ((1 + V * V) ** 2 + 1):.4f}")
