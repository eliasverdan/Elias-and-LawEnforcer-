"""r1a_beta_stab.py - Scoping CB, route R1 (a),(d),(e). 20 Nov 2026. Exact rationals for the betas, numpy for stabilisers.

CONVENTIONS: b = (11/3)C2 - (2/3) sum_Weyl T - (1/3) sum_complex-scalar T; T(fund)=1/2; b>0 free (REPORT_S2 s.1).
Family 16 = (4,2,1)+(4b,1,2). X = (4b,1,2) complex scalar. Phi = (1,2,2) complex scalar.

EXPECTED (written before the first run)
 E1  N families + X + Phi: b = (44/3-4N/3-1/3, 22/3-4N/3-1/3, 22/3-4N/3-1); at N=3 (31/3, 3, 7/3), all > 0;
     b_R > 0 for N <= 4 only.
 E2  Stabiliser of <X> = e4 (x) up in su(4)+su(2)_R has dimension 9 (su(3)+u(1)); same for S = X X^T;
     the u(1) is Y = T3R + (B-L)/2 up to normalisation; c = -1_4 flips X and fixes S.
 E3  An entangled X (rank 2) has a different, colour-breaking stabiliser (so the direction is a dynamical question).
 E4  The Majorana matrix from (psi X^dag)(psi X^dag) on the 8 states of (4b,1,2) has rank 1 (only nu^c lifted).
 E5  Colour-singlet, Y = 0 states: exactly one in Sym^2(8) (B-L = +-2), none in Lambda^2(8).
 E6  SO(n)' versions (X in the vector, n copies): b_R at N=3 with Phi = 10/3 - 2n/3 - 1/3 > 0 for n <= 4;
     hidden-group coefficient > 0 for SO(3)' and SO(4)'.
"""
# CHOICES (recorded after run 1, output kept as out_r1a_run1_superseded.txt; the header above is unchanged)
#  C1  Run 1 put the vev at (e4, T3R = +1/2) and labelled it nu^c. With X = (4b,1,2) the lepton entry has B-L = +1, so
#      the Y = 0 (nu^c-type) component is T3R = -1/2 ("down"). The vev and the labels are moved there; "e4 (x) up" in
#      E2 is to be read as "the Y = 0 lepton component". Dimensions are unchanged by the SU(2)_R rotation.
#  C2  The bracketed hand guess "7" for the entangled stabiliser was wrong (computed: 6); the remark is removed.
#  C3  SO(n >= 5)' coefficients are printed in the normalisation T(vector) = 1, C2(adj) = n-2; SO(3)', SO(4)' in the
#      SU(2) normalisation. Only the signs are used.
from fractions import Fraction as Fr
import itertools
import numpy as np

print("== E1 betas: N x 16 + X(4b,1,2) + Phi(1,2,2), complex scalars ==")


def beta(N, nX=1, nPhi=1, phi_real=False):
    b4 = Fr(44, 3) - Fr(2, 3) * N * (Fr(1, 2) * 2 + Fr(1, 2) * 2) - Fr(1, 3) * nX * (Fr(1, 2) * 2)
    wphi = Fr(1, 6) if phi_real else Fr(1, 3)
    bL = Fr(22, 3) - Fr(2, 3) * N * (4 * Fr(1, 2)) - wphi * nPhi * (2 * Fr(1, 2))
    bR = Fr(22, 3) - Fr(2, 3) * N * (4 * Fr(1, 2)) - Fr(1, 3) * nX * (4 * Fr(1, 2)) - wphi * nPhi * (2 * Fr(1, 2))
    return b4, bL, bR


for N in range(1, 7):
    b = beta(N)
    print(f" N={N}: b=(b4,bL,bR)=({b[0]},{b[1]},{b[2]})  all free: {all(x > 0 for x in b)}")
print(" no scalars, N=3:", beta(3, 0, 0), "  X only, N=3:", beta(3, 1, 0), "  X + real Phi, N=3:", beta(3, 1, 1, True))
print(" with X_L=(4,2,1) added by parity (b4 -1/3, bL -2/3), N=3:",
      (beta(3)[0] - Fr(1, 3), beta(3)[1] - Fr(2, 3), beta(3)[2]))

print("\n== E2/E3 stabilisers ==")
# su(4) basis (anti-Hermitian i*lambda), su(2) basis
def su_basis(n):
    B = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = 1; m[j, i] = 1; B.append(1j * m)
            m = np.zeros((n, n), complex); m[i, j] = -1j; m[j, i] = 1j; B.append(1j * m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        B.append(1j * m)
    return B


G4 = su_basis(4)
G2 = su_basis(2)
I4, I2 = np.eye(4), np.eye(2)
# X in (4bar, 2): 4x2 matrix; delta X = conj(A) X + X B^T  (A in su(4), B in su(2)_R)
gens = [("su4", A, np.zeros((2, 2))) for A in G4] + [("su2R", np.zeros((4, 4)), B) for B in G2]


def dX(A, B, X):
    return A.conj() @ X + X @ B.T


def vecS(X):
    v = X.reshape(-1)
    return np.outer(v, v)


def dS(A, B, X):
    d = dX(A, B, X).reshape(-1)
    v = X.reshape(-1)
    return np.outer(d, v) + np.outer(v, d)


def stab(fn, X):
    cols = []
    for _, A, B in gens:
        d = fn(A, B, X).reshape(-1)
        cols.append(np.concatenate([d.real, d.imag]))
    M = np.array(cols).T
    u, s, vt = np.linalg.svd(M)
    rank = int((s > 1e-10).sum())
    null = vt[rank:]
    return len(gens) - rank, null


X0 = np.zeros((4, 2), complex); X0[3, 1] = 1.0          # lepton entry, T3R = -1/2: the Y = 0, nu^c-type component (C1)
dimX, nullX = stab(dX, X0)
dimS, nullS = stab(dS, X0)
print(f" product vev (Y=0 lepton component): dim Stab(X) = {dimX}, dim Stab(S=XX^T) = {dimS}  (plus su(2)_L, 3) -> total {dimX+3}")
# identify: the stabiliser contains su(3) on e1..e3 (8) and one u(1)
# u(1) candidate: Y = T3R + (B-L)/2 ; on 4: B-L = diag(1/3,1/3,1/3,-1); on 4bar: minus that. X=(4b,2).
BL4 = np.diag([1 / 3, 1 / 3, 1 / 3, -1.0])
T3 = np.diag([0.5, -0.5])
A_Y = 1j * BL4 / 2          # acts on 4; on 4bar via conj -> -i BL/2
B_Y = 1j * T3
print("  Y-generator annihilates X0:", np.allclose(dX(A_Y, B_Y, X0), 0),
      "; (B-L) alone:", np.allclose(dX(1j * BL4, 0 * B_Y, X0), 0), "; T3R alone:", np.allclose(dX(0 * A_Y, B_Y, X0), 0))
Ych = {}
names = {(0, 0): "d^c-type", (0, 1): "u^c-type", (3, 0): "e^c-type", (3, 1): "nu^c-type"}
for (i, a), nm in names.items():
    E = np.zeros((4, 2), complex); E[i, a] = 1
    y = (dX(A_Y, B_Y, E)[i, a] / 1j).real
    bl = (dX(1j * BL4, 0 * B_Y, E)[i, a] / 1j).real
    print(f"   X component {nm:10s}: B-L = {bl:+.3f}, Y = {y:+.3f}")
c = -np.eye(4)
print("  c = -1_4 on X0 gives -X0:", np.allclose(c.conj() @ X0, -X0), "; on S: invariant:",
      np.allclose(vecS(c.conj() @ X0), vecS(X0)))
print("  => Stab_G(S) = Stab_G(X) x {1, c}; with tau: X -> -X gauged, Stab(X) contains (c, tau): unbroken = SM x Z2[c tau].")
print("  B-L of S = 2 x (B-L of X0) =", 2 * (dX(1j * BL4, 0 * B_Y, X0)[3, 1] / 1j).real, " (nonzero), Y of S = 0, quadrality 2 (even)")
# broken generators / Goldstones
print(f"  broken generators = {len(gens) - dimX} of 18; X has 16 real components -> {16 - (len(gens) - dimX)} physical scalars")
Xe = np.zeros((4, 2), complex); Xe[3, 1] = 1 / np.sqrt(2); Xe[2, 0] = 1 / np.sqrt(2)
dimXe, _ = stab(dX, Xe)
dimSe, _ = stab(dS, Xe)
print(f" entangled vev (e4 down + e3 up)/sqrt2: dim Stab(X) = {dimXe}, dim Stab(S) = {dimSe}"
      "  (not 9: colour is broken)")
print("  delta = det(X^dag X)/tr^2: product", np.linalg.det(X0.conj().T @ X0).real,
      " entangled", (np.linalg.det(Xe.conj().T @ Xe) / np.trace(Xe.conj().T @ Xe) ** 2).real)

print("\n== E4 Majorana matrix from (psi X^dag)(psi X^dag) ==")
v = X0.conj().reshape(-1)
M = np.outer(v, v)
print(" rank on the 8 states of (4b,1,2):", np.linalg.matrix_rank(M), "; nonzero entry index (row-major i*2+a):",
      [int(k) for k in np.nonzero(np.diag(M))[0]], "= (e4, T3R=-1/2) = nu^c")

print("\n== E5 colour-singlet, Y=0 states in Sym^2 and Lambda^2 of (4b,1,2) ==")
# states of X=(4b,1,2): colour weight (two-component for su(3) antitriplet; leptons (0,0)), B-L, T3R
w3 = [(1, 0), (-1, 1), (0, -1)]
states = []
for i in range(4):
    for a in range(2):
        cw = tuple(-x for x in w3[i]) if i < 3 else (0, 0)
        bl = Fr(-1, 3) if i < 3 else Fr(1)
        t3 = Fr(1, 2) if a == 0 else Fr(-1, 2)
        states.append((cw, bl, t3, i < 3))
def count(pairs):
    out = []
    for s, t in pairs:
        if s[3] or t[3]:
            continue       # any quark: the colour singlet needs three antitriplets or 3 x 3bar; none in 3b x 3b, 3b x 1
        y = s[2] + t[2] + (s[1] + t[1]) / 2
        out.append((s[1] + t[1], y))
    return out
sym = count([(states[i], states[j]) for i in range(8) for j in range(i, 8)])
alt = count([(states[i], states[j]) for i in range(8) for j in range(i + 1, 8)])
print(" Sym^2: colour singlets (B-L, Y):", [(str(a), str(b)) for a, b in sym], "-> Y=0 count", sum(1 for a, b in sym if b == 0))
print(" Lam^2: colour singlets (B-L, Y):", [(str(a), str(b)) for a, b in alt], "-> Y=0 count", sum(1 for a, b in alt if b == 0))
print(" (3b x 3b = 3 + 6b and 3b x 1 = 3b contain no colour singlet.)")

print("\n== E6 continuous versions: X in (4b,1,2 ; R') ==")
print(" invariant bilinear: delta^{ab} X_a X_b (SO(n)' vector) is symmetric in the PS index -> Sym^2(8) = (10b,1,3)+(6,1,1);")
print("                     eps^{ab} X_a X_b (SU(2)' doublet) is antisymmetric          -> Lam^2(8) = (6,1,3)+(10b,1,1).")
print(" dims check: Sym^2 36 = 10*3+6*1 =", 10 * 3 + 6, "; Lam^2 28 = 6*3+10*1 =", 6 * 3 + 10)
for n in range(1, 7):
    b4, bL, bR = beta(3, nX=n, nPhi=1)
    # hidden group SO(n)': vector index T = 1 (normalised so that SU(2) doublet = 1/2, SO(3) triplet = 2, SO(4)=(2,2): 1 per factor)
    if n == 1:
        hid = "Z2 (no coefficient)"
    elif n == 2:
        hid = f"SO(2)'=U(1)': b' = -(1/3) sum q^2 = {-Fr(1,3)*8*2} (charges +-1, 8 PS components each): NOT free"
    elif n == 3:
        hid = f"SO(3)': b' = 22/3 - (1/3)*2*8 = {Fr(22,3) - Fr(1,3)*2*8}"
    elif n == 4:
        hid = f"SO(4)'=SU(2)xSU(2): each b' = 22/3 - (1/3)*(1/2)*2*8 = {Fr(22,3) - Fr(1,3)*Fr(1,2)*2*8}"
    else:
        # SO(n): C2(adj) = n-2 in the normalisation T(vector) = 1
        hid = f"SO({n})': b' = (11/3)({n}-2) - (1/3)*1*8 = {Fr(11,3)*(n-2) - Fr(1,3)*8}"
    print(f" n={n}: PS b at N=3 with Phi = ({b4},{bL},{bR}) free: {all(x > 0 for x in (b4, bL, bR))};  {hid}")
    print(f"       c of the n-fold epsilon invariant X^n: {(-1)**n:+d}" + ("  (a c-odd gauge-invariant boson unless O(n)' is gauged)" if n % 2 and n > 1 else ""))
bq = beta(3, nX=2, nPhi=1)
print(f" SU(2)' doublet X (2 copies): PS b at N=3 = ({bq[0]},{bq[1]},{bq[2]}); b' = 22/3 - (1/3)(1/2)8 = {Fr(22,3)-Fr(1,3)*Fr(1,2)*8};"
      " invariant bilinear in Lam^2: no SM singlet (E5).")
# rank-one vev of an SU(2)' doublet X: unbroken extra U(1)
# X_{(i a), A}: 8 x 2; vev x0 (x) e1.  Phases: U(1)_{B-L}, U(1)_R(T3R), U(1)'(T3').
ch = np.array([[1.0, -0.5, 0.5]])   # charges of the vev component under (B-L, T3R, T3')
print(" SU(2)' rank-one vev x0(x)e1: unbroken abelian directions among (B-L, T3R, T3') =", 3 - np.linalg.matrix_rank(ch),
      "(Y and one more: an extra massless U(1); B-L is locked to T3', not broken)")
print("DONE")
