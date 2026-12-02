"""Classification of the finite Dirac operators the fibre allows: the real space of odd,
Hermitian, J-commuting operators on S (one family), decomposed under the Pati-Salam action.
Also: test of the sector-split complex-Hermitian family Yukawa ansatz (two families)."""
import numpy as np
import fst_check3 as F3
from fst_check3 import (N, chi, P16, P16b, Jconj, decompose, real_closure, rng, g4, I8, chi_p, P4, P4b, close)

print("=== Dirac menu: all odd, Hermitian, J-commuting operators on S (one family) ===")
# spanning set: odd operators |i><j| and i|i><j| with i in S+, j in S- (and images)
idx_p = np.where(np.abs(np.diag(P16)) > 0.5)[0]
idx_m = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
gens = []
for i in idx_p:
    for j in idx_m:
        E = np.zeros((N, N), complex); E[i, j] = 1.0
        gens.append(E)
# physical projection (self-adjoint and J-commuting), as a real orthonormal basis
def phys_basis(mats):
    phys = []
    for Y in mats:
        for Z in (Y, 1j*Y):
            Z = (Z + Z.conj().T)/2
            Z = (Z + Jconj(Z))/2
            phys.append(Z)
    A = np.array([np.concatenate([z.real.ravel(), z.imag.ravel()]) for z in phys])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > 1e-8*max(1.0, s[0])))
    return [b[:N*N].reshape(N, N) + 1j*b[N*N:].reshape(N, N) for b in vt[:k]]
W = phys_basis(gens)
print("real dim of odd Hermitian J-commuting operators:", len(W), " (expect 256)")
print("check odd:", all(close(w @ chi + chi @ w, 0*w) for w in W), " Hermitian:", all(close(w, w.conj().T) for w in W),
      " J-commuting:", all(close(Jconj(w), w) for w in W))
decompose(W, "full Dirac menu")
print("expected: Dirac (1,2,2) 8 real + (15,2,2) 120 real; R-Majorana Sym^2 = (10,1,3) 60 + (6,1,1) 12; "
      "L-Majorana Lambda^2 = (6,3,1) 36 + (10,1,1) 20; total 256")

print("\n=== Family structure: sector-split Yukawa ansatz with complex Hermitian family matrices (2 families) ===")
Nf = 2
Y = [rng.normal(size=(Nf, Nf)) + 1j*rng.normal(size=(Nf, Nf)) for _ in range(4)]
Y = [(y + y.conj().T)/2 for y in Y]                       # Hermitian complex
X = [1j*np.kron(I8, g4[b]) for b in range(4)]              # i(1 x gamma_b): Hermitian, odd, J-invariant
D_split = sum(np.kron(P4 @ X[b], Y[b]) + np.kron(P4b @ X[b], np.conj(Y[b])) for b in range(4))
D_same = sum(np.kron(X[b], Y[b]) for b in range(4))
# J on S x C^Nf = J_S x conj
from fst_check2 import C, Cinv
Cbig = np.kron(C, np.eye(Nf)); Cbig_inv = np.kron(Cinv, np.eye(Nf))
def Jbig(Xop):
    return Cbig @ np.conj(Xop) @ Cbig_inv
chib = np.kron(chi, np.eye(Nf))
for name, D in [("same-Y on both sectors, complex Hermitian Y", D_same), ("sector-split (Y on 4-sector, conj Y on 4bar-sector)", D_split)]:
    print(f"{name}: Hermitian {close(D, D.conj().T)}, odd {close(D @ chib + chib @ D, 0*D)}, J-commuting {close(Jbig(D), D)}")
Yr = [y.real for y in Y]
D_real = sum(np.kron(X[b], Yr[b]) for b in range(4))
print(f"same-Y with REAL symmetric Y: Hermitian {close(D_real, D_real.conj().T)}, odd {close(D_real @ chib + chib @ D_real, 0*D_real)}, J-commuting {close(Jbig(D_real), D_real)}")

print("\n=== Single-direction Yukawa (fibre-distinguished conformal direction) ===")
# Dirac block along one direction b0 with family matrix Y: up- and down-type mass matrices are proportional
# (a real 4-vector in V- is a quaternion, both singular values equal); shown here by the singular values of
# the 2_R -> 2_L block for a single direction vs two directions.
def dirac_block_sv(dirs):
    Db = sum(np.kron(P4 @ X[b], Y[b]) for b in dirs)
    # restrict to (4,2_R) -> (4,2_L) block
    from fst_check2 import PL, PR
    PLb, PRb = np.kron(P4 @ PL, np.eye(Nf)), np.kron(P4 @ PR, np.eye(Nf))
    B = PLb @ Db @ PRb
    s = np.linalg.svd(B, compute_uv=False)
    return np.sort(s[s > 1e-9])[::-1]
print("singular values, one direction (b=3):", np.round(dirac_block_sv([3]), 4))
print("singular values, two directions (b=0,3):", np.round(dirac_block_sv([0, 3]), 4))
print("(one direction: each family-space singular value appears with multiplicity 4 = colour x {up,down}: m_u = m_d, m_nu = m_e and no CKM)")
