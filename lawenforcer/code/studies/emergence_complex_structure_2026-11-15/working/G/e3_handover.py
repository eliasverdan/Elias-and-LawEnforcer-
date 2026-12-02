# e3_handover.py - Agent G, Scoping EMJ, question E3 (15 Nov 2026).
# In a soldered reading (fibre tangent V identified with the internal 10), spatial rotations SO(3)_u act on the
# Majorana block through the spin lift. Checks: (1) the R-block C^8 of the 16 is spin 2 + spin 1 under SO(3)_u (no
# invariant line, so no rotation-invariant rank-one Majorana vacuum); (2) the SO(3)_u-invariant part of Sym^2(C^8)
# and its rank (what any rotation-invariant geometric composite, e.g. the 126 image of a Lorentz-invariant 5-form,
# can carry in the Majorana block); (3) the U(1)_n weights of D5-type pure spinors under rotations about n.
from collections import Counter
import numpy as np
from g_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=150)


def hdr(t):
    print("\n" + "=" * 110 + "\n" + t + "\n" + "=" * 110)


S_rot = [spin_lift(rho(X)) for X in ROT]
wch, Vch = np.linalg.eigh(CHI)
for chir in (+1, -1):
    P16 = Vch[:, np.abs(wch - chir) < 1e-6]
    c4 = P16.conj().T @ C4 @ P16
    w4, V4 = np.linalg.eigh((c4 + c4.conj().T) / 2)
    for blk in (+1, -1):
        PB = P16 @ V4[:, np.abs(w4 - blk) < 1e-6]          # an 8-dim PS block (C^4 x C^2)
        Sb = [PB.conj().T @ S @ PB for S in S_rot]
        Cas = -sum(S @ S for S in Sb)
        spins = Counter(np.round((-1 + np.sqrt(1 + 4 * np.linalg.eigvalsh((Cas + Cas.conj().T) / 2))) / 2, 4))
        # SO(3)_u-invariants in Sym^2(C^8): H -> S H + H S^T
        basis = []
        for a in range(8):
            for b in range(a, 8):
                E = np.zeros((8, 8), complex); E[a, b] = 1; E[b, a] = 1; basis.append(E)
        M = np.array([np.concatenate([(S @ E + E @ S.T).flatten() for S in Sb]) for E in basis]).T
        ns = nullspace(M)
        invs = [sum(c * E for c, E in zip(ns[:, k], basis)) for k in range(ns.shape[1])]
        ranks = [int(np.sum(np.linalg.svd(H, compute_uv=False) > 1e-8)) for H in invs]
        hdr(f"16 chirality {chir:+d}, PS block <C4> = {blk:+d}")
        print("SO(3)_u spin content of the 8-dim block (spin: multiplicity of states):", dict(spins))
        print("dim of SO(3)_u-invariants in Sym^2(C^8):", len(invs), "; ranks of a basis:", ranks)
        if len(invs) >= 1:
            # generic invariant combination: rank and singular values
            Hg = sum(np.exp(1j * k) * (k + 1) * H for k, H in enumerate(invs))
            print("   generic invariant: rank", int(np.sum(np.linalg.svd(Hg, compute_uv=False) > 1e-8)),
                  "; singular values", np.round(np.linalg.svd(Hg, compute_uv=False), 4))
            # minimum rank over the invariant space: rank-one would need an invariant line (none: no spin 0)
print("\n[A] a rank-one H = v v^T fixed (up to phase) by SO(3)_u needs a line in C^8 fixed up to phase; SO(3) has no")
print("    nontrivial characters, so the line would be invariant, i.e. a spin-0 state. With C^8 = spin 2 + spin 1 there is none.")

# ---- which PS pieces carry the SO(3)_u-invariants: (10,1,3) vs (6,1,1), and their ranks ----
hdr("SO(3)_u-invariant Majorana elements: PS piece and rank (16 chirality -1, block <C4> = -1, J_std's block)")
P16 = Vch[:, np.abs(wch + 1) < 1e-6]
c4 = P16.conj().T @ C4 @ P16; w4, V4 = np.linalg.eigh((c4 + c4.conj().T) / 2)
PB = P16 @ V4[:, np.abs(w4 + 1) < 1e-6]
Sb = [PB.conj().T @ S @ PB for S in S_rot]
# so(V-) generators (b-basis indices 6..9) lifted to the block; their Casimir on Sym^2 separates (10,3) from (6,1)
SOm = []
for a in range(6, 10):
    for b in range(a + 1, 10):
        A = np.zeros((10, 10)); A[a, b] = 1; A[b, a] = -1
        SOm.append(PB.conj().T @ spin_lift(BMAT @ (A @ ETA10) @ BINV) @ PB)
basis = []
for a in range(8):
    for b in range(a, 8):
        E = np.zeros((8, 8), complex); E[a, b] = 1; E[b, a] = 1; basis.append(E / np.linalg.norm(E))
Bm = np.array([E.flatten() for E in basis]).T
def opS(S):
    return np.array([Bm.conj().T @ (S @ E + E @ S.T).flatten() for E in basis]).T
CasR = -sum(opS(S) @ opS(S) for S in SOm)
M = np.vstack([opS(S) for S in Sb])
ns = nullspace(M)                                    # SO(3)_u-invariants (coefficients in the Sym^2 basis)
Cr = ns.conj().T @ CasR @ ns
w_, U_ = np.linalg.eigh((Cr + Cr.conj().T) / 2)
for k in range(len(w_)):
    H = sum(c * E for c, E in zip(ns @ U_[:, k], basis))
    sv = np.linalg.svd(H, compute_uv=False)
    print(f"invariant {k}: so(4)_- Casimir on Sym^2 = {w_[k]:.4f} ({'(10,1,3): SU(2)_R triplet' if w_[k] > 1e-6 else '(6,1,1): SU(2)_R singlet'});"
          f" rank {int(np.sum(sv > 1e-8))}; singular values {np.round(sv / sv[0], 4)}")
