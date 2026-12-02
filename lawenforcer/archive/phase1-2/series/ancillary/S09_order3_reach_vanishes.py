#!/usr/bin/env python3
"""
Decisive test of the order-3 reach into the complement n.

The proposition claims: the image of A = grad(S), S = Ric - (1/4) g R, under the
natural projection into n lies entirely in the (1,1) summand of n, with a nonzero
3-dim compact shadow.

Any such projection is asserted in the proof (line ~1955) to be an
so(1,3)-EQUIVARIANT map. An equivariant map is nonzero only between isotypic
components that actually occur in BOTH source and target. Equivalently: the
quadratic Casimir spectra of source and target must overlap.

We compute, using the conventions of the accompanying paper and its
sym2_action / lambda2_action verbatim:
  - Casimir spectrum of n = so(6,4) - rho(so(1,3))            [target]
  - Casimir spectrum of A in V (x) Sym^2_0(V*)                 [source]
and check for overlap. Cas = j_L(j_L+1) + j_R(j_R+1)  (see the accompanying paper).
"""
import numpy as np
from collections import Counter

# ---------- Lorentz-algebra machinery ----------
def sym2_action(A):
    n = A.shape[0]
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    m = len(pairs)
    B = np.zeros((m, m), dtype=complex)
    idx = {p: k for k, p in enumerate(pairs)}
    for k, (i, j) in enumerate(pairs):
        for p in range(n):
            pa, pb = (p, j) if p <= j else (j, p)
            B[idx[(pa, pb)], k] += A[p, i]
            pa, pb = (i, p) if i <= p else (p, i)
            B[idx[(pa, pb)], k] += A[p, j]
    return B


def lambda2_action(A):
    n = A.shape[0]
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)
    B = np.zeros((m, m), dtype=complex)
    idx = {p: k for k, p in enumerate(pairs)}
    for k, (i, j) in enumerate(pairs):
        for p in range(n):
            if p != j:
                pa, pb = (p, j) if p < j else (j, p)
                sign = 1.0 if p < j else -1.0
                B[idx[(pa, pb)], k] += A[p, i] * sign
            if p != i:
                pa, pb = (i, p) if i < p else (p, i)
                sign = 1.0 if i < p else -1.0
                B[idx[(pa, pb)], k] += A[p, j] * sign
    return B


def sl2_gens():
    J3 = np.array([[0.5, 0], [0, -0.5]], dtype=complex)
    Jp = np.array([[0, 1], [0, 0]], dtype=complex)
    Jm = np.array([[0, 0], [1, 0]], dtype=complex)
    return J3, Jp, Jm


def vector_gens():
    """so(1,3) acting on V = C^4 = (1/2,1/2)."""
    J3, Jp, Jm = sl2_gens()
    I = np.eye(2, dtype=complex)
    return dict(
        L3=np.kron(J3, I), Lp=np.kron(Jp, I), Lm=np.kron(Jm, I),
        R3=np.kron(I, J3), Rp=np.kron(I, Jp), Rm=np.kron(I, Jm),
    )


def casimir(g):
    """Cas = CasL + CasR with CasX = X3^2 + (1/2)(Xp Xm + Xm Xp)."""
    CasL = g["L3"] @ g["L3"] + 0.5 * (g["Lp"] @ g["Lm"] + g["Lm"] @ g["Lp"])
    CasR = g["R3"] @ g["R3"] + 0.5 * (g["Rp"] @ g["Rm"] + g["Rm"] @ g["Rp"])
    return (CasL + CasR)


def spectrum(C, label):
    ev = np.linalg.eigvals(C)
    ev = np.round(ev.real, 6)
    cnt = Counter(ev)
    out = sorted(cnt.items())
    print(f"  {label}: dim {C.shape[0]}")
    for val, mult in out:
        print(f"      Cas = {val:>6.2f}   multiplicity {mult:>3}")
    return set(v for v, _ in out)


def lift(gens, action):
    return {k: action(v) for k, v in gens.items()}


def tensor(gA, gB, dimA, dimB):
    """Coproduct: J = J_A (x) I + I (x) J_B."""
    IA, IB = np.eye(dimA, dtype=complex), np.eye(dimB, dtype=complex)
    return {k: np.kron(gA[k], IB) + np.kron(IA, gB[k]) for k in gA}


def project_onto_eigenspace(C, gens, target, dim):
    """Return generators restricted to the Cas=target eigenspace."""
    w, V = np.linalg.eig(C)
    sel = np.abs(w.real - target) < 1e-8
    B = V[:, sel]
    # orthonormalise
    Q, _ = np.linalg.qr(B)
    assert Q.shape[1] == dim, f"expected dim {dim}, got {Q.shape[1]}"
    return {k: Q.conj().T @ v @ Q for k, v in gens.items()}, Q


print("=" * 74)
print("TARGET SIDE:  n = so(6,4) - rho(so(1,3))")
print("=" * 74)
gV = vector_gens()
gS = lift(gV, sym2_action)          # Sym^2(V*), dim 10
gLam = lift(gS, lambda2_action)     # Lambda^2(Sym^2) = so(6,4), dim 45
C45 = casimir(gLam)
spec45 = spectrum(C45, "so(6,4) adjoint under rho(so(1,3))")
print("  (rho(so(1,3)) itself = the Cas=2 piece, dim 6: (1,0)+(0,1))")
n_spec = {v for v in spec45 if abs(v - 2.0) > 1e-6}
print(f"\n  => Casimir values occurring in n: {sorted(n_spec)}")
print("     matching the paper's (2,1)+(1,2)+(1,1) with Cas = 8, 8, 4 ")

print()
print("=" * 74)
print("SOURCE SIDE:  A = grad(S) in V (x) Sym^2_0(V*)")
print("=" * 74)
C10 = casimir(gS)
spectrum(C10, "Sym^2(V*)")
# Sym^2_0 = the Cas=4 (=(1,1)) eigenspace of Sym^2, dim 9
gS0, _ = project_onto_eigenspace(C10, gS, 4.0, 9)
print("  Sym^2_0(V*) = Cas=4 eigenspace of Sym^2, dim 9  [= (1,1)]")
gA = tensor(gV, gS0, 4, 9)          # V (x) Sym^2_0, dim 36
CA = casimir(gA)
spec_A = spectrum(CA, "A in V (x) Sym^2_0")
print("     matching (3/2,3/2)+(3/2,1/2)+(1/2,3/2)+(1/2,1/2)")
print("     with Cas = 7.5, 4.5, 4.5, 1.5 and dims 16, 8, 8, 4")

print()
print("=" * 74)
print("VERDICT")
print("=" * 74)
overlap = {v for v in spec_A if any(abs(v - t) < 1e-6 for t in n_spec)}
print(f"  Casimir spectrum of source A : {sorted(spec_A)}")
print(f"  Casimir spectrum of target n : {sorted(n_spec)}")
print(f"  Overlap                      : {sorted(overlap) if overlap else '{} (EMPTY)'}")
print()
if not overlap:
    print("  The Casimir spectra are DISJOINT. By Schur's lemma, every")
    print("  so(1,3)-equivariant map  A -> n  is ZERO. In particular the")
    print("  'projection onto (1,1)' asserted in the proof of")
    print("  the projection onto (1,1) is the zero map, and the order-3 reach")
    print("  into n vanishes identically -- not merely into (2,1)+(1,2)")
    print("  but into the (1,1) summand as well.")
else:
    print("  Overlap found; the claim survives this test.")

# multiplicity of (1,1) (Cas=4) inside A, stated explicitly
mult_11_in_A = int(np.sum(np.abs(np.linalg.eigvals(CA).real - 4.0) < 1e-8))
print()
print(f"  Multiplicity of the (1,1) isotype (Cas=4) inside A: {mult_11_in_A}")
print("  (The proof's target. Zero => no nonzero equivariant map onto (1,1).)")
