"""Referee check for POC A1/B4: the four flat sectors' extra elements (DISPOSITIONS_BOR S1, referee_bor SHOULD-1).
For g in {1, z, D2, zD} in SU(4) x SU(2)_L x SU(2)_R:
  (a) each component has det 1 and is exp of a traceless anti-Hermitian matrix (so g lies on a one-parameter
      subgroup of the connected group, hence in the identity component of G_PS);
  (b) the twisted cocycle condition g * P(g) = 1 in G_PS = (SU4 x SU2 x SU2)/<(-1,-1,-1)>, with P swapping L and R;
  (c) the induced twists on V_6 = Lambda^2 C^4 and V_4 = (2,2), to compare with REPORT_BOR s.1.2 / referee_bor l.70.
Since g is a constant gauge transformation, invariance of a gauge-invariant action under P.g is equivalent to
invariance under P (the conclusion POC A1 draws); this script checks only the group-theory inputs.
"""
import itertools
import numpy as np
from scipy.linalg import logm, expm

I4, I2 = np.eye(4, dtype=complex), np.eye(2, dtype=complex)
elems = {
    "P   (g=1)": (I4, I2, I2),
    "P.z  z=(i1_4,1,-1_R)": (1j * I4, I2, -I2),
    "P.D2 k4=diag(-1,-1,1,1)": (np.diag([-1, -1, 1, 1]).astype(complex), I2, I2),
    "P.zD (diag(i,i,-i,-i),1,-1)": (np.diag([1j, 1j, -1j, -1j]), I2, -I2),
}

def in_center_identity(t):
    a, l, r = t
    ok1 = np.allclose(a, I4) and np.allclose(l, I2) and np.allclose(r, I2)
    ok2 = np.allclose(a, -I4) and np.allclose(l, -I2) and np.allclose(r, -I2)
    return ok1 or ok2

def wedge2(A):
    idx = list(itertools.combinations(range(4), 2))
    M = np.zeros((6, 6), dtype=complex)
    for a, (i, j) in enumerate(idx):
        for b, (k, l) in enumerate(idx):
            M[a, b] = A[i, k] * A[j, l] - A[i, l] * A[j, k]
    return M

def v4_action(BL, BR):
    # (2,2) realised as 2x2 complex matrices M -> BL M BR^dagger; real form spanned by quaternion basis
    basis = [np.eye(2), 1j * np.array([[0, 1], [1, 0]]), 1j * np.array([[0, -1j], [1j, 0]]), 1j * np.array([[1, 0], [0, -1]])]
    basis = [np.asarray(b, dtype=complex) for b in basis]
    R = np.zeros((4, 4))
    for b, Bb in enumerate(basis):
        img = BL @ Bb @ BR.conj().T
        for a, Ba in enumerate(basis):
            R[a, b] = np.real(np.trace(Ba.conj().T @ img)) / 2
    return R

allok = True
for name, (A, L, Rr) in elems.items():
    dets = [np.linalg.det(A), np.linalg.det(L), np.linalg.det(Rr)]
    lie_ok = True
    for M in (A, L, Rr):
        X = logm(M) if not np.allclose(M, np.eye(len(M))) else np.zeros_like(M)
        # choose branch: for diagonal unitary use angles
        if np.allclose(M, np.diag(np.diag(M))):
            ang = np.angle(np.diag(M))
            # fix trace: shift one angle by 2pi multiples if needed so sum = 0
            s = np.sum(ang)
            k = int(np.round(s / (2 * np.pi)))
            ang[-1] -= 2 * np.pi * k
            X = np.diag(1j * ang)
        lie_ok &= np.allclose(X, -X.conj().T) and abs(np.trace(X)) < 1e-9 and np.allclose(expm(X), M)
    cocycle = (A @ A, L @ Rr, Rr @ L)  # g * P(g) with P(A,L,R) = (A,R,L)
    w6 = np.linalg.eigvals(wedge2(A))
    n6 = int(np.sum(np.isclose(w6, -1)))
    v4 = v4_action(L, Rr)
    Pv4 = np.diag([1, -1, -1, -1])  # P on V_4 (REPORT_BOR s.1.1)
    hol4 = Pv4 @ v4
    n4 = int(np.sum(np.isclose(np.linalg.eigvals(hol4), -1)))
    ok = np.allclose(dets, 1) and lie_ok and in_center_identity(cocycle)
    allok &= ok
    print(f"{name:32s} dets={np.round(dets,12)} expOfLieAlg={lie_ok} g.P(g)=1 in G_PS={in_center_identity(cocycle)} "
          f"V6: {n6}L+{6-n6}  V4 (holonomy P.g): {n4}L+{4-n4}  {'PASS' if ok else 'FAIL'}")
# negative control: an element outside SU(4) (det -1) must fail
bad = np.diag([-1, 1, 1, 1]).astype(complex)
print("control det(diag(-1,1,1,1)) =", np.linalg.det(bad).real, "(not in SU(4): expected -1)")
print("ALL PASS" if allok else "SOME FAIL")
