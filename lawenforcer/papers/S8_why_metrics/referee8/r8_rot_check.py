# r8_rot_check.py  (referee 8 of S8, 20 Nov 2026; own code, abstract su(2) representations, no Clifford algebra)
#
# Checks the sentence of S8 Remark scope:rem:vacuum built on Proposition scope:prop:vertical(iv), independently of the
# record's vac_rot_check.py (which used explicit Cl(10) matrices on the fibre).
#
# EXPECTED (written before the first run):
#  R1  Under the observer's rotations V_+ = Sym^2_0 W + R is spin 2 + spin 0.  Among the 4-dimensional representations
#      of su(2), only spin 3/2 has Lambda^2 = spin 2 + spin 0 (the 6 of SU(4) is Lambda^2 of the 4).  So the 4 of SU(4)
#      restricts to spin 3/2; V_- = W + R gives spin 1/2 on each of 2_L, 2_R.  Hence (4,2,1) and (4bar,1,2) are each
#      3/2 x 1/2 = 2 + 1, and the half-spin module is two copies of (spin 2 + spin 1), with no invariant vector.
#  R2  The rotation-invariant symmetric tensors in Sym^2(3/2 x 1/2) (rotation-invariant Majorana masses on one
#      Pati-Salam block) form a space of complex dimension 2; generic rank 8; special ranks 5 and 3; never rank 1.
#  R3  So a rotation-invariant Majorana mass of rank 3, 5 or 8 exists: "a vacuum supplied ... through an observer
#      breaks the rotations" is true for a PURE (rank-one) vacuum only.
#
# Run: py -3.11 r8_rot_check.py > r8_rot_check_out.txt

import itertools
import numpy as np
import scipy.linalg as sla

np.set_printoptions(precision=5, suppress=True, linewidth=140)


def spin(j):
    d = int(round(2 * j + 1))
    m = np.array([j - k for k in range(d)])
    Jz = np.diag(m).astype(complex)
    Jp = np.zeros((d, d), dtype=complex)
    for k in range(1, d):
        Jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    Jm = Jp.conj().T
    Jx = (Jp + Jm) / 2
    Jy = (Jp - Jm) / (2j)
    return [Jx, Jy, Jz]


def direct_sum(reps):
    out = []
    for k in range(3):
        out.append(sla.block_diag(*[r[k] for r in reps]))
    return out


def tensor(r1, r2):
    d1, d2 = r1[0].shape[0], r2[0].shape[0]
    return [np.kron(r1[k], np.eye(d2)) + np.kron(np.eye(d1), r2[k]) for k in range(3)]


def casimir_spins(rep):
    C = sum(J @ J for J in rep)
    ev = np.sort(np.linalg.eigvalsh((C + C.conj().T) / 2))
    js = [round((-1 + np.sqrt(1 + 4 * e)) / 2, 6) for e in ev]
    vals, cnts = np.unique(js, return_counts=True)
    # multiplicity of spin j = count / (2j+1)
    return {float(v): int(round(c / (2 * v + 1))) for v, c in zip(vals, cnts)}


def wedge2(rep):
    d = rep[0].shape[0]
    pairs = list(itertools.combinations(range(d), 2))
    P = np.zeros((d * d, len(pairs)), dtype=complex)
    for n, (a, b) in enumerate(pairs):
        P[a * d + b, n] = 1 / np.sqrt(2)
        P[b * d + a, n] = -1 / np.sqrt(2)
    T = tensor(rep, rep)
    return [P.conj().T @ X @ P for X in T]


print("R1  Lambda^2 of every 4-dimensional representation of su(2)")
four_dim = {"3/2": [spin(1.5)], "1+0": [spin(1), spin(0)], "1/2+1/2": [spin(0.5), spin(0.5)],
            "1/2+0+0": [spin(0.5), spin(0), spin(0)], "0+0+0+0": [spin(0)] * 4}
R1 = True
for name, parts in four_dim.items():
    rep = direct_sum(parts)
    w = casimir_spins(wedge2(rep))
    ok = (w == {0.0: 1, 2.0: 1})
    print(f"    {name:8s}: Lambda^2 = {w}  {'<- spin 2 + spin 0' if ok else ''}")
    R1 = R1 and (ok == (name == "3/2"))
block = tensor(spin(1.5), spin(0.5))
half = direct_sum([block, block])
print("    (4,1,2) -> 3/2 x 1/2 =", casimir_spins(block))
print("    half-spin module (two blocks) =", casimir_spins(half))
inv_vec = np.linalg.svd(np.vstack(half), compute_uv=False)
print("    invariant vectors in the half-spin module:", int(np.sum(inv_vec < 1e-10)))
R1 = R1 and casimir_spins(block) == {1.0: 1, 2.0: 1} and int(np.sum(inv_vec < 1e-10)) == 0
print("    R1 holds:", R1)


def sym2_invariants(rep):
    d = rep[0].shape[0]
    basisH = []
    for i in range(d):
        for j in range(i, d):
            H = np.zeros((d, d), dtype=complex)
            H[i, j] = H[j, i] = 1
            basisH.append(H)
    A = np.vstack([np.array([(X @ H + H @ X.T).reshape(-1) for H in basisH]).T for X in rep])
    u, s, vh = np.linalg.svd(A)
    null = vh[np.sum(s > 1e-9):].conj()
    return [sum(c * H for c, H in zip(v, basisH)) for v in null]


print("\nR2  rotation-invariant symmetric tensors in Sym^2 of one block (3/2 x 1/2)")
inv = sym2_invariants(block)
print("    dimension:", len(inv))
R2 = len(inv) == 2
if R2:
    H1, H2 = inv
    tv = sla.eigvals(H1, -H2)
    pts = []
    for t in tv:
        if np.isfinite(t) and all(abs(t - p) > 1e-6 * max(1, abs(p)) for p in pts):
            pts.append(t)

    def rk(M):
        s = np.linalg.svd(M, compute_uv=False)
        return int(np.sum(s > 1e-8 * s[0]))

    ranks = sorted({rk(H1 + t * H2) for t in pts} | {rk(H2)})
    gen = sorted({rk(H1 + complex(a, b) * H2) for a, b in np.random.default_rng(3).normal(size=(6, 2))})
    print("    ranks at the degenerate points of the pencil:", ranks, "; generic ranks:", gen)
    R2 = R2 and gen == [8] and set(ranks) <= {3, 5, 8} and 3 in ranks and 5 in ranks and 1 not in ranks
print("    R2 holds:", R2)
print("\nR3  a rotation-invariant Majorana mass of rank 3, 5 or 8 exists (only rank one is excluded):", R2)
print("\nSUMMARY: R1", R1, "| R2", R2)
