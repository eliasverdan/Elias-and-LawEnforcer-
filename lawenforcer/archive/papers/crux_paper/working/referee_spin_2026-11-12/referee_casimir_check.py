"""Referee check 2: the spin-one isotypic part of V under the little group, computed from the Casimir
(not stipulated as k (.) xi), and its position relative to the gauge plane N_k. numpy only."""
import sys
import numpy as np
from referee_spin_checks import ETA, E, vec, lin_op_matrix, gauge_dirs, rk, null

def frame(k, rng):
    """eta-orthonormal basis of the eta-complement of k (signs returned)."""
    kl = ETA @ k
    basis, signs = [], []
    while len(basis) < 3:
        v = rng.normal(size=4)
        v = v - (v @ kl) / (k @ kl) * k
        for b, s in zip(basis, signs):
            v = v - s * (v @ ETA @ b) * b
        n = v @ ETA @ v
        if abs(n) < 0.2:
            continue
        basis.append(v / np.sqrt(abs(n))); signs.append(np.sign(n))
    return basis, signs

def main():
    rng = np.random.default_rng(11)
    ok = True
    for kind in ("timelike", "spacelike"):
        for _ in range(4):
            while True:
                k = rng.normal(size=4); k2 = k @ ETA @ k
                if (k2 < -0.3) if kind == "timelike" else (k2 > 0.3):
                    break
            b, s = frame(k, rng)
            C = np.zeros((10, 10))
            for i in range(3):
                for j in range(i + 1, 3):
                    X = np.outer(b[i], ETA @ b[j]) - np.outer(b[j], ETA @ b[i])
                    assert np.allclose(X @ k, 0, atol=1e-9)
                    R = lin_op_matrix(lambda h: -(X.T @ h + h @ X))
                    C += s[i] * s[j] * R @ R
            w, v = np.linalg.eig(C)
            w = w.real
            levels = sorted(set(np.round(w, 6).tolist()))
            mult = {lv: int((np.abs(w - lv) < 1e-5).sum()) for lv in levels}
            N = gauge_dirs(k)
            V1 = null(C + 2 * np.eye(10), tol=1e-7)
            V2 = null(C + 6 * np.eye(10), tol=1e-7)
            V0 = null(C, tol=1e-7)
            spin1_in_N = rk(np.concatenate([N, V1], axis=1)) == 4
            spin2_meets_N = rk(V2) + 4 - rk(np.concatenate([N, V2], axis=1))
            scalars_in_N = rk(V0) + 4 - rk(np.concatenate([N, V0], axis=1))
            good = (mult == {-6.0: 5, -2.0: 3, 0.0: 2} and spin1_in_N and spin2_meets_N == 0 and scalars_in_N == 1)
            ok = ok and good
            print(("PASS " if good else "FAIL ") + str(dict(kind=kind, casimir_multiplicities=mult,
                  spin1_in_gauge_plane=spin1_in_N, dim_spin2_cap_N=spin2_meets_N, dim_scalars_cap_N=scalars_in_N)))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
