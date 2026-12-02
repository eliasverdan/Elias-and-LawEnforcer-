"""Finite spectral triple check for the (6,4) metric-bundle fibre.

Part 1: Clifford algebras, chirality, real structure, KO-dimension for several
signatures.  Part 2: the (6,4) case with the Cartan polarisation built in as a
graded tensor product S(V+) x S(V-), the finite algebra, order-zero, Casimirs.
"""
import itertools, sys
import numpy as np

np.set_printoptions(precision=4, suppress=True, linewidth=140)
TOL = 1e-9
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def hermitian_gammas(n):
    """2k Hermitian anticommuting gammas on C^(2^k), n = 2k."""
    k = n // 2
    gs = []
    for j in range(k):
        pre = [s3] * j
        post = [I2] * (k - j - 1)
        gs.append(kr(*(pre + [s1] + post)))
        gs.append(kr(*(pre + [s2] + post)))
    return gs


def clifford(p, q):
    """Gammas for Cl(p,q): first p square to +1 (Hermitian), last q to -1."""
    gs = hermitian_gammas(p + q)
    return [g if a < p else 1j * g for a, g in enumerate(gs)]


def close(a, b, tol=TOL):
    return np.max(np.abs(a - b)) < tol


def check_clifford(G, p, q):
    eta = [1] * p + [-1] * q
    for a in range(len(G)):
        for b in range(len(G)):
            ac = G[a] @ G[b] + G[b] @ G[a]
            want = 2 * eta[a] * np.eye(G[a].shape[0]) if a == b else 0 * ac
            if not close(ac, want):
                return False
    return True


def chirality(G):
    """Return gamma = c * prod(G) with c in {1, i} such that gamma^2 = 1."""
    prod = np.eye(G[0].shape[0], dtype=complex)
    for g in G:
        prod = prod @ g
    sq = prod @ prod
    if close(sq, np.eye(len(sq))):
        return prod, 1
    if close(sq, -np.eye(len(sq))):
        return 1j * prod, 1j
    raise ValueError("volume element squares to neither +1 nor -1")


def real_structures(G):
    """All C = product of a subset of gammas with C conj(G_a) C^-1 = eta G_a.
    Returns dict eta -> (subset, C).  J psi := C conj(psi)."""
    n = len(G)
    dim = G[0].shape[0]
    found = {}
    for eta in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Cinv = np.linalg.inv(C)
                ok = all(close(C @ np.conj(G[a]) @ Cinv, eta * G[a]) for a in range(n))
                if ok:
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


def ko_survey(p, q):
    G = clifford(p, q)
    assert check_clifford(G, p, q)
    gam, c = chirality(G)
    rs = real_structures(G)
    out = {}
    for eta, (T, C) in rs.items():
        J2 = C @ np.conj(C)
        eps = +1 if close(J2, np.eye(len(J2))) else (-1 if close(J2, -np.eye(len(J2))) else None)
        JgJ = C @ np.conj(gam) @ np.linalg.inv(C)
        epp = +1 if close(JgJ, gam) else (-1 if close(JgJ, -gam) else None)
        out[eta] = dict(subset=T, eps=eps, epp=epp, c=c)
    return out


def ko_dim(eps, epp):
    table = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
    return table.get((eps, epp))


if __name__ == "__main__":
    print("=== PART 1: KO survey over signatures (convention: v^2 = +G(v,v)) ===")
    for (p, q) in [(6, 4), (7, 3), (4, 6), (3, 7), (10, 0), (0, 10), (2, 8)]:
        res = ko_survey(p, q)
        line = f"Cl({p},{q}): p-q mod 8 = {(p-q) % 8}; chirality prefactor c={res[max(res)]['c']}; "
        for eta in (+1, -1):
            if eta in res:
                r = res[eta]
                line += f" [eta={eta:+d}: J^2={r['eps']:+d}, Jg=({r['epp']:+d})gJ -> KO-dim {ko_dim(r['eps'], r['epp'])}]"
            else:
                line += f" [eta={eta:+d}: none]"
        print(line)
