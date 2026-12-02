"""Referee CF2: common tools (own code; nothing imported from the notes under review).
Matrix Lie algebras as lists of anti-Hermitian matrices; real inner product <X,Y> = Re tr(X^dagger Y)."""
import numpy as np

def flat(X):
    return np.concatenate([X.real.ravel(), X.imag.ravel()])

def unflat(v, n):
    return (v[:n * n] + 1j * v[n * n:]).reshape(n, n)

def onb(mats, tol=1e-9):
    """orthonormal basis (list of matrices) of the real span"""
    n = mats[0].shape[0]
    A = np.array([flat(X) for X in mats]).T
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    r = int((s > tol * s[0]).sum())
    return [unflat(U[:, a], n) for a in range(r)]

def ad_matrix(X, E, Ef):
    """matrix of ad X in the orthonormal basis E (array m,n,n); Ef = flattened basis (m,2n^2)"""
    C = X @ E - E @ X
    Cf = np.concatenate([C.real.reshape(len(E), -1), C.imag.reshape(len(E), -1)], axis=1)
    return Ef @ Cf.T

def prep(mats):
    B = onb(mats)
    E = np.array(B)
    Ef = np.array([flat(X) for X in B])
    return E, Ef

def nullspace(A, tol=1e-8):
    if A.shape[0] >= A.shape[1]:
        w, V = np.linalg.eigh(A.T @ A)      # tall system: null space from the normal matrix
        return V[:, w < 1e-11 * max(1.0, w[-1])]
    U, s, Vt = np.linalg.svd(A)
    r = int((s > tol * max(1.0, s[0])).sum())
    return Vt[r:].T

def so_basis(n):
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            M = np.zeros((n, n), dtype=complex); M[a, b] = 1; M[b, a] = -1
            out.append(M)
    return out

def su_basis(n):
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            M = np.zeros((n, n), dtype=complex); M[a, b] = 1; M[b, a] = -1; out.append(M)
            M = np.zeros((n, n), dtype=complex); M[a, b] = 1j; M[b, a] = 1j; out.append(M)
    for a in range(n - 1):
        M = np.zeros((n, n), dtype=complex); M[a, a] = 1j; M[a + 1, a + 1] = -1j; out.append(M)
    return out

def spin_mats(d):
    """anti-Hermitian t_i with [t_i,t_j] = eps_ijk t_k, dimension d (spin (d-1)/2)"""
    j = (d - 1) / 2.0
    m = np.array([j - k for k in range(d)])
    Jz = np.diag(m).astype(complex)
    Jp = np.zeros((d, d), dtype=complex)
    for k in range(1, d):
        Jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    Jx = (Jp + Jp.conj().T) / 2; Jy = (Jp - Jp.conj().T) / 2j
    return [-1j * Jx, -1j * Jy, -1j * Jz]

def so3_real():
    """real antisymmetric spin-1 generators"""
    t = []
    for (a, b) in [(1, 2), (2, 0), (0, 1)]:
        M = np.zeros((3, 3), dtype=complex); M[a, b] = -1; M[b, a] = 1
        t.append(M)
    return t

def group_eigs(w, tol=1e-6):
    idx = np.argsort(w); groups = []; cur = [idx[0]]
    for i in idx[1:]:
        if abs(w[i] - w[cur[-1]]) < tol: cur.append(i)
        else: groups.append(cur); cur = [i]
    groups.append(cur)
    return groups

def analyse(mats, T, rng, label, P):
    """g = real span of mats; T = three su(2) generators in g. Prints centraliser, its ideals, content of g."""
    E, Ef = prep(mats)
    m = len(E)
    adT = [ad_matrix(t, E, Ef) for t in T]
    # check T in g and su(2) relations
    res = max(np.abs(T[a] @ T[b] - T[b] @ T[a] - T[c]).max() for (a, b, c) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)])
    ing = max(np.linalg.norm(flat(t) - Ef.T @ (Ef @ flat(t))) for t in T)
    Cg = -sum(a @ a for a in adT)
    H = nullspace(np.vstack(adT))                      # coordinates of the centraliser
    dh = H.shape[1]
    Hm = [np.tensordot(H[:, a], E, axes=(0, 0)) for a in range(dh)]
    adH = [ad_matrix(x, E, Ef) for x in Hm]
    adHh = [H.T @ a @ H for a in adH]                  # ad restricted to h
    # centre
    Z = nullspace(np.vstack(adHh)) if dh else np.zeros((0, 0))
    dz = Z.shape[1] if dh else 0
    # ideals: symmetric commutant of ad(h) on h
    ideals = []
    if dh:
        unknown = dh * dh
        rows = []
        for a in adHh:
            rows.append(np.kron(a, np.eye(dh)) - np.kron(np.eye(dh), a.T))
        rows.append(np.eye(unknown) - np.eye(unknown)[[i * dh + j for j in range(dh) for i in range(dh)]])  # M = M^T
        N = nullspace(np.vstack(rows), tol=1e-9)
        Mr = (N @ rng.normal(size=N.shape[1])).reshape(dh, dh)
        Mr = (Mr + Mr.T) / 2
        w, V = np.linalg.eigh(Mr)
        for gI in group_eigs(w):
            ideals.append(V[:, gI])
    idims = sorted(v.shape[1] for v in ideals)
    P(f"{label}: dim g = {m} ; su(2) relations {res:.1e} ; T in g {ing:.1e} ; centraliser dim {dh} ; centre dim {dz} ; "
      f"ad-invariant pieces of h (dims) {idims} [commutant dim {N.shape[1] if dh else 0}]")
    # Casimirs of each ideal on g
    Cs = []
    for v in ideals:
        C = np.zeros((m, m))
        for a in range(v.shape[1]):
            x = sum(v[b, a] * adH[b] for b in range(dh))
            C -= x @ x
        Cs.append(C)
    R = rng.normal() * Cg + sum(rng.normal() * C for C in Cs)
    R = (R + R.T) / 2
    w, V = np.linalg.eigh(R)
    rows = []
    for gI in group_eigs(w, 1e-6):
        v = V[:, gI]
        cj = np.trace(v.T @ Cg @ v) / len(gI)
        J = (-1 + np.sqrt(1 + 4 * max(cj, 0))) / 2
        cs = [np.trace(v.T @ C @ v) / len(gI) for C in Cs]
        rows.append((round(J, 4), len(gI), cs))
    rows.sort(key=lambda r: (r[0], r[1]))
    for J, d, cs in rows:
        mult = d / (2 * J + 1)
        charged = [(ideals[k].shape[1], round(c, 3)) for k, c in enumerate(cs) if abs(c) > 1e-6]
        P(f"     J = {J:<4} total dim {d:<4} = (2J+1) x {mult:.3f} ; nonzero Casimirs (ideal dim, value): {charged}")
    return idims, rows

def close_algebra(seeds, rng, batch=60, tol=1e-7, maxdim=None):
    """real Lie algebra generated by the seeds (random-commutator closure). Returns orthonormal flattened basis."""
    n = seeds[0].shape[0]
    B = np.array([flat(X) for X in onb(seeds)])        # rows orthonormal
    stall = 0
    while stall < 3:
        k = B.shape[0]
        c1 = rng.normal(size=(batch, k)) @ B
        c2 = rng.normal(size=(batch, k)) @ B
        new = []
        for a in range(batch):
            X = unflat(c1[a], n); Y = unflat(c2[a], n)
            Z = X @ Y - Y @ X
            nz = np.linalg.norm(Z)
            if nz > 1e-12: new.append(flat(Z) / nz)
        if not new:
            stall += 1; continue
        Nw = np.array(new)
        Nw = Nw - (Nw @ B.T) @ B
        U, s, Vt = np.linalg.svd(Nw, full_matrices=False)
        r = int((s > tol).sum())
        if r == 0:
            stall += 1
        else:
            stall = 0
            B = np.vstack([B, Vt[:r]])
            # re-orthonormalise
            Q, _ = np.linalg.qr(B.T); B = Q.T
        if maxdim and B.shape[0] >= maxdim: break
    return B
