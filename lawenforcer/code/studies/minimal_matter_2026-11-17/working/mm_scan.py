"""Which internal quadratic spaces have spinors that are chiral, anomaly-free matter for their own compact group?
(17 Nov 2026.) PROTOTYPE, exploratory, not pre-registered.

For each signature (p, q), N = p + q <= NMAX, N even: the compact group is K = image of Spin(p) x Spin(q) in
Spin(p, q); matter = one half-spin module S+ of Spin(p, q), restricted to K, as left-handed Weyl fermions.
Tests (numerical, explicit gamma matrices):
  chiral        S+ is a complex representation of K: no K-invariant bilinear form on S+ at all;
  local         Tr_{S+}(X) = 0 and Tr_{S+}(X^3) = 0 for random X in Lie(K) (gravitational and cubic anomalies);
  global        Witten anomaly: for each simple factor of K of type sp(n) (so(3) = sp(1), so(5) = sp(2), and the
                two su(2) of so(4)), the Dynkin index of S+ in units of the fundamental's must be even.
Realisable: (p, q) = (6a + 3b + c, 4a + b), the signature of the polarisation space of a gravitons, b Maxwell
fields and c scalars with positive physical modes (free, massless, second order, irreducible; Test RV).
Run: py -3.11 mm_scan.py > mm_scan_output.txt
"""
import itertools
import numpy as np
rng = np.random.default_rng(20261119)
NMAX = 12

def gammas(p, q):
    """complex matrices G_1..G_N with G_i^2 = +1 for i <= p and -1 after, mutually anticommuting"""
    n = p + q; m = n // 2
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
    I2 = np.eye(2, dtype=complex)
    G = []
    for k in range(m):
        for a in (0, 1):
            mats = [s[2]] * k + [s[a]] + [I2] * (m - k - 1)
            M = mats[0]
            for x in mats[1:]:
                M = np.kron(M, x)
            G.append(M)
    G = G[:n]
    chi = np.eye(2 ** m, dtype=complex)
    for g in G:
        chi = chi @ g
    for i in range(p, n):
        G[i] = 1j * G[i]
    return G, chi

def analyse(p, q):
    n = p + q
    G, chi = gammas(p, q)
    # chirality operator: normalise to square +1
    c2 = (chi @ chi)[0, 0]
    chi = chi / np.sqrt(c2)
    w, U = np.linalg.eigh((chi + chi.conj().T) / 2) if np.allclose(chi, chi.conj().T) else np.linalg.eig(chi)
    P = U[:, np.isclose(w.real, 1)]
    P = np.linalg.qr(P)[0]
    d = P.shape[1]
    gens = []; blocks = []
    for (i, j) in itertools.combinations(range(n), 2):
        if (i < p) == (j < p):                       # compact generators: both in the positive or both in the negative block
            X = 0.5 * G[i] @ G[j]
            gens.append(P.conj().T @ X @ P); blocks.append((0 if i < p else 1, i, j))
    if not gens:
        return dict(dim=d, chiral=False, local=True, glob=True, note='no compact generator')
    # chiral: invariant symmetric bilinear M with X^T M + M X = 0
    rows = []
    # run 2: "chiral" = complex representation, i.e. NO invariant bilinear form at all (run 1 tested symmetric forms
    # only, which counted pseudoreal modules such as the (7,3) one as chiral)
    basis = []
    for a in range(d):
        for b in range(d):
            E = np.zeros((d, d), complex); E[a, b] = 1; basis.append(E)
    # three random elements of Lie(K) generate it (generically), so invariance under them is invariance under K
    Xs = [sum(c * g for c, g in zip(rng.normal(size=len(gens)), gens)) for _ in range(3)]
    Bst = np.array(basis)                                        # nb, d, d
    for X in Xs:
        R = np.einsum('ba,nbc->nac', X, Bst) + np.einsum('nab,bc->nac', Bst, X)   # X^T E + E X
        rows.append(R.reshape(len(basis), -1).T)
    A = np.vstack(rows)
    AtA = A.conj().T @ A
    ev = np.linalg.eigvalsh(AtA)
    nullity = int((ev < 1e-9 * max(1.0, ev.max())).sum())
    chiral = nullity == 0
    # local anomalies
    worst1 = worst3 = 0.0
    for _ in range(6):
        X = sum(c * g for c, g in zip(rng.normal(size=len(gens)), gens))
        worst1 = max(worst1, abs(np.trace(X))); worst3 = max(worst3, abs(np.trace(X @ X @ X)))
    local = worst1 < 1e-8 and worst3 < 1e-8
    # Witten anomalies for sp-type simple factors
    glob = True; gnote = []
    def index_parity(Xs_rep, fund_tr):
        t = np.trace(Xs_rep @ Xs_rep).real
        return int(round(t / fund_tr))
    for blk, size in ((0, p), (1, q)):
        idx = [k for k, b in enumerate(blocks) if b[0] == blk]
        loc = {(blocks[k][1], blocks[k][2]): gens[k] for k in idx}
        off = 0 if blk == 0 else p
        if size == 3:                                # so(3) = su(2): generator J = X_{12}; fundamental: Tr J^2 = -1/2
            J = loc[(off, off + 1)]
            ind = index_parity(J, -0.5)
            if ind % 2: glob = False
            gnote.append(f"so(3): index {ind}")
        if size == 4:                                # so(4) = su(2) + su(2): J_pm = (X_12 +- X_34)/2... normalised as su(2)
            for sgn in (1, -1):
                J = loc[(off, off + 1)] + sgn * loc[(off + 2, off + 3)]
                ind = index_parity(J, -1.0) if True else 0   # for a doublet of one factor, Tr (X12 + s X34)^2 = -1 * 2 / 2
                # doublet of the factor: X12 and X34 act as +-(i/2) each on the doublet, so J = i sigma_3, Tr J^2 = -2
                ind = int(round(np.trace(J @ J).real / -2.0))
                if ind % 2: glob = False
                gnote.append(f"su(2){'+' if sgn > 0 else '-'}: index {ind}")
        if size == 5:                                # so(5) = sp(2): fundamental 4 has Tr X_12^2 = -1
            J = loc[(off, off + 1)]
            ind = index_parity(J, -1.0)
            if ind % 2: glob = False
            gnote.append(f"sp(2): index {ind}")
    return dict(dim=d, chiral=chiral, local=local, glob=glob, note='; '.join(gnote))

def realisable(p, q):
    out = []
    for a in range(0, 3):
        for b in range(0, 6):
            c = p - 6 * a - 3 * b
            if c >= 0 and 4 * a + b == q:
                out.append((a, b, c))
    return out

print("signature  dim S+  chiral  local  global  PASS   realisable as (gravitons, Maxwell fields, scalars)   notes")
passed = []
for n in range(2, NMAX + 1, 2):
    for q in range(0, n + 1):
        p = n - q
        r = analyse(p, q)
        ok = r['chiral'] and r['local'] and r['glob']
        rz = realisable(p, q)
        if ok:
            passed.append((n, p, q, rz))
        if rz or ok:
            print(f"({p:2d},{q:2d})   {r['dim']:5d}   {str(r['chiral']):6s} {str(r['local']):6s} {str(r['glob']):6s}"
                  f"  {'PASS' if ok else '    '}   {str(rz) if rz else '-':40s} {r['note']}")
print("\nSignatures whose half-spin module is chiral and anomaly-free for its own compact group:")
for n, p, q, rz in passed:
    print(f"   N = {n:2d}: ({p},{q})   realisable: {rz if rz else 'no'}")
real_pass = [(n, p, q, rz) for (n, p, q, rz) in passed if rz]
if real_pass:
    nmin = min(x[0] for x in real_pass)
    print(f"\nSmallest rank among the realisable ones: {nmin}: " + ', '.join(f"({p},{q}) {rz}" for (n, p, q, rz) in real_pass if n == nmin))
