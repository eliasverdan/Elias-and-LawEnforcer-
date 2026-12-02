"""Referee check r1 (creative pass row 6, and the thermal remark of section 2(a)).

Independent construction, written for this referee read (9 Nov 2026).

(A) Comass of the Majorana condensate's 5-form.
    C^8 = (4,1,2) inside the 16 of Spin(10); H in Sym^2(C^8) maps to Sym^2(16) = 10 + 126.
    omega(H)_A = tr(M_A H16), M_A = (C Gamma_A)|_16 for |A| = 5 (the 126 part), v(H)_a for |A| = 1 (the 10 part).
    Comass = max over unit complex simple 5-vectors of |omega(u1,...,u5)| (alternating power iteration, many starts).
    Questions: comass <= |omega| with equality iff decomposable (D5)?  Is comass a function of the PS moment map?
(B) Second-moment data N_ab = Re<X_a.H, X_b.H> (vector mass matrix up to g^2) at D5, E, S8 and the sextets:
    tr N, tr N^2 (to calibrate against the record: tr N 6.5/5.5/6.5/2.5, tr N^2 8.25/3.75/4.25/0.75/1.25 for
    D5/E/S8/sext_hw/sext_Pf in the AS-audit normalisation) and tr N^{3/2} (the sign of the bosonic thermal cubic
    -T/(12 pi) sum m_V^3).
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261109)
np.set_printoptions(precision=6, suppress=True, linewidth=150)

# ---------------------------------------------------------------- Clifford algebra Cl(10), Jordan-Wigner
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


G = []
for k in range(5):
    G.append(kron_list([s3] * k + [s1] + [s0] * (4 - k)))
    G.append(kron_list([s3] * k + [s2] + [s0] * (4 - k)))
G = [g for g in G]
n = 10
for a in range(n):
    for b in range(n):
        ac = G[a] @ G[b] + G[b] @ G[a]
        assert np.allclose(ac, 2 * np.eye(32) * (a == b))
G11 = kron_list([s3] * 5)  # proportional to the product of all ten gammas; check below
prod = np.eye(32, dtype=complex)
for g in G:
    prod = prod @ g
ratio = prod[0, 0] / G11[0, 0]
assert np.allclose(prod, ratio * G11)
print("Gamma_1...Gamma_10 = %s * sigma3^5" % np.round(ratio, 6))

# 16 = +1 eigenspace of sigma3^5 (diagonal): coordinate basis vectors, real
idx16 = [i for i in range(32) if np.isclose(G11[i, i].real, 1.0)]
W = np.zeros((32, 16), dtype=complex)
for j, i in enumerate(idx16):
    W[i, j] = 1.0

# charge conjugation: C Gamma_a C^-1 = s Gamma_a^T
Codd = G[0] @ G[2] @ G[4] @ G[6] @ G[8]
Ceven = G[1] @ G[3] @ G[5] @ G[7] @ G[9]
Cmat = None
for name, C in [("C_odd", Codd), ("C_even", Ceven)]:
    s_vals = []
    for a in range(n):
        lhs = C @ G[a] @ np.linalg.inv(C)
        if np.allclose(lhs, G[a].T):
            s_vals.append(+1)
        elif np.allclose(lhs, -G[a].T):
            s_vals.append(-1)
        else:
            s_vals.append(0)
    # bilinears on the 16
    M5 = W.T @ C @ G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ W
    M1 = W.T @ C @ G[0] @ W
    M3 = W.T @ C @ G[0] @ G[1] @ G[2] @ W
    print(name, "s =", set(s_vals), "| 16x16 blocks nonzero (1,3,5):",
          np.abs(M1).max() > 1e-12, np.abs(M3).max() > 1e-12, np.abs(M5).max() > 1e-12,
          "| symmetric (1,5), antisymmetric (3):",
          np.allclose(M1, M1.T), np.allclose(M5, M5.T), np.allclose(M3, -M3.T))
    if np.abs(M5).max() > 1e-12 and np.allclose(M5, M5.T) and np.allclose(M1, M1.T):
        Cmat = C
assert Cmat is not None

subsets5 = list(itertools.combinations(range(n), 5))
M5s = {}
for A in subsets5:
    P = np.eye(32, dtype=complex)
    for a in A:
        P = P @ G[a]
    M5s[A] = W.T @ Cmat @ P @ W
M1s = [W.T @ Cmat @ G[a] @ W for a in range(n)]

# ---------------------------------------------------------------- Pati-Salam inside Spin(10), the carrier C^8
Sig = {}
for a in range(n):
    for b in range(a + 1, n):
        Sig[(a, b)] = 0.25 * (G[a] @ G[b] - G[b] @ G[a])
G4 = G[6] @ G[7] @ G[8] @ G[9]
G4_16 = W.conj().T @ G4 @ W
ev, evec = np.linalg.eigh((G4_16 + G4_16.conj().T) / 2)
V8 = evec[:, ev < 0]  # C^8: Spin(4) chirality -1 on the 16
assert V8.shape[1] == 8
WV = W @ V8  # 32 x 8 isometry
for (a, b), S in Sig.items():
    if (a < 6 and b < 6) or (a >= 6 and b >= 6):
        X = WV.conj().T @ S @ WV
        # carrier invariant?
        leak = (np.eye(32) - WV @ WV.conj().T) @ S @ WV
        assert np.abs(leak).max() < 1e-12


def orthonormal_herm(gens, trnorm):
    """Hermitian generators (from anti-Hermitian Sigma), orthonormalised with tr(XY) = trnorm * delta."""
    herm = [1j * g for g in gens]
    vecs = np.array([h.reshape(-1) for h in herm])
    # Gram-Schmidt in the trace inner product
    basis = []
    for h in herm:
        v = h.copy()
        for bq in basis:
            v = v - np.trace(bq.conj().T @ v) / np.trace(bq.conj().T @ bq) * bq
        if np.linalg.norm(v) > 1e-9:
            basis.append(v)
    out = []
    for bq in basis:
        nrm = np.trace(bq @ bq).real
        out.append(bq * np.sqrt(trnorm / nrm))
    return out


so6 = [WV.conj().T @ Sig[(a, b)] @ WV for a in range(6) for b in range(a + 1, 6)]
so4 = [WV.conj().T @ Sig[(a, b)] @ WV for a in range(6, 10) for b in range(a + 1, 10)]
X4 = orthonormal_herm(so6, 1.0)   # SU(4) on C^8 = 4 x 2: tr_8 = 2 tr_4, T(fund) = 1/2  ->  tr_8 = 1
XR = orthonormal_herm(so4, 2.0)   # SU(2)_R on C^8: tr_8 = 4 tr_2, T(fund) = 1/2 -> tr_8 = 2
print("generators on C^8: SU(4) %d, SU(2)_R %d" % (len(X4), len(XR)))
assert len(X4) == 15 and len(XR) == 3
# check SU(2)_R Casimir on C^8 is 3/4 and SU(4) Casimir 15/8
C4 = sum(x @ x for x in X4)
CR = sum(x @ x for x in XR)
print("Casimirs on C^8 (expect 15/8 = 1.875, 3/4):", np.round(np.diag(C4).real[:2], 6), np.round(np.diag(CR).real[:2], 6))

# weight basis: joint eigenvectors of the Cartan elements
cart = [WV.conj().T @ Sig[(0, 1)] @ WV, WV.conj().T @ Sig[(2, 3)] @ WV, WV.conj().T @ Sig[(4, 5)] @ WV,
        WV.conj().T @ Sig[(6, 7)] @ WV, WV.conj().T @ Sig[(8, 9)] @ WV]
gen = sum((1j * c) * w for c, w in zip(cart, [1.0, 1.7, 2.9, 4.3, 7.1]))
evw, wvec = np.linalg.eigh((gen + gen.conj().T) / 2)
weights = []
for j in range(8):
    w = wvec[:, j]
    weights.append(tuple(np.round([np.real(np.vdot(w, (1j * c) @ w)) for c in cart], 6)))
print("weights (colour h1,h2,h3 ; weak h78,h9_10):")
for wt in weights:
    print("  ", wt)
# colour label = first three, weak label = last two (only one su(2) acts; its weight is h78 = +/- h9_10 combination)
colour = [wt[:3] for wt in weights]
weak = [wt[3:] for wt in weights]
uc = sorted(set(colour))
uw = sorted(set(weak))
print("distinct colour weights %d, distinct weak weights %d" % (len(uc), len(uw)))
assert len(uc) == 4 and len(uw) == 2


def vec(ci, wi):
    for j in range(8):
        if colour[j] == uc[ci] and weak[j] == uw[wi]:
            return wvec[:, j]
    raise ValueError


def act(X, H):
    return X @ H + H @ X.T


def moment(H):
    Hn = H / np.linalg.norm(H)
    m4 = np.array([np.real(np.vdot(Hn, act(x, Hn))) for x in X4])
    mR = np.array([np.real(np.vdot(Hn, act(x, Hn))) for x in XR])
    return m4, mR


def Nmat(H, w4=1.0, wR=1.0):
    Hn = H / np.linalg.norm(H)
    gens = [np.sqrt(w4) * x for x in X4] + [np.sqrt(wR) * x for x in XR]
    acts = [act(x, Hn) for x in gens]
    k = len(acts)
    N = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            N[i, j] = np.real(np.vdot(acts[i], acts[j]))
    return N


# Casimir on Sym^2(C^8) -> projectors onto (10,1,3) and (6,1,1)
symbasis = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), dtype=complex)
        E[i, j] = 1
        E[j, i] = 1
        symbasis.append(E / np.linalg.norm(E))
dimS = len(symbasis)
Cas = np.zeros((dimS, dimS), dtype=complex)
for b, Eb in enumerate(symbasis):
    img = sum(act(x, act(x, Eb)) for x in X4) + sum(act(x, act(x, Eb)) for x in XR)
    for a, Ea in enumerate(symbasis):
        Cas[a, b] = np.vdot(Ea, img)
ce, cv = np.linalg.eigh((Cas + Cas.conj().T) / 2)
print("Casimir eigenvalues on Sym^2(C^8) (T(fund)=1/2 for both factors):", sorted(set(np.round(ce, 6))))
top = max(ce)
P10_vecs = cv[:, np.isclose(ce, top)]
P6_vecs = cv[:, ~np.isclose(ce, top)]
print("dims: decuplet-type %d, sextet-type %d" % (P10_vecs.shape[1], P6_vecs.shape[1]))


def from_coords(c):
    return sum(ci * Ei for ci, Ei in zip(c, symbasis))


def to_coords(H):
    return np.array([np.vdot(Ei, H) for Ei in symbasis])


def p6norm2(H):
    c = to_coords(H / np.linalg.norm(H))
    return float(np.linalg.norm(P6_vecs.conj().T @ c) ** 2)


# ---------------------------------------------------------------- the reference states
psiD = vec(0, 0)
D5 = np.outer(psiD, psiD)
psiE = (vec(0, 0) + vec(1, 1)) / np.sqrt(2)
Ent = np.outer(psiE, psiE)
S8 = sum(np.outer(vec(a, b), vec(a, b)) for a in range(4) for b in range(2)) / np.sqrt(8)


def optimise_in_sextet(sign, starts=30):
    best = None
    for _ in range(starts):
        c = rng.normal(size=P6_vecs.shape[1]) + 1j * rng.normal(size=P6_vecs.shape[1])
        c /= np.linalg.norm(c)
        for _ in range(400):
            H = from_coords(P6_vecs @ c)
            m4, mR = moment(H)
            # gradient of |mu|^2 wrt c (numerical, small)
            f0 = float(m4 @ m4 + mR @ mR)
            g = np.zeros_like(c)
            eps = 1e-6
            for k in range(len(c)):
                for ph in (1.0, 1j):
                    cc = c.copy()
                    cc[k] += eps * ph
                    cc /= np.linalg.norm(cc)
                    m4b, mRb = moment(from_coords(P6_vecs @ cc))
                    g[k] += ph * (float(m4b @ m4b + mRb @ mRb) - f0) / eps
            c = c + sign * 0.05 * g
            c /= np.linalg.norm(c)
        H = from_coords(P6_vecs @ c)
        m4, mR = moment(H)
        f = float(m4 @ m4 + mR @ mR)
        if best is None or sign * f > sign * best[0]:
            best = (f, H)
    return best


fhw, Sext_hw = optimise_in_sextet(+1, starts=6)
fpf, Sext_pf = optimise_in_sextet(-1, starts=6)

states = [("D5", D5), ("E", Ent), ("S8", S8), ("sext_hw", Sext_hw), ("sext_Pf (mu=0)", Sext_pf)]

print("\n(B) moment map and second-moment data, unit |H| (AS-audit references: |mu|^2 2.5/0.5/0/0.5/0)")
for nm, H in states:
    m4, mR = moment(H)
    print("  %-15s |mu_PS|^2 = %.6f  |P6 H|^2 = %.6f" % (nm, m4 @ m4 + mR @ mR, p6norm2(H)))

for label, w4, wR in [("T(fund)=1/2 both factors", 1.0, 1.0), ("SU(4) part doubled (AS C2 = 4.5 + 2.0)", 2.0, 1.0)]:
    print("  N_ab normalisation: %s" % label)
    for nm, H in states:
        N = Nmat(H, w4, wR)
        e = np.clip(np.linalg.eigvalsh(N), 0, None)
        print("    %-15s tr N = %.6f  tr N^2 = %.6f  tr N^(3/2) = %.6f   nonzero eigenvalues: %s" % (
            nm, e.sum(), (e ** 2).sum(), (e ** 1.5).sum(), np.round(e[e > 1e-9], 4)))

# ---------------------------------------------------------------- (A) the 5-form and its comass
def omega_tensor(H):
    H16 = V8 @ H @ V8.T  # 16 x 16 symmetric (V8 has columns in the 16-dim space)
    vals = {A: np.trace(M5s[A] @ H16) for A in subsets5}
    T = np.zeros((n,) * 5, dtype=complex)
    for A, v in vals.items():
        for perm in itertools.permutations(range(5)):
            idx = tuple(A[p] for p in perm)
            sgn = np.linalg.det(np.eye(5)[list(perm)])
            T[idx] = sgn * v
    norm126 = np.sqrt(sum(abs(v) ** 2 for v in vals.values()))
    v10 = np.array([np.trace(M1 @ H16) for M1 in M1s])
    return T, norm126, np.linalg.norm(v10)


def comass(T, starts=30, iters=60):
    """max |T(u1,...,u5)| over unit vectors (= over unit simple 5-vectors, T alternating)."""
    Tks = [np.ascontiguousarray(np.moveaxis(T, k, 0)) for k in range(5)]
    best = 0.0
    for _ in range(starts):
        U = rng.normal(size=(5, n)) + 1j * rng.normal(size=(5, n))
        U = np.array([u / np.linalg.norm(u) for u in U])
        val = 0.0
        for _ in range(iters):
            for k in range(5):
                others = [U[j] for j in range(5) if j != k]
                w = Tks[k]
                for u in reversed(others):
                    w = w @ u
                nw = np.linalg.norm(w)
                if nw < 1e-15:
                    break
                U[k] = w.conj() / nw
                val = nw
        best = max(best, val)
    return best


# sanity: a decomposable unit 5-form and a random one
T_dec = np.zeros((n,) * 5, dtype=complex)
for perm in itertools.permutations(range(5)):
    T_dec[tuple(perm)] = np.linalg.det(np.eye(5)[list(perm)])
print("\n(A) sanity: e1^...^e5: comass %.6f, norm 1" % comass(T_dec, starts=10, iters=50))
Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
Hr = Hr + Hr.T
Tr_, nr_, vr_ = omega_tensor(Hr / np.linalg.norm(Hr))
print("    random H: comass/|omega| = %.6f (< 1 expected)" % (comass(Tr_) / nr_))

print("\n(A) comass of omega(H) at unit |H|; |omega| = norm of the 126 part, |v| = norm of the 10 part")
res = {}
for nm, H in states:
    Hn = H / np.linalg.norm(H)
    T, n126, n10 = omega_tensor(Hn)
    cm = comass(T)
    res[nm] = (cm, n126, n10)
    print("  %-15s comass = %.6f  |omega| = %.6f  |v_10| = %.6f  comass/|omega| = %.6f" % (
        nm, cm, n126, n10, cm / n126 if n126 > 1e-12 else float('nan')))

cD5 = res["D5"][0]
print("\n  comass(S8) vs comass(sext_Pf), both with mu_PS = 0: %.6f vs %.6f -> %s" % (
    res["S8"][0], res["sext_Pf (mu=0)"][0],
    "NOT a function of the moment map" if abs(res["S8"][0] - res["sext_Pf (mu=0)"][0]) > 1e-3 else "equal"))

# random sampling: is D5 the fixed-|H| maximum of the comass?
mx = 0.0
for t in range(20):
    Hr = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    Hr = Hr + Hr.T
    Hr /= np.linalg.norm(Hr)
    T, _, _ = omega_tensor(Hr)
    mx = max(mx, comass(T, starts=8, iters=40))
print("  max comass over 20 random unit H: %.6f  (D5: %.6f)" % (mx, cD5))

# rank-one line: comass along psi(s) = sqrt(s) c1 r1 + sqrt(1-s) c2 r2, compare with |mu|^2
print("\n  rank-one line psi(s): comass vs |mu_PS|^2 (both functions of s alone on this line)")
for s in [1.0, 0.9, 0.75, 0.6, 0.5]:
    psi = np.sqrt(s) * vec(0, 0) + np.sqrt(1 - s) * vec(1, 1)
    H = np.outer(psi, psi)
    T, n126, n10 = omega_tensor(H / np.linalg.norm(H))
    m4, mR = moment(H)
    print("    s = %.2f  comass = %.6f  |omega| = %.6f  |mu|^2 = %.6f" % (
        s, comass(T, starts=12, iters=60), n126, m4 @ m4 + mR @ mR))
