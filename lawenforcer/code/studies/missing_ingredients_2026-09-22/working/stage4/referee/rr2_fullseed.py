"""RR2: independent re-derivation of E4-1 (order one w.r.t. A_SM on the general D_F; + C_F) and E4-2 (maximal commutant with
both blocks active = CCM form up to SU(2)_L), in the R4 conventions (rr_common.py)."""
from rr_common import *
rng = np.random.default_rng(11)
f = np.eye(2); e = np.eye(4)

# ---- unknown basis: 128 real Dirac + 72 real Majorana ------------------------------------------------
basisD, kinds = [], []
for i, j in product(range(8), range(8)):
    for ph in (1, 1j):
        P = np.zeros((8, 8), complex); P[i, j] = ph; basisD.append(D(Phi=P)); kinds.append(("dirac", i, j))
for K, (i, j) in zip(SYMB, [(i, j) for i in range(8) for j in range(i, 8) for _ in (0, 1)]):
    basisD.append(D(H=K)); kinds.append(("maj", i, j))
Dk = np.array(basisD)                                         # (200, 32, 32)
nU = len(basisD)

def gram_order_one(alg):
    G = np.zeros((nU, nU))
    opp = [Jconj(b) for b in alg]
    for a in alg:
        X = Dk @ a - a @ Dk                                      # [D, a]
        for bo in opp:
            Y = X @ bo - bo @ X
            R = np.concatenate([Y.real.reshape(nU, -1), Y.imag.reshape(nU, -1)], axis=1)
            G += R @ R.T
    return G
def gram_commute(alg):
    G = np.zeros((nU, nU))
    for c in alg:
        Y = Dk @ c - c @ Dk
        R = np.concatenate([Y.real.reshape(nU, -1), Y.imag.reshape(nU, -1)], axis=1)
        G += R @ R.T
    return G
def null(G, tol=1e-9):
    w, V = np.linalg.eigh(G); return V[:, w < tol*max(1.0, w.max())]

def report(N, label):
    mi = [n for n, k in enumerate(kinds) if k[0] == "maj"]; di = [n for n, k in enumerate(kinds) if k[0] == "dirac"]
    rm = np.linalg.matrix_rank(N[mi], 1e-8); rd = np.linalg.matrix_rank(N[di], 1e-8)
    sm = sorted({(kinds[n][1], kinds[n][2]) for n in mi if np.linalg.norm(N[n]) > 1e-8})
    sd = sorted({(kinds[n][1], kinds[n][2]) for n in di if np.linalg.norm(N[n]) > 1e-8})
    oct_ = [(i, j) for (i, j) in sd if i % 4 != j % 4]
    print("  %s: solution dim %d  (Majorana %d, Dirac %d)" % (label, N.shape[1], rm, rd))
    print("    Majorana support pairs:", sm)
    print("    Dirac support: %d complex entries, colour-off-diagonal %d, weak-flip %d" % (
        len(sd), len(oct_), sum(1 for (i, j) in sd if i // 4 != j // 4)))
    # colour universality test on the Dirac block: in every null vector, Phi[(w,c),(w',c)] equal for c = 0,1,2
    worst = 0.0
    for v in N.T:
        Phi = np.zeros((8, 8), complex)
        for n in di:
            _, i, j = kinds[n]; Phi[i, j] += v[n]*(1 if (n - di[0]) % 2 == 0 else 1j)
        for w1, w2 in product(range(2), range(2)):
            vals = [Phi[idx(w1, c), idx(w2, c)] for c in range(3)]
            worst = max(worst, max(abs(vals[0] - vals[1]), abs(vals[0] - vals[2])))
    print("    max violation of quark colour-universality in the Dirac block: %.1e" % worst)

print("== E4-1: order one w.r.t. A_SM (24 x 24 pairs) ==")
G1 = gram_order_one(BSM)
N1 = null(G1); report(N1, "order one wrt A_SM")
print("== E4-1: order one wrt A_SM + [D, C_F] = 0 ==")
N2 = null(G1 + gram_commute(BCF)); report(N2, "order one + C_F")
print("== control: order one w.r.t. A_PS ==")
N0 = null(gram_order_one(BPS)); report(N0, "order one wrt A_PS")

print("\n== E4-2: commutant in A_PS with H = nu_R nu_R fixed and a nonzero Dirac block ==")
H0 = 0.7*sq(vec(f[0], e[3]))
def ccm(ku, kd, kn, ke): return np.diag([ku, ku, ku, kn, kd, kd, kd, ke]).astype(complex)
k = rng.normal(size=4) + 1j*rng.normal(size=4)
uL = rand_SU2(rng); ULg = np.kron(uL, I4)
Pq = np.diag([1, 1, 1, 0.]); Pl = np.diag([0, 0, 0, 1.])
def E(i, j): X = np.zeros((8, 8), complex); X[i, j] = 1; return X
cases = {
    "CCM generic": ccm(*k),
    "CCM kd = ke = 0": ccm(k[0], 0, k[2], 0),
    "CCM ku = kn = 0": ccm(0, k[1], 0, k[3]),
    "lepton Dirac only": ccm(0, 0, k[2], k[3]),
    "CCM rotated by SU(2)_L": ULg @ ccm(*k),
    "quark block rotated vs leptons": (np.kron(uL, Pq) + np.kron(I2, Pl)) @ ccm(*k),
    "u_R->u_L plus e_R->nu_L": E(idx(0, 0), idx(0, 0)) + E(idx(0, 1), idx(0, 1)) + E(idx(0, 2), idx(0, 2)) + E(idx(0, 3), idx(1, 3)),
    "e_R->nu_L only (= CCM k_e up to SU(2)_L)": E(idx(0, 3), idx(1, 3)),
    "lepton B = u v^T, v generic RH combination": np.kron(np.outer(rng.normal(size=2), rng.normal(size=2) + 1j*rng.normal(size=2)), Pl),
    "CCM + leptoquark entry": ccm(*k) + 0.3*E(idx(0, 3), idx(0, 0)),
    "CCM + colour octet entry": ccm(*k) + 0.3*E(idx(0, 0), idx(0, 1)),
    "quark Yukawas colour-dependent": np.diag([1, 2, 3, 0.5, 1.5, 2.5, 3.5, 0.7]).astype(complex),
    "random Phi": rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)),
}
for nm, Phi in cases.items():
    Dop = D(H0, Phi)
    # order-one defect wrt A_SM and C_F residual (normalised)
    oo = sum(np.linalg.norm((Dop @ a - a @ Dop) @ Jconj(b) - Jconj(b) @ (Dop @ a - a @ Dop)) for a in BSM for b in BSM)
    cf = sum(np.linalg.norm(Dop @ c - c @ Dop) for c in BCF)
    print("  %-44s commutant = %2d   order-one defect wrt A_SM = %.2e   C_F residual = %.2e" % (nm, commutant_dim(Dop), oo, cf))

print("\n  random search over the colour-universal family Phi = A (x) P_q + B (x) P_l (the order-one-allowed Dirac shape):")
hist = {}
for trial in range(300):
    mode = trial % 3
    if mode == 0:   # generic A, B
        A = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); B = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    elif mode == 1:  # simultaneously u_L-diagonal (CCM up to SU(2)_L)
        u = rand_SU2(rng); A = u @ np.diag(rng.normal(size=2) + 1j*rng.normal(size=2)); B = u @ np.diag(rng.normal(size=2) + 1j*rng.normal(size=2))
    else:           # each separately u-diagonal with independent u's
        A = rand_SU2(rng) @ np.diag(rng.normal(size=2) + 1j*rng.normal(size=2)); B = rand_SU2(rng) @ np.diag(rng.normal(size=2) + 1j*rng.normal(size=2))
    d = commutant_dim(D(H0, np.kron(A, Pq) + np.kron(B, Pl)))
    hist.setdefault(("generic", "same u_L", "independent u_L")[mode], {}).setdefault(d, 0)
    hist[("generic", "same u_L", "independent u_L")[mode]][d] += 1
for kk, v in hist.items(): print("   %-16s commutant histogram %s" % (kk, v))
