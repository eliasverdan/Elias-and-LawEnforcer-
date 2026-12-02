"""Referee checks on the min-max note sec. 4 (Sitarz, arXiv:0808.4127, EPL 86 (2009) 10007). Independent code.

Z1  Eq. (8) of the paper: Tr(D P + P D)^2 for P = |Psi><Psi|, unit Psi, random Hermitian D.
Z2  Wick identity with Grassmann signs, exactly, in a 6-generator Grassmann algebra: for the quasi-free measure
    exp(1/2 psi^T K psi) and O = psi^T B psi (B antisymmetric): <O> = sum B_ab G_ab and
    <O^2> - <O>^2 = -2 tr(B G B G), G_ab = <psi_a psi_b>.  (The exchange piece carries the Pauli minus sign.)
Z3  One-loop Hartree and Fock pieces of c (psi^T M psi)^2-type terms as functions of the Takagi values m_k of the
    8 x 8 Majorana matrix (4D Euclidean momentum cutoff L): amplitude A = sum m_k^2 I(m_k), exchange X = sum m_k^4 I(m_k)^2,
    I(m) = [L^2 - m^2 ln(1 + L^2/m^2)]/(16 pi^2). At fixed sum m_k^2: is A smallest and X largest at rank one?
Z4  D5 and E have the same Takagi values, so every such term ties them (eta-blind).
Z5  Normalisation arithmetic for the four-fermion coefficient (note's c versus eq. 7's own normalisation).
Run: py -3.11 -B ref_sitarz.py > ref_sitarz_output.txt
"""
import itertools
import math
import numpy as np

rng = np.random.default_rng(808)
out = []
P = out.append

# ------------------------------------------------------------------ Z1
P("Z1  eq. (8): Tr (D P + P D)^2 with P = |Psi><Psi|")
for trial in range(3):
    n = 12
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    D = (Z + Z.conj().T) / 2
    psi = rng.normal(size=n) + 1j * rng.normal(size=n)
    psi /= np.linalg.norm(psi)
    Pm = np.outer(psi, psi.conj())
    lhs = np.trace((D @ Pm + Pm @ D) @ (D @ Pm + Pm @ D)).real
    eD = (psi.conj() @ D @ psi).real
    eD2 = (psi.conj() @ D @ D @ psi).real
    P(f"  trial {trial}: Tr(DP+PD)^2 = {lhs:.6f};  2<D>^2 + 2<D^2> = {2 * eD**2 + 2 * eD2:.6f};  "
      f"3<D>^2 + <D^2> (as printed) = {3 * eD**2 + eD2:.6f}")

# ------------------------------------------------------------------ Z2: exact Grassmann check
P("")
P("Z2  exact Grassmann algebra (N = 6 generators)")
NG = 6


def gmul(x, y):
    out_ = {}
    for m1, c1 in x.items():
        for m2, c2 in y.items():
            if set(m1) & set(m2):
                continue
            seq = list(m1) + list(m2)
            sgn = 1
            for i in range(len(seq)):
                for j in range(i + 1, len(seq)):
                    if seq[i] > seq[j]:
                        sgn = -sgn
            key = tuple(sorted(seq))
            out_[key] = out_.get(key, 0) + sgn * c1 * c2
    return {k: v for k, v in out_.items() if abs(v) > 1e-15}


def gadd(x, y, a=1.0, b=1.0):
    out_ = {k: a * v for k, v in x.items()}
    for k, v in y.items():
        out_[k] = out_.get(k, 0) + b * v
    return out_


def gexp_quadratic(Q):
    res, term = {(): 1.0}, {(): 1.0}
    for n in range(1, NG // 2 + 1):
        term = gmul(term, Q)
        res = gadd(res, term, 1.0, 1.0 / math.factorial(n))
    return res


def berezin(x):
    return x.get(tuple(range(NG)), 0.0)


def quad(Mx):
    """sum_{a,b} Mx_ab psi_a psi_b as a Grassmann element"""
    q = {}
    for a in range(NG):
        for b in range(NG):
            if a != b:
                q = gadd(q, {tuple(sorted((a, b))): (1 if a < b else -1) * Mx[a, b]})
    return q


worst = 0.0
for trial in range(4):
    K = rng.normal(size=(NG, NG)); K = K - K.T
    B = rng.normal(size=(NG, NG)); B = B - B.T
    w = gexp_quadratic(quad(0.5 * K))
    Zp = berezin(w)
    G = np.zeros((NG, NG))
    for a in range(NG):
        for b in range(NG):
            if a != b:
                G[a, b] = berezin(gmul({(min(a, b), max(a, b)): (1 if a < b else -1)}, w)) / Zp
    O = quad(B)
    eO = berezin(gmul(O, w)) / Zp
    eO2 = berezin(gmul(gmul(O, O), w)) / Zp
    pred1 = np.sum(B * G)
    pred2 = -2 * np.trace(B @ G @ B @ G)
    worst = max(worst, abs(eO - pred1), abs(eO2 - eO**2 - pred2))
    if trial < 2:
        P(f"  trial {trial}: <O> = {eO:.6f} vs sum B_ab G_ab = {pred1:.6f};  <O^2>-<O>^2 = {eO2 - eO**2:.6f} vs "
          f"-2 tr(BGBG) = {pred2:.6f}")
    # O = the mass bilinear itself (B = K/2): the exchange is negative definite
Kk = rng.normal(size=(NG, NG)); Kk = Kk - Kk.T
w = gexp_quadratic(quad(0.5 * Kk)); Zp = berezin(w)
O = quad(0.5 * Kk)
eO = berezin(gmul(O, w)) / Zp
eO2 = berezin(gmul(gmul(O, O), w)) / Zp
P(f"  max deviation over 4 random (K, B): {worst:.1e}")
P(f"  O = the quadratic form itself: <O> = {eO:.4f} (= N/2 = {NG / 2}), connected <O^2> = {eO2 - eO**2:.4f} (< 0: the "
  f"exchange lowers the energy of a positive c O^2 term)")

# ------------------------------------------------------------------ Z3: Hartree and Fock at fixed norm
P("")
P("Z3  Hartree amplitude A and exchange X at fixed sum m_k^2 = 1 (8 Takagi values), 4D cutoff L")


def I(m, L):
    m = np.asarray(m, float)
    with np.errstate(divide='ignore', invalid='ignore'):
        v = (L**2 - m**2 * np.log1p(L**2 / np.where(m > 0, m**2, 1.0))) / (16 * np.pi**2)
    return np.where(m > 0, v, L**2 / (16 * np.pi**2))


def AX(x, L):
    m = np.sqrt(np.maximum(x, 0))
    Iv = I(m, L)
    return np.sum(x * Iv), np.sum(x**2 * Iv**2)


for L in (3.0, 10.0, 100.0):
    rows = []
    for r in (1, 2, 4, 8):
        x = np.zeros(8); x[:r] = 1.0 / r
        rows.append((r,) + AX(x, L))
    samples = rng.dirichlet(np.ones(8) * 0.5, size=20000)
    As = np.array([AX(x, L)[0] for x in samples])
    Xs = np.array([AX(x, L)[1] for x in samples])
    A1, X1 = rows[0][1], rows[0][2]
    P(f"  L = {L:5.0f}: rank r -> (A, X): " + "; ".join(f"r={r}: ({a:.6e}, {xx:.6e})" for r, a, xx in rows))
    P(f"           20000 random spectra: min A = {As.min():.6e} (rank-one A = {A1:.6e}, any below? {bool((As < A1 - 1e-15).any())});"
      f" max X = {Xs.max():.6e} (rank-one X = {X1:.6e}, any above? {bool((Xs > X1 + 1e-15).any())})")
P("  So +c<O>^2 (Hartree, c > 0, <O> > 0) is smallest and -2c tr(BGBG) ~ -c X (exchange) is lowest at rank one.")

# ------------------------------------------------------------------ Z4: D5 versus E
P("")
P("Z4  D5 versus E: M = v v^T with v in C^4 (x) C^2")
a1, a2 = np.eye(4)[0], np.eye(4)[1]
b1, b2 = np.eye(2)[0], np.eye(2)[1]
vD5 = np.kron(a1, b1)
vE = (np.kron(a1, b1) + np.kron(a2, b2)) / np.sqrt(2)
for nm, v in (("D5", vD5), ("E", vE)):
    M = np.outer(v, v)
    sv = np.linalg.svd(M, compute_uv=False)
    rho = np.outer(v, v.conj()).reshape(4, 2, 4, 2)
    rhoA = np.einsum('ajbj->ab', rho)
    P(f"  {nm}: Takagi/singular values {np.round(sv, 6)}; colour marginal eigenvalues {np.round(np.linalg.eigvalsh(rhoA), 6)}")
P("  Same Takagi values, different marginals: every functional of the Takagi values (Hartree, Fock, any order) ties them.")

# ------------------------------------------------------------------ Z5: normalisation arithmetic
P("")
P("Z5  four-fermion coefficient c in canonical units (orders of magnitude; f0 = f(0), f2 = second moment)")
s16 = 16 * np.pi**2
for k in (2, 3):
    c_note = 1.0 / s16                    # x f0 / L^4
    c_sc = 2 * np.pi**2 * k               # x f0 / (f2^2 L^4): eq. 7's a2 term normalises Psi
    P(f"  k = {k} (coefficient of <Psi|D Psi>^2 in Tr(DP+PD)^2; 2 by direct computation, 3 as printed):")
    P(f"    note's c = f0/(16 pi^2 L^4) = {c_note:.3e} f0/L^4;  eq.-7-consistent c = 2 pi^2 k f0/(f2^2 L^4) = "
      f"{c_sc:.2f} f0/(f2^2 L^4);  ratio {c_sc / c_note:.0f}/f2^2")
    for kF in (4, 8):
        R_note = kF * c_note * 2 * np.pi**2 / s16**2
        R_sc = kF * c_sc * 2 * np.pi**2 / s16**2
        P(f"    exchange single trace / b (cutoff reading, combinatorial factor kF = {kF}): note's c -> {R_note:.1e};"
          f"  consistent c -> {R_sc:.3f}/f2^2")
P("  mass-independent reading: Lambda^2 I(m) -> O(m^2 ln), so the exchange carries an extra (m_R/Lambda)^4 ln^2.")
print("\n".join(out))
