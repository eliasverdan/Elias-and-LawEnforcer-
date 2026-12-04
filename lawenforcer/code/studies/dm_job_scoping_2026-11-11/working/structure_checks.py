"""Scoping DMJ (11 Nov 2026): structure checks for dark-matter sectors coupled to the Majorana condensate.

Parts
  P1  Schur counts: PS-invariant Hermitian forms on Sym^2(C^8) and on the (10,1,3); U(8) for comparison.
  P2  Channel norms and the crux window functional Q(rho) on the test configurations (D5, E, S8, S-inv decuplet,
      rank-two colour point): reproduces the crux identity Q - Q(D5) = a_E(...)/4 + a_S(...) + a_T(...).
  P3  Inert (stabiliser-odd) decuplet S = (10,1,3) with portals
        M(H) = l0 trG + lA sum_a tr(G T_a) rho(T_a) + lB sum_i tr(G R_i) rho(R_i)
               + lAB sum_{a,i} tr(G T_a R_i) rho(T_a) rho(R_i)
      Check: tr_S M^2 = 30 l0^2 (trG)^2 + 9 lA^2 |G15|^2 + 40 lB^2 |G3|^2 + 1.5 lAB^2 |G153|^2 (HS channel norms),
      so the small-field one-loop term -(2 L / 64 pi^2) tr_S M^2 is a window-class W with
        c1 = 9 K lA^2, c3 = 40 K lB^2, c13 = 1.5 K lAB^2, d = 30 K l0^2, K = L/(32 pi^2).
  P4  Spectrum of M at D5 by weights: E(b,t) = l0 - (3/8) lA b + (1/2) lB t - (3/16) lAB b t (w = 1);
      which sign patterns make a colourless neutral state the lightest, per candidate representation.
  P5  Size (T2) in the spectral reading: b = 0.4365, Lambda/w = 10 and 12; exact one-loop CW of S on the test
      configurations at fixed tr G; smallest portal scale for which D5 beats every rival while no stabiliser-odd
      state is tachyonic at D5 (dark matter must not condense), with and without a declared double trace gamma.
Run:  python structure_checks.py  (not -I: SciPy lives in the user site-packages).
"""
import sys, itertools
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
np.set_printoptions(precision=5, suppress=True, linewidth=140)
rng = np.random.default_rng(20261111)


def su_basis(N):
    mats = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; mats.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; mats.append(m)
    for k in range(1, N):
        d = np.zeros(N); d[:k] = 1.0; d[k] = -float(k)
        mats.append(np.diag(d / np.sqrt(2 * k * (k + 1))).astype(complex))
    return mats


t4 = su_basis(4)          # tr(t t) = 1/2; t4[-1] = diag(1,1,1,-3)/(2 sqrt 6): colour index 3 = lepton
t2 = su_basis(2)          # tau_i = sigma_i / 2; index 0 = up (T3R = +1/2)
I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
T8 = [np.kron(t, I2) for t in t4]            # su(4) on C^8
R8 = [np.kron(I4, t) for t in t2]            # su(2)_R on C^8
TR8 = [np.kron(a, b) for a in t4 for b in t2]


def sym_basis(N):
    B = []
    for i in range(N):
        for j in range(i, N):
            m = np.zeros((N, N), complex)
            if i == j:
                m[i, i] = 1.0
            else:
                m[i, j] = m[j, i] = 1 / np.sqrt(2)
            B.append(m)
    return B


def sym_rep(X, B):
    """Matrix of H -> X H + H X^T on Sym^2 in the orthonormal basis B."""
    n = len(B)
    out = np.zeros((n, n), complex)
    for l, Bl in enumerate(B):
        Y = X @ Bl + Bl @ X.T
        for k, Bk in enumerate(B):
            out[k, l] = np.trace(Bk.conj().T @ Y)
    return out


def herm_commutant_dim(gens):
    """Real dimension of {A Hermitian : [A, g] = 0 for all g} = complex dim of the commutant algebra (for *-closed
    sets); computed as the null space of the linear map A -> ([A,g])_g on all complex matrices."""
    n = gens[0].shape[0]
    rows = []
    for g in gens:
        # vec([A,g]) = (g^T kron I - I kron g) vec(A)  (column-major vec)
        rows.append(np.kron(g.T, np.eye(n)) - np.kron(np.eye(n), g))
    Mbig = np.vstack(rows)
    s = np.linalg.svd(Mbig, compute_uv=False)
    return int(np.sum(s < 1e-9 * max(1.0, s[0])))


def channels(G):
    g15 = sum(np.trace(G @ T).real ** 2 for T in T8)
    g3 = sum(np.trace(G @ R).real ** 2 for R in R8) / 2.0
    g153 = 4.0 * sum(np.trace(G @ X).real ** 2 for X in TR8)
    return g15, g3, g153, np.trace(G).real


def unitG(H):
    G = H @ H.conj().T
    return G / np.trace(G).real


# ---------------------------------------------------------------- configurations (colour 3 = lepton, weak 0 = up)
e = lambda i, n: np.eye(n)[:, i].astype(complex)
z_D5 = np.kron(e(3, 4), e(0, 2))
z_E = (np.kron(e(3, 4), e(0, 2)) + np.kron(e(2, 4), e(1, 2))) / np.sqrt(2)
CONFIGS = {
    "D5": np.outer(z_D5, z_D5),
    "E": np.outer(z_E, z_E),
    "S8": I8.astype(complex) / np.sqrt(8),
    "S-inv decuplet": np.kron(np.outer(e(3, 4), e(3, 4)), I2) / np.sqrt(2),
    "rank-2 colour": np.kron(np.outer(e(3, 4), e(3, 4)) + np.outer(e(2, 4), e(2, 4)), np.outer(e(0, 2), e(0, 2))) / np.sqrt(2),
}


def normalise_H(H):
    G = H @ H.conj().T
    return H / np.sqrt(np.trace(G).real)


CONFIGS = {k: normalise_H(v) for k, v in CONFIGS.items()}

print("=" * 110)
print("P1  Schur counts (complex dimension of the commutant on the given space)")
B8 = sym_basis(8)
gens_PS = [sym_rep(T, B8) for T in T8] + [sym_rep(R, B8) for R in R8]
print("  PS (su4 + su2_R) on Sym^2(C^8), dim 36 :", herm_commutant_dim(gens_PS), "(expect 2: P_10 and P_6)")
gens_U8 = [sym_rep(X, B8) for X in su_basis(8)]
print("  U(8) on Sym^2(C^8)                     :", herm_commutant_dim(gens_U8), "(expect 1: the norm)")
B4, B2 = sym_basis(4), sym_basis(2)
rho10 = [sym_rep(t, B4) for t in t4]
rho3 = [sym_rep(t, B2) for t in t2]
gens_dec = [np.kron(r, np.eye(3)) for r in rho10] + [np.kron(np.eye(10), r) for r in rho3]
print("  PS on the decuplet (10,1,3), dim 30     :", herm_commutant_dim(gens_dec), "(expect 1: the norm)")

print("=" * 110)
print("P2  Channel norms and purities on the test configurations (tr G = 1)")
for name, H in CONFIGS.items():
    G = unitG(H)
    g15, g3, g153, tg = channels(G)
    rhoA = np.einsum("iaja->ij", G.reshape(4, 2, 4, 2))
    rhoB = np.einsum("aiaj->ij", G.reshape(4, 2, 4, 2))
    q, pA, pB = np.trace(G @ G).real, np.trace(rhoA @ rhoA).real, np.trace(rhoB @ rhoB).real
    print(f"  {name:15s} |G15|^2={g15:.5f} (1/2(pA-1/4)={0.5*(pA-0.25):.5f})  |G3|^2={g3:.5f} (1/4(pB-1/2)={0.25*(pB-0.5):.5f})"
          f"  |G153|^2={g153:.5f}  q={q:.4f} pA={pA:.4f} pB={pB:.4f}")
# crux identity check with random couplings
for trial in range(3):
    c1, c3, c13, d, bb, gam = rng.uniform(0.1, 1.0, 6)
    def Q(H):
        G = unitG(H); g15, g3, g153, _ = channels(G)
        return bb * np.trace(G @ G).real + gam - (c1 * g15 + c3 * g3 + c13 * g153 + d)
    QD = Q(CONFIGS["D5"])
    pred = {"E": 0.25 * 0.5 * (2 * c1 + c3 - 3 * c13),  # a_E = 1/2 on E (q,pA,pB) = (1,1/2,1/2)
            "S-inv decuplet": 0.5 * (0.25 * (c3 + 3 * c13) - bb),
            "rank-2 colour": 0.5 * (0.5 * (c1 + c13) - bb)}
    out = []
    for k, v in pred.items():
        out.append(f"{k}: {Q(CONFIGS[k]) - QD:+.6f} vs {v:+.6f}")
    print("  identity check:", "; ".join(out))

print("=" * 110)
print("P3  Inert decuplet: tr_S M(H)^2 against the channel norms (random H)")
rS_T = [np.kron(r, np.eye(3)) for r in rho10]
rS_R = [np.kron(np.eye(10), r) for r in rho3]
rS_TR = [np.kron(ra, rb) for ra in rho10 for rb in rho3]


def M_portal(H, l0, lA, lB, lAB):
    G = H @ H.conj().T
    M = l0 * np.trace(G).real * np.eye(30, dtype=complex)
    for T, r in zip(T8, rS_T):
        M = M + lA * np.trace(G @ T).real * r
    for R, r in zip(R8, rS_R):
        M = M + lB * np.trace(G @ R).real * r
    for X, r in zip(TR8, rS_TR):
        M = M + lAB * np.trace(G @ X).real * r
    return M


for trial in range(4):
    A = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    H = normalise_H(A + A.T)
    l0, lA, lB, lAB = rng.normal(size=4)
    M = M_portal(H, l0, lA, lB, lAB)
    lhs = np.trace(M @ M).real
    g15, g3, g153, tg = channels(H @ H.conj().T)
    rhs = 30 * l0 ** 2 * tg ** 2 + 9 * lA ** 2 * g15 + 40 * lB ** 2 * g3 + 1.5 * lAB ** 2 * g153
    print(f"  trial {trial}: tr_S M^2 = {lhs:.10f}   formula = {rhs:.10f}   diff = {lhs-rhs:.2e}   Hermitian: {np.allclose(M, M.conj().T)}")

print("=" * 110)
print("P4  Spectrum of M at D5 (w = 1) and the lightest stabiliser-odd state")
MD5 = M_portal(CONFIGS["D5"], 0.0, 1.0, 0.0, 0.0)
print("  lA=1 alone: distinct eigenvalues", np.unique(np.round(np.linalg.eigvalsh(MD5), 6)))
MD5 = M_portal(CONFIGS["D5"], 0.0, 0.0, 1.0, 0.0)
print("  lB=1 alone: distinct eigenvalues", np.unique(np.round(np.linalg.eigvalsh(MD5), 6)))
MD5 = M_portal(CONFIGS["D5"], 0.0, 0.0, 0.0, 1.0)
print("  lAB=1 alone: distinct eigenvalues", np.unique(np.round(np.linalg.eigvalsh(MD5), 6)))
# weights of the decuplet basis: Sym^2(C^4) index pairs and Sym^2(C^2) pairs
pairs4 = [(i, j) for i in range(4) for j in range(i, 4)]
pairs2 = [(i, j) for i in range(2) for j in range(i, 2)]
BL = lambda i: -1.0 if i == 3 else 1.0 / 3.0
T3 = lambda a: 0.5 if a == 0 else -0.5
labels = []
for (i, j) in pairs4:
    for (a, c) in pairs2:
        b = BL(i) + BL(j); t = T3(a) + T3(c); nq = (i < 3) + (j < 3)
        labels.append((b, t, nq, t + b / 2))
labels = np.array(labels)
# formula check on the diagonal
for lam in [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (0.3, -0.7, 0.4, -1.1)]:
    M = M_portal(CONFIGS["D5"], *lam)
    diag = np.diag(M).real
    off = np.abs(M - np.diag(np.diag(M))).max()
    pred = lam[0] - 3 / 8 * lam[1] * labels[:, 0] + 0.5 * lam[2] * labels[:, 1] - 3 / 16 * lam[3] * labels[:, 0] * labels[:, 1]
    print(f"  portals {lam}: max|diag - E(b,t)| = {np.abs(diag-pred).max():.2e}, max off-diagonal = {off:.2e}")


def lightest_ok(weights, lA, lB, lAB, tol=1e-9):
    """weights: list of (b, t, colour_singlet(bool), has_neutral(bool)) blocks. Returns True if every block at the
    minimum energy is a colour singlet with a neutral member."""
    E = np.array([-3 / 8 * lA * b + 0.5 * lB * t - 3 / 16 * lAB * b * t for (b, t, cs, hn) in weights])
    m = E.min()
    blocks = [w for w, x in zip(weights, E) if x < m + tol]
    return all(w[2] and w[3] for w in blocks)


def su4_weights(rep):
    """List of (B-L, colour_singlet) for the SU(4) reps used (multiplicities irrelevant)."""
    q, l = 1 / 3, -1.0
    if rep == "1":
        return [(0.0, True)]
    if rep == "6":   # Lambda^2 4: qq (3bar), q l (3)
        return [(2 * q, False), (q + l, False)]
    if rep == "10":  # Sym^2 4: qq (6), q l (3), l l (1)
        return [(2 * q, False), (q + l, False), (2 * l, True)]
    if rep == "15":  # adjoint: q qbar (8+1), q lbar (3), l qbar (3bar), singlet
        return [(0.0, True), (0.0, False), (q - l, False), (l - q, False)]
    if rep == "35":  # Sym^4 4
        out = []
        for nq in range(5):
            out.append((nq * q + (4 - nq) * l, nq == 0))
        return out
    if rep == "20'":  # Sym^2(6) minus singlet: B-L in {4/3 (qq qq), 0 (qq ql..), -4/3 (ql ql)}; extremes coloured
        return [(4 * q, False), (0.0, True), (0.0, False), (2 * (q + l), False)]
    raise ValueError(rep)


def su2_T3(dim):
    j = (dim - 1) / 2
    return [j - k for k in range(dim)]


CANDS = [("1", 1, 3), ("1", 1, 5), ("1", 2, 2), ("1", 3, 3), ("6", 1, 1), ("6", 2, 2), ("6", 1, 3), ("15", 1, 1),
         ("15", 1, 3), ("15", 2, 2), ("10", 1, 1), ("10", 1, 3), ("10", 3, 1), ("10", 2, 2), ("20'", 1, 1),
         ("35", 1, 5), ("35", 1, 3)]
print("  Candidate inert multiplets (even quadrality only; K2 admissible as scalars). For each: which portal sign")
print("  patterns (sA, sB, sAB) with |l| random in [0.2, 2] leave a colourless block with a neutral member lightest,")
print("  and whether that needs a portal switched off.")
for (r4, dL, dR) in CANDS:
    blocks = []
    for (b, cs) in su4_weights(r4):
        for t in su2_T3(dR):
            T3Ls = su2_T3(dL)
            has_neutral = any(abs(T3L + t + b / 2) < 1e-9 for T3L in T3Ls)
            blocks.append((b, t, cs, has_neutral))
    availA, availB = (r4 != "1"), (dR > 1)
    avail = (availA, availB, availA and availB)
    chans = ",".join(n for n, a in zip(("c1", "c3", "c13"), avail) if a) or "none"
    res = {}
    for sA, sB, sAB in itertools.product([-1, 0, 1], repeat=3):
        if any(s != 0 and not a for s, a in zip((sA, sB, sAB), avail)):
            continue   # portal operator vanishes on this multiplet
        ok = 0; N = 200
        for _ in range(N):
            lA, lB, lAB = (sA * rng.uniform(0.2, 2), sB * rng.uniform(0.2, 2), sAB * rng.uniform(0.2, 2))
            ok += lightest_ok(blocks, lA, lB, lAB)
        res[(sA, sB, sAB)] = ok / N
    good = {k: v for k, v in res.items() if v > 0.999}
    some = {k: v for k, v in res.items() if 0 < v <= 0.999}
    allon = [k for k in good if all((s != 0) == a for s, a in zip(k, avail)) and any(avail)]
    print(f"  ({r4},{dL},{dR}): channels {chans:10s} always-OK sign patterns (sA,sB,sAB) {sorted(good)};"
          f"  with every available portal on: {allon};  partly-OK {len(some)}")

print("=" * 110)
print("P5  Size (T2), spectral reading: exact one-loop CW of the inert decuplet against b tr G^2, tr G = 1 (w = 1)")
b_spec = 0.4365


def V_S(H, l0, lA, lB, lAB, mS2, Lam):
    ev = np.linalg.eigvalsh(M_portal(H, l0, lA, lB, lAB)) + mS2
    if ev.min() <= 0:
        return np.nan
    return 2.0 / (64 * np.pi ** 2) * np.sum(ev ** 2 * (np.log(ev / Lam ** 2) - 1.5))


def V_tot(H, pars, gam=0.0):
    G = H @ H.conj().T
    return b_spec * np.trace(G @ G).real + gam * np.trace(G).real ** 2 + V_S(H, *pars)


def margins(pars, gam=0.0, nrand=0):
    VD = V_tot(CONFIGS["D5"], pars, gam)
    out = {k: V_tot(H, pars, gam) - VD for k, H in CONFIGS.items() if k != "D5"}
    if nrand:
        worst = np.inf
        for _ in range(nrand):
            A = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
            v = V_tot(normalise_H(A + A.T), pars, gam) - VD
            if np.isfinite(v):
                worst = min(worst, v)
        out["random(min)"] = worst
    return out


def dm_mass2_min(l0, lA, lB, lAB, mS2):
    return np.linalg.eigvalsh(M_portal(CONFIGS["D5"], l0, lA, lB, lAB)).min() + mS2


def scan(Lam, pattern, gam=0.0, l0=0.0, label=""):
    """pattern: (pA, pB, pAB) magnitudes (DM signs: all negative). Scale s from 0.1 to 8; mS2 set so the lightest
    stabiliser-odd state at D5 has mass^2 = 0.05 w^2 (just above condensation) or 0.5 w^2."""
    print(f"  Lambda/w = {Lam}, gamma = {gam}, l0 = {l0}, pattern (|lA|,|lB|,|lAB|) = {pattern} {label}")
    for floor in (0.05, 0.5):
        first = None
        for s in np.linspace(0.1, 8.0, 159):
            lA, lB, lAB = (-s * pattern[0], -s * pattern[1], -s * pattern[2])
            base = np.linalg.eigvalsh(M_portal(CONFIGS["D5"], l0, lA, lB, lAB)).min()
            mS2 = max(0.0, floor - base)
            pars = (l0, lA, lB, lAB, mS2, Lam)
            mg = margins(pars, gam)
            vals = np.array(list(mg.values()))
            if np.all(np.isfinite(vals)) and np.all(vals > 0):
                mgr = margins(pars, gam, nrand=300)
                first = (s, mS2, mg, mgr["random(min)"])
                break
        if first is None:
            print(f"    floor {floor}: D5 never wins for s <= 8")
        else:
            s, mS2, mg, rmin = first
            print(f"    floor {floor}: D5 first wins at s = {s:.2f}  (|lA|,|lB|,|lAB|) = {tuple(np.round(s*np.array(pattern),2))},"
                  f" m_S^2 = {mS2:.2f} w^2;  margins " + ", ".join(f"{k} {v:+.4f}" for k, v in mg.items())
                  + f";  min over 300 random H {rmin:+.4f}")


for Lam in (10.0, 12.0):
    scan(Lam, (1.0, 1.0, 1.0))
    scan(Lam, (1.0, 0.5, 2.0))
    scan(Lam, (1.0, 0.5, 2.0), gam=0.25 * b_spec, label="(declared double trace b/4)")
    scan(Lam, (1.0, 0.7, 0.0), gam=0.5 * b_spec, label="(no (15,3) portal; declared double trace b/2)")

print("=" * 110)
print("P5b The small-field W-coefficients at the first winning points are printed for comparison:")
for Lam in (10.0,):
    for s, pat, gam in [(3.0, (1.0, 0.5, 2.0), 0.0)]:
        lA, lB, lAB = -s * pat[0], -s * pat[1], -s * pat[2]
        base = np.linalg.eigvalsh(M_portal(CONFIGS["D5"], 0.0, lA, lB, lAB)).min()
        mS2 = max(0.0, 0.05 - base)
        L = np.log(Lam ** 2 / mS2)
        K = L / (32 * np.pi ** 2)
        c1, c3, c13 = 9 * K * lA ** 2, 40 * K * lB ** 2, 1.5 * K * lAB ** 2
        print(f"  s={s}: m_S^2={mS2:.2f}, L=ln(Lam^2/m_S^2)={L:.2f}, K={K:.4f}: c1={c1:.3f}, c3={c3:.3f}, c13={c13:.3f};"
              f" window (i) {2*c1+c3-3*c13:+.3f}, (ii) {c3+3*c13-4*b_spec:+.3f}, (iii) {c1+c13-2*b_spec:+.3f},"
              f" (iv) {8*b_spec-(3*c1+c3+3*c13):+.3f}   [small-field expansion; |M|/m_S^2 not small here]")
print("=" * 110)
print("P6  Radial direction along D5 (the analogue of window condition (iv)): V(t) = -2 c2 t + (b+gamma) t^2 + V_S(t),")
print("    t = tr G = w^2, c2 fixed by dV/dt = 0 at t = 1. A vacuum at w = 1 needs c2 > 0 and d2V/dt2 > 0 there.")
print("    For each pattern: the portal-scale window [s_min, s_max] in which D5 wins at fixed norm AND the radial")
print("    curvature is positive, for gamma = 0, b/4, b/2, b, 2b (DM signs: all portals negative; DM floor 0.05 w^2).")


def radial(pars, gam):
    l0, lA, lB, lAB, mS2, Lam = pars
    HD = CONFIGS["D5"]
    def VS_t(t):
        return V_S(np.sqrt(t) * HD, l0, lA, lB, lAB, mS2, Lam)
    h = 1e-3
    d1 = (VS_t(1 + h) - VS_t(1 - h)) / (2 * h)
    d2 = (VS_t(1 + h) - 2 * VS_t(1.0) + VS_t(1 - h)) / h ** 2
    c2 = (b_spec + gam) + d1 / 2
    curv = 2 * (b_spec + gam) + d2
    return c2, curv


def window_scan(Lam, pattern, gam, signs=-1, floor=0.05):
    ok = []
    for s in np.linspace(0.1, 8.0, 159):
        lA, lB, lAB = (signs * s * pattern[0], signs * s * pattern[1], signs * s * pattern[2])
        base = np.linalg.eigvalsh(M_portal(CONFIGS["D5"], 0.0, lA, lB, lAB)).min()
        mS2 = max(0.0, floor - base)
        pars = (0.0, lA, lB, lAB, mS2, Lam)
        mg = np.array(list(margins(pars, gam).values()))
        if not (np.all(np.isfinite(mg)) and np.all(mg > 0)):
            continue
        c2, curv = radial(pars, gam)
        if c2 > 0 and curv > 0:
            ok.append(s)
    if not ok:
        return "empty"
    return f"[{min(ok):.2f}, {max(ok):.2f}] ({len(ok)} grid points)"


for Lam in (10.0, 12.0):
    for pattern in [(1.0, 1.0, 1.0), (1.0, 0.5, 2.0), (1.0, 0.7, 0.0)]:
        row = []
        for gfac in (0.0, 0.25, 0.5, 1.0, 2.0):
            row.append(f"gamma={gfac}b: {window_scan(Lam, pattern, gfac * b_spec)}")
        print(f"  Lambda/w={Lam}, pattern {pattern}: " + "; ".join(row))

print("  Sign check (exact CW is not even in the portals): same scans with all portals POSITIVE (not DM-compatible):")
for Lam in (10.0,):
    for pattern in [(1.0, 1.0, 1.0), (1.0, 0.5, 2.0)]:
        row = []
        for gfac in (0.0, 1.0):
            row.append(f"gamma={gfac}b: {window_scan(Lam, pattern, gfac * b_spec, signs=+1)}")
        print(f"  Lambda/w={Lam}, pattern {pattern}, positive portals: " + "; ".join(row))

print("  Loop-expansion parameter at a typical winning point (s = 2.75, pattern (1,1,1)): lambda^2 I / 16 pi^2 per channel:")
s = 2.75
for name, I in (("colour (I = 9)", 9.0), ("weak (I = 20)", 20.0), ("mixed (I = 6)", 6.0)):
    print(f"    {name}: {s**2 * I / (16 * np.pi ** 2):.3f}")
print("done")
