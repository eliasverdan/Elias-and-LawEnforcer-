"""Referee check of Screen L120. Independent build: Cl(10) gammas, the 16, so(10) channel Casimirs.
Does not import l120_check.py or casimir_check.py."""
import itertools
import numpy as np

rng = np.random.default_rng(777)
np.set_printoptions(linewidth=140, suppress=True)

# ---------------------------------------------------------------- Cl(10), the 16
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0.]]); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.])


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


gam = []
for k in range(5):
    gam.append(kron(*([sz] * k + [sx] + [s0] * (4 - k))))
    gam.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
for i in range(10):
    for j in range(10):
        ac = gam[i] @ gam[j] + gam[j] @ gam[i]
        assert np.allclose(ac, 2 * (i == j) * np.eye(32))
chi = kron(sz, sz, sz, sz, sz)
idx = np.where(np.diag(chi).real > 0)[0]
assert len(idx) == 16
Sig = {}
for i in range(10):
    for j in range(i + 1, 10):
        S = 0.25 * (gam[i] @ gam[j] - gam[j] @ gam[i])
        Sig[(i, j)] = S[np.ix_(idx, idx)]

I16 = np.eye(16)


def two(T):  # action on 16 x 16
    return np.kron(T, I16) + np.kron(I16, T)


def casimir(gens, lift):
    return -sum(lift(T) @ lift(T) for T in gens)


so6 = [Sig[(i, j)] for i in range(6) for j in range(i + 1, 6)]
so4 = [Sig[(i, j)] for i in range(6, 10) for j in range(i + 1, 10)]
allg = list(Sig.values())
plus = [Sig[(6, 7)] + Sig[(8, 9)], Sig[(6, 8)] - Sig[(7, 9)], Sig[(6, 9)] + Sig[(7, 8)]]
minus = [Sig[(6, 7)] - Sig[(8, 9)], Sig[(6, 8)] + Sig[(7, 9)], Sig[(6, 9)] - Sig[(7, 8)]]

# single-particle check: 16 = (4,2,1) + (4b,1,2); vector normalisation
one = lambda T: T
c6_1, cP_1, cM_1, ct_1 = (casimir(g, one) for g in (so6, plus, minus, allg))
print("0. On the 16: C_tot =", np.unique(np.round(np.diag(ct_1).real, 6)), " C6 =", np.unique(np.round(np.linalg.eigvalsh(c6_1), 6)),
      " C_+ =", np.unique(np.round(np.linalg.eigvalsh(cP_1), 6)), " C_- =", np.unique(np.round(np.linalg.eigvalsh(cM_1), 6)))
assert np.allclose(casimir(so4, one), (cP_1 + cM_1) / 2)
# vector 10 -> 9 check: -sum M_ij^2 on the vector
Cv = np.zeros((10, 10))
for i in range(10):
    for j in range(i + 1, 10):
        M = np.zeros((10, 10)); M[i, j] = 1; M[j, i] = -1
        Cv -= M @ M
print("   vector 10: C_tot =", np.unique(np.diag(Cv)), "(normalisation: 10 -> 9)")

C6, CA, CB, CT = (casimir(g, two) for g in (so6, plus, minus, allg))
CP = CT - C6 - (CA + CB) / 2
SW = np.zeros((256, 256))
for a in range(16):
    for b in range(16):
        SW[a * 16 + b, b * 16 + a] = 1
Psym, Pasym = (np.eye(256) + SW) / 2, (np.eye(256) - SW) / 2


def content(P, CLop, CRop):
    """joint spectrum of (C6, C_L, C_R, Cp, C_tot) on the range of P."""
    ops = [C6, CLop, CRop, CP, CT]
    H = sum(c * o for c, o in zip(rng.normal(size=5), ops))
    H = (H + H.conj().T) / 2
    w, V = np.linalg.eigh(P @ H @ P + 1e3 * (np.eye(256) - P))
    keep = w < 500
    V = V[:, keep]
    out = {}
    for k in range(V.shape[1]):
        v = V[:, k]
        vals = tuple(int(round((v.conj() @ o @ v).real)) for o in ops)
        res = max(np.linalg.norm(o @ v - val * v) for o, val in zip(ops, vals))
        assert res < 1e-6, res
        out[vals] = out.get(vals, 0) + 1
    return out


# fix L/R label: R is the so(4) half under which the C6 = 9, triplet multiplet is called (10,1,3); the Sym^2 content is
# L<->R symmetric, so the label is a convention. Call "plus" = L.
print("\n1. PS content, vectors (C6, C_L, C_R, Cp | C_tot): multiplicity")
names = {(5, 0, 0, 4): "(6,1,1)_10", (0, 3, 3, 6): "(1,2,2)_10", (5, 0, 0, 20): "(6,1,1)_126", (8, 3, 3, 14): "(15,2,2)_126",
         (9, 0, 8, 12): "(10,1,3)/(10b..)", (9, 8, 0, 12): "(10b,3,1)/(10..)", (0, 3, 3, 18): "(1,2,2)_120",
         (8, 3, 3, 10): "(15,2,2)_120", (5, 0, 8, 12): "(6,1,3)_120", (5, 8, 0, 12): "(6,3,1)_120",
         (9, 0, 0, 12): "(10,1,1)+(10b,1,1)_120"}
for lab, P in (("Sym^2(16)", Psym), ("Lambda^2(16)", Pasym)):
    c = content(P, CA, CB)
    print(f"  {lab}: total dim {sum(c.values())}")
    for k in sorted(c):
        print(f"     {k[:4]} | {k[4]:3d} : dim {c[k]:3d}   {names.get(k[:4], '??')}")

# ---------------------------------------------------------------- 2. family (anti)symmetry of the Dirac term
print("\n2. Dirac term with family matrix K in Sym^2(16 x C^3): Cp on the (1,2,2) and (15,2,2) components")
# single-particle projectors on the two PS halves of the 16
wL = np.linalg.eigvalsh(cP_1)
PL1 = cP_1.real / 3.0  # C_+ = 3 on (4,2,1), 0 on (4b,1,2)
PL1 = (PL1 + PL1.T) / 2 if np.allclose(cP_1.imag, 0) else cP_1 / 3.0
PR1 = np.eye(16) - PL1
assert np.allclose(PL1 @ PL1, PL1) and round(np.trace(PL1).real) == 8


def proj(op, val, others):
    """spectral projector of a Hermitian op (integer spectrum) onto eigenvalue val."""
    w, V = np.linalg.eigh((op + op.conj().T) / 2)
    sel = np.abs(w - val) < 1e-6
    return V[:, sel] @ V[:, sel].conj().T


P_c0, P_c8 = proj(C6, 0, None), proj(C6, 8, None)
PLR = np.kron(PL1, PR1)
worst = 0.0
rows = []
for trial in range(400):
    x = PLR @ (rng.normal(size=256) + 1j * rng.normal(size=256))        # l (x) r, generic
    K = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    if trial % 4 == 1:
        K = K + K.T
    if trial % 4 == 2:
        K = K - K.T
    if trial % 4 == 3:
        t = rng.random(); A_ = K - K.T; S_ = K + K.T
        K = np.sqrt(t) * A_ / np.linalg.norm(A_) + np.sqrt(1 - t) * S_ / np.linalg.norm(S_)
    a = np.linalg.norm((K - K.T) / 2) ** 2 / np.linalg.norm(K) ** 2
    for P, base, slope, nm in ((P_c0, 6, 12, "(1,2,2)"), (P_c8, 14, -4, "(15,2,2)")):
        y = P @ x
        v = np.outer(y, K.reshape(-1)) + np.outer(SW @ y, K.T.reshape(-1))   # (256, 9): symmetrised over the two copies of 16 x C^3
        fsw = lambda M: M.reshape(256, 3, 3).transpose(0, 2, 1).reshape(256, 9)   # family swap
        assert np.allclose(SW @ fsw(v), v)                                     # symmetric under the full swap
        nv = np.linalg.norm(v)
        val = np.vdot(v, CP @ v).real / nv ** 2
        worst = max(worst, abs(val - (base + slope * a)))
        vs = Psym @ v; va = Pasym @ v
        if np.linalg.norm(vs) > 1e-9:
            worst = max(worst, np.linalg.norm(CP @ vs - base * vs) / np.linalg.norm(vs))
        if np.linalg.norm(va) > 1e-9:
            worst = max(worst, np.linalg.norm(CP @ va - (base + slope) * va) / np.linalg.norm(va))
        worst = max(worst, np.linalg.norm(fsw(vs) - vs) / nv, np.linalg.norm(fsw(va) + va) / nv)
        worst = max(worst, abs(np.linalg.norm(va) ** 2 / nv ** 2 - a))
print(f"   400 random (x, K): <Cp> = 6 + 12 a on (1,2,2), 14 - 4 a on (15,2,2); Sym^2(16) part family-symmetric with Cp 6 / 14,")
print(f"   Lambda^2(16) part family-antisymmetric with Cp 18 / 10; norm fraction of the Lambda^2 part = a. Worst deviation {worst:.2e}")
# basis dependence: common U keeps a, independent U_L, U_R do not
K = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); K = K - K.T
U, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
V, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
af = lambda M: np.linalg.norm((M - M.T) / 2) ** 2 / np.linalg.norm(M) ** 2
print(f"   antisymmetric K: a = {af(K):.3f}; after common U K U^T: {af(U @ K @ U.T):.3f}; after independent U K V^T: {af(U @ K @ V.T):.3f}")
print(f"   singular values, K: {np.round(np.linalg.svd(K, compute_uv=False), 4)}; U K V^T: {np.round(np.linalg.svd(U @ K @ V.T, compute_uv=False), 4)}")

# ---------------------------------------------------------------- 3. feasible sets
print("\n3. Feasible sets")
DEC, LDEC = np.array([9, 0, 8, 12.]), np.array([9, 8, 0, 12.])
S10, S126 = np.array([5, 0, 0, 4.]), np.array([5, 0, 0, 20.])
S613, T1011 = np.array([5, 0, 8, 12.]), np.array([9, 0, 0, 12.])
A, B, C, D = np.array([0, 3, 3, 6.]), np.array([0, 3, 3, 18.]), np.array([8, 3, 3, 14.]), np.array([8, 3, 3, 10.])


def ordering(w): return w @ DEC < w @ S10 and w @ DEC < w @ S126
def iv_brief(w): return min(w @ A, w @ B) < min(w @ C, w @ D)
def iv_pairwise(w): return w @ A < w @ C and w @ B < w @ D          # each (15,2,2) above the (1,2,2) of its own family part
def iv_all(w): return max(w @ A, w @ B) < min(w @ C, w @ D)         # every (1,2,2) below every (15,2,2)
def iv_120only(w): return w @ B < w @ D                             # referee A's (b): the 120 pair alone
def hand(w):
    a6, aR, ap = -w[0], -w[2], -w[3]
    return 2 * a6 < ap < aR + a6 / 2


grid = [0, 0.25, 0.5, 1, 2, 3, 4, 8]
n = bad = feas = 0
low = {}
strict613 = tie613 = 0
ldec_fail = 0
alt = {"pairwise": 0, "all": 0, "120only": 0}
for mags in itertools.product(grid, repeat=4):
    for sgn in (+1, -1):
        w = sgn * np.array(mags, float)
        n += 1
        f = ordering(w) and iv_brief(w)
        if sgn > 0:
            bad += f
            for k, fn in (("pairwise", iv_pairwise), ("all", iv_all), ("120only", iv_120only)):
                bad += ordering(w) and fn(w)
            continue
        bad += f != hand(w)
        alt["pairwise"] += ordering(w) and iv_pairwise(w)
        alt["all"] += ordering(w) and iv_all(w)
        alt["120only"] += ordering(w) and iv_120only(w)
        if f:
            feas += 1
            m = {"A": w @ A, "B": w @ B, "C": w @ C, "D": w @ D}
            l = min(m, key=m.get); low[l] = low.get(l, 0) + 1
            assert m["B"] < min(m["A"], m["C"], m["D"])
            assert -w[2] > 0.75 * -w[3]
            strict613 += w @ DEC < w @ S613; tie613 += w @ DEC == w @ S613
            assert w @ DEC < w @ T1011
            ldec_fail += not (w @ LDEC < w @ S10 and w @ LDEC < w @ S126)
print(f"  multiplet reading, exact grid {grid}^4 x 2 signs ({n} points, zeros included): mismatches with hand set / feasible w >= 0: {bad}")
print(f"   feasible (w <= 0): {feas}; lightest Dirac: {low}; decuplet strictly below (10,1,1)_120 on all; below (6,1,3)_120 strictly on {strict613},"
      f" tie on {tie613} (the a6 = 0 points)")
print(f"   of the feasible points, L-decuplet NOT below both sextets on {ldec_fail} (needs |wp| < |wL| + |w6|/2 as well)")
print(f"   other definitions of (iv), w <= 0, with ordering: pairwise (C>A and D>B): {alt['pairwise']}; every (1,2,2) below every (15,2,2):"
      f" {alt['all']}; 120 pair only (D>B): {alt['120only']}")
# random, wide
N = 300000
mag = 10 ** rng.uniform(-3, 3, size=(N, 4)) * (rng.random((N, 4)) > 0.2)
mm = 0; mn = 9.0
for w in -mag:
    f = ordering(w) and iv_brief(w); mm += f != hand(w)
    if f: mn = min(mn, w[2] / w[3])
pos = sum(ordering(w) for w in mag)
print(f"  random 3e5 per orthant: hand mismatches {mm}; ordering right for w >= 0: {pos}; inf |wR|/|wp| seen {mn:.4f} (bound 3/4, not attained)")
# 120-only definition: feasible set a6 < ap < aR + a6/2 ?
mm2 = sum((ordering(w) and iv_120only(w)) != (-w[0] < -w[3] < -w[2] - w[0] / 2) for w in -mag[:100000])
print(f"  120-pair-only (iv): feasible set |w6| < |wp| < |wR| + |w6|/2, mismatches {mm2}; B is then still the lighter (1,2,2) (B - A = 12 wp < 0)")

print("  fixed-matrix reading")
fr = [0, 1 / 3, 0.5, 2 / 3, 1]
agrid = [0, 0.5, 1, 2, 4, 9, 40]
bad2 = cnt = 0; minr = 9; mina1 = 9; minrat = 9
for a1 in fr + [0.4, 0.34]:
    for a15 in fr + [0.51, 0.9]:
        c1 = np.array([0, 3, 3, 6 + 12 * a1]); c15 = np.array([8, 3, 3, 14 - 4 * a15])
        for mags in itertools.product(agrid, repeat=4):
            for sgn in (1, -1):
                w = sgn * np.array(mags, float)
                f = ordering(w) and (w @ c1 < w @ c15)
                if sgn > 0:
                    bad2 += f; continue
                a6, aR, ap = mags[0], mags[2], mags[3]
                kap = 12 * a1 + 4 * a15 - 8
                h = kap > 1e-12 and ap * kap > 8 * a6 + 1e-12 and ap < aR + a6 / 2
                # exact comparisons: guard float noise at a1 = 1/3, 2/3
                f = ordering(w) and (w @ c15 - w @ c1 > 1e-12)
                bad2 += f != h
                if f:
                    cnt += 1; minr = min(minr, aR / ap); mina1 = min(mina1, a1)
                    if a1 <= 0.5: minrat = min(minrat, ap / a6 if a6 > 0 else 9); assert a15 > 0.5
print(f"   grid with zeros and a in {{0,1/3,1/2,2/3,1,...}}: mismatches/w>=0 feasible: {bad2}; feasible {cnt}; min |wR|/|wp| {minr:.3f} (>1/2);"
      f" min a1 {mina1:.3f} (>1/3); with a1 <= 1/2: a15 > 1/2 always, min |wp|/|w6| {minrat:.3f} (>4)")
# a one-field sextet (compression between S10 and S126, fraction s in the 126): Cp = 4 + 16 s
print("   if the sextet is ALSO one fixed field, Cp(sextet) = 4 + 16 s: the upper bound becomes (16 s - 8)|wp| < 4|w6| + 8|wR|;")
for s in (0, 0.5, 1):
    Sx = np.array([5, 0, 0, 4 + 16 * s]); w = -np.array([0.1, 0, 0.0, 1.0])
    print(f"     s = {s}: w = (-0.1,0,0,-1): decuplet - sextet = {w @ (DEC - Sx):+.1f}  (R-only record sextet is s = 1/2: no upper bound, w_R may vanish)")

# ---------------------------------------------------------------- 4. antisymmetric doublet
print("\n4. Family-antisymmetric doublet")
worst = 0
for _ in range(20000):
    X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    W1, W15 = X - X.T, Y - Y.T
    for t in (1.0, -3.0):
        for vu in (1.0, 0.3 + 0.2j):      # up and down columns share the family matrix
            s = np.linalg.svd(vu * (W1 + t * W15), compute_uv=False)
            worst = max(worst, s[2] / s[0], (s[0] - s[1]) / s[0])
print(f"   K = 1 x W1 + T15 x W15 (T15 = 1 on quarks, -3 on leptons), W antisymmetric: (m, m, 0) to {worst:.1e}")
# independent antisymmetric matrices per column (two bidoublets in Lambda^2(C^3), different vevs up/down): still antisymmetric
# mixing with a symmetric part eps:
for eps in (0.0, 0.01, 0.1, 0.5):
    r = []
    for _ in range(2000):
        X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)); Y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        Wa = X - X.T; Ws = Y + Y.T
        M = Wa / np.linalg.norm(Wa) + eps * Ws / np.linalg.norm(Ws)
        s = np.linalg.svd(M, compute_uv=False); r.append(s[1] / s[0])
    print(f"   symmetric admixture eps = {eps}: min m2/m3 over 2000 samples = {min(r):.3f}, median {np.median(r):.3f}  (data m_c/m_t ~ 0.004)")
# best case: how small can m2/m3 get at given antisymmetric fraction a?  rank-one u v^T has a = (1-|<u,v>|^2)/2
print("   rank-one y u v^T: a = (1 - |u^dag v|^2)/2 <= 1/2, check:", end=" ")
mx = 0; dev = 0
for _ in range(5000):
    u = rng.normal(size=3) + 1j * rng.normal(size=3); u /= np.linalg.norm(u)
    v = rng.normal(size=3) + 1j * rng.normal(size=3); v /= np.linalg.norm(v)
    a = af(np.outer(u, v)); dev = max(dev, abs(a - (1 - abs(np.vdot(u, v)) ** 2) / 2)); mx = max(mx, a)
print(f"max dev {dev:.1e}, max a {mx:.4f}")
# general bound: a <= 1/2 (1 + (s2^2 - ... )) ; largest a for singular values (1, r, 0)?
for r_ in (0.0, 0.004, 0.1, 1.0):
    best = 0
    for _ in range(4000):
        U, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        V, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        best = max(best, af(U @ np.diag([1, r_, 0]) @ V.T))
    print(f"   singular values (1,{r_},0): largest a found by random search {best:.3f}; exact max (1+r)^2/(2(1+r^2)) = {(1 + r_) ** 2 / (2 * (1 + r_ ** 2)):.3f}")

# ---------------------------------------------------------------- 5. named directions
print("\n5. Named weight directions")
print("   C_tot = C6 + (C_L + C_R)/2 + Cp, so the SO(10)-symmetric direction is (1,1/2,1/2,1), NOT (1,1,1,1).")
for nm, w in (("-(1,1/2,1/2,1) SO(10)-symmetric", -np.array([1, .5, .5, 1.])), ("+(1,1/2,1/2,1)", np.array([1, .5, .5, 1.])),
              ("-(1,1,1,1) (NOTE script)", -np.ones(4)), ("-(1,1/2,1/2,0) PS gauge", -np.array([1, .5, .5, 0])),
              ("+(1,1/2,1/2,0) PS gauge", np.array([1, .5, .5, 0])), ("(1,1/2,1/2,-1) Killing-signed fibre", np.array([1, .5, .5, -1.])),
              ("(-1,-1/2,-1/2,+1) Killing-signed, flipped", np.array([-1, -.5, -.5, 1.])), ("(-1,-1,-1,-1.2) referee A (b)", np.array([-1, -1, -1, -1.2])),
              ("(-1,-3,-3,-2.5) NOTE example", np.array([-1, -3, -3, -2.5]))):
    m = {"A": w @ A, "B": w @ B, "C": w @ C, "D": w @ D}
    print(f"   {nm:44s} ordering {str(ordering(w)):5s} dec-S10 {w @ (DEC - S10):+6.1f} dec-S126 {w @ (DEC - S126):+6.1f} | (iv) brief {str(iv_brief(w)):5s}"
          f" 120-only {str(iv_120only(w)):5s} lightest {min(m, key=m.get)}")
# PS gauge direction with arbitrary PS couplings (x, y, z, 0) and arbitrary boost weight b, both readings
cnt = 0
for _ in range(200000):
    x, y, z = 10 ** rng.uniform(-2, 2, 3); b = rng.normal() * 10 ** rng.uniform(-2, 2); sgn = rng.choice([-1, 1])
    w = np.array([sgn * x, sgn * y, sgn * z, 0.0])
    cnt += ordering(w) and iv_brief(w)
print(f"   any one-signed compact weights with wp = 0 (2e5 samples): both right {cnt}")
cnt = cntf = 0
for b in np.linspace(-50, 50, 20001):
    for sgn in (1, -1):
        w = np.array([sgn, sgn / 2, sgn / 2, b])
        cnt += ordering(w) and iv_brief(w)
        for a1, a15 in ((1, 1), (0.5, 1), (1, 0), (0, 0)):
            cntf += ordering(w) and (w @ np.array([8, 0, 0, 8 - 4 * a15 - 12 * a1]) > 0)
print(f"   s(1,1/2,1/2,0) + b(0,0,0,1), b in [-50,50] step 0.005, both signs s: both right, multiplet {cnt}, fixed-matrix corners {cntf}")

# ---------------------------------------------------------------- 6. monotone f
print("\n6. Monotone non-linear f (non-increasing in each argument): f = -sum_i c_i x_i^p_i - cross terms")
viol = feasn = 0
for _ in range(100000):
    c = 10 ** rng.uniform(-3, 2, 4) * (rng.random(4) > 0.2); p = rng.uniform(0.2, 3, 4)
    q = 10 ** rng.uniform(-3, 1, 6) * (rng.random(6) > 0.5)
    def f(x):
        val = -(c * x ** p).sum()
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        return val - sum(qq * x[i] * x[j] for qq, (i, j) in zip(q, pairs))
    fa, fb, fc, fd = f(A), f(B), f(C), f(D)
    ok_iv = min(fa, fb) < min(fc, fd)
    if ok_iv:
        viol += not (fb < fa and fb < fc and fb < fd)
        feasn += f(DEC) < min(f(S10), f(S126))
    assert fb <= fa and fc <= fa and fd <= fa
# non-decreasing: ordering never right
viol2 = 0
for _ in range(100000):
    c = 10 ** rng.uniform(-3, 2, 4) * (rng.random(4) > 0.2); p = rng.uniform(0.2, 3, 4)
    g = lambda x: (c * x ** p).sum()
    viol2 += g(DEC) < g(S10)
print(f"   1e5 random non-increasing f: whenever (iv) holds B is the strict lightest: violations {viol}; both right in {feasn} cases")
print(f"   1e5 random non-decreasing f: decuplet strictly below S10: {viol2}")
