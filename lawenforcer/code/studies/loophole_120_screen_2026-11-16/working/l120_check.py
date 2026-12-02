"""Screen L120: one-signed channel weights on the three-family menu. See ../BRIEF.txt."""
import itertools
import numpy as np

rng = np.random.default_rng(20261116)

DEC, LDEC = np.array([9, 0, 8, 12.]), np.array([9, 8, 0, 12.])
S10, S126, S613 = np.array([5, 0, 0, 4.]), np.array([5, 0, 0, 20.]), np.array([5, 0, 8, 12.])
A, B = np.array([0, 3, 3, 6.]), np.array([0, 3, 3, 18.])
C, D = np.array([8, 3, 3, 14.]), np.array([8, 3, 3, 10.])
DIRAC = {"A (1,2,2)xSym2": A, "B (1,2,2)xLam2": B, "C (15,2,2)xSym2": C, "D (15,2,2)xLam2": D}


def ordering(w):
    return w @ DEC < w @ S10 and w @ DEC < w @ S126


def iv(w):
    m = {k: w @ v for k, v in DIRAC.items()}
    low1 = min(m["A (1,2,2)xSym2"], m["B (1,2,2)xLam2"])
    return low1 < m["C (15,2,2)xSym2"] and low1 < m["D (15,2,2)xLam2"]


def lightest(w):
    m = {k: w @ v for k, v in DIRAC.items()}
    return min(m, key=m.get)


def hand(w):
    """Hand inequalities for w <= 0: 2|w1| < |w4| < |w3| + |w1|/2."""
    a1, a3, a4 = abs(w[0]), abs(w[2]), abs(w[3])
    return 2 * a1 < a4 < a3 + a1 / 2


print("1. Feasible one-signed weights, 4e5 samples per orthant (log-uniform magnitudes, zeros allowed)")
N = 400000
for sign, name in ((+1, "non-negative"), (-1, "non-positive")):
    mag = 10 ** rng.uniform(-3, 3, size=(N, 4)) * (rng.random((N, 4)) > 0.15)
    W = sign * mag
    feas = np.array([ordering(w) and iv(w) for w in W])
    ordr = np.array([ordering(w) for w in W])
    print(f"  {name}: ordering right {ordr.sum()}, both right {feas.sum()}")
    if sign < 0:
        h = np.array([hand(w) for w in W])
        print(f"    hand inequalities agree with direct test on all samples: {bool((h == feas).all())}")
        lows = {}
        for w in W[feas]:
            lows[lightest(w)] = lows.get(lightest(w), 0) + 1
        print(f"    lightest Dirac multiplet on the feasible set: {lows}")
        Wf = W[feas]
        print(f"    max w_R on feasible set: {Wf[:, 2].max():.3e} (strictly negative: {bool((Wf[:, 2] < 0).all())})")
        print(f"    max w_boost on feasible set: {Wf[:, 3].max():.3e} (strictly negative: {bool((Wf[:, 3] < 0).all())})")
        print(f"    min |w_R|/|w_boost| on feasible set: {(Wf[:, 2] / Wf[:, 3]).min():.4f}  (hand bound: > 3/4)")
        # other Majorana multiplets of the three-family menu
        ok = all(w @ DEC <= w @ S613 for w in Wf)
        print(f"    decuplet not above the (6,1,3) of the 120 on the feasible set: {ok}")

print()
print("   Example w = (-1,-3,-3,-2.5):")
w = np.array([-1, -3, -3, -2.5])
print("    dec - S10 =", w @ (DEC - S10), " dec - S126 =", w @ (DEC - S126),
      " C - B =", w @ (C - B), " D - B =", w @ (D - B), " A - B =", w @ (A - B))

print()
print("2. Gauge-loop direction (1,1/2,1/2,0) with either overall sign, plus a boost weight b:")
for s, b in itertools.product((+1, -1), (-3, -1, 0, 1, 3)):
    w = np.array([s * 1, s * .5, s * .5, b])
    print(f"    sign {s:+d}, b {b:+d}: ordering {ordering(w)}, (iv) {iv(w)}, lightest Dirac {lightest(w)}")

print()
print("3. Fermion masses from a family-antisymmetric doublet")
worst = 0.0
for _ in range(20000):
    X = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    W1, W15 = X - X.T, (lambda Y: Y - Y.T)(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    for t in (1.0, -3.0):  # T15 eigenvalue on quarks and on leptons, up to normalisation
        s = np.linalg.svd(W1 + t * W15, compute_uv=False)
        worst = max(worst, s[2] / s[0], abs(s[0] - s[1]) / s[0])
print(f"   K = 1 x W1 + T15 x W15, W1 and W15 antisymmetric: every colour block has singular values (m, m, 0);")
print(f"   largest relative deviation over 20000 random pairs, quark and lepton blocks: {worst:.2e}")
print("   So m_t = m_c and m_u = 0 at tree level (data: m_c/m_t ~ 0.004 at m_Z).")

print()
print("4. Outside the brief: the fixed-matrix reading (one doublet field per channel, family matrix Y = Y_s + Y_a)")
print("   Cp is then a compression: Cp(1,2,2) = 6 + 12 a1, Cp(15,2,2) = 14 - 4 a15, a = antisymmetric fraction of Y.")
N = 400000
mag = 10 ** rng.uniform(-3, 3, size=(N, 4)) * (rng.random((N, 4)) > 0.15)
a1, a15 = rng.random(N), rng.random(N)
for sign, name in ((+1, "non-negative"), (-1, "non-positive")):
    W = sign * mag
    ordr = (W @ (DEC - S10) < 0) & (W @ (DEC - S126) < 0)
    ivm = 8 * W[:, 0] + W[:, 3] * (8 - 4 * a15 - 12 * a1) > 0
    both = ordr & ivm
    print(f"  {name}: both right {both.sum()}")
    if sign < 0:
        kappa = 12 * a1 + 4 * a15 - 8
        hand2 = (kappa > 0) & (np.abs(W[:, 3]) * kappa > 8 * np.abs(W[:, 0])) & \
                (np.abs(W[:, 3]) < np.abs(W[:, 2]) + np.abs(W[:, 0]) / 2)
        print(f"    hand inequalities agree: {bool((hand2 == both).all())}")
        print(f"    min of 12 a1 + 4 a15 - 8 on feasible set: {kappa[both].min():.4f} (hand: > 0); min a1: {a1[both].min():.4f} (hand: > 1/3)")
        print(f"    min |w_R|/|w_boost|: {(W[both, 2] / W[both, 3]).min():.4f} (hand: > 1/2); w_boost strictly negative: {bool((W[both, 3] < 0).all())}")
print("   Rank-one Yukawa y u v^T: antisymmetric fraction (1 - |<u,v>|^2)/2 <= 1/2; check on 1e4 random pairs:")
mx = 0.0
for _ in range(10000):
    u = rng.normal(size=3) + 1j * rng.normal(size=3); u /= np.linalg.norm(u)
    v = rng.normal(size=3) + 1j * rng.normal(size=3); v /= np.linalg.norm(v)
    Y = np.outer(u, v)
    fa = np.linalg.norm((Y - Y.T) / 2) ** 2
    assert abs(fa - (1 - abs(np.vdot(u, v)) ** 2) / 2) < 1e-12
    mx = max(mx, fa)
print(f"    formula holds; largest fraction seen {mx:.4f}")
print("   So with a top-dominated light doublet (a1 <= 1/2) the condition needs a15 > 1/2.")
# Corrected after the referee (S3, S5): the SO(10)-symmetric direction is (1,1/2,1/2,1), since
# C_tot = C6 + (C_L + C_R)/2 + Cp; and the other Majorana multiplets of the 120 are tested.
print()
print("5. Added after the referee read")
w = -np.array([1, .5, .5, 1.])
print(f"   SO(10)-symmetric weights -(1,1/2,1/2,1): dec - S126 = {w @ (DEC - S126):+.1f} (tie), ordering {ordering(w)},"
      f" (iv) {iv(w)}, lightest Dirac {lightest(w)}; fixed-matrix (iv) needs kappa > 8, impossible.")
T1011 = np.array([9, 0, 0, 12.])
mag = 10 ** rng.uniform(-3, 3, size=(200000, 4)) * (rng.random((200000, 4)) > 0.15)
Wf = np.array([w for w in -mag if ordering(w) and iv(w)])
print(f"   On {len(Wf)} feasible non-positive samples: decuplet strictly below the (10,1,1) of the 120: "
      f"{bool((Wf @ (DEC - T1011) < 0).all())}; strictly below the (6,1,3) of the 120 iff w6 < 0: "
      f"{bool(((Wf @ (DEC - S613) < 0) == (Wf[:, 0] < 0)).all())} (ties at w6 = 0: {int((Wf[:, 0] == 0).sum())}).")
print(f"   L-decuplet below both sextets iff |wp| < |wL| + |w6|/2: "
      f"{bool((((Wf @ (LDEC - S10) < 0) & (Wf @ (LDEC - S126) < 0)) == (np.abs(Wf[:, 3]) < np.abs(Wf[:, 1]) + np.abs(Wf[:, 0]) / 2)).all())}")
print("   Fixed-matrix reading with a one-field sextet of Cp = 4 + 16 s: ordering reads (16 s - 8)|wp| < 4|w6| + 8|wR|;")
for sfrac in (0.5, 0.75, 1.0):
    cs = np.array([5, 0, 0, 4 + 16 * sfrac])
    lhs = (-mag) @ (DEC - cs) < 0
    rhs = (16 * sfrac - 8) * mag[:, 3] < 4 * mag[:, 0] + 8 * mag[:, 2]
    print(f"    s = {sfrac}: hand form agrees on all samples: {bool((lhs == rhs).all())}")
