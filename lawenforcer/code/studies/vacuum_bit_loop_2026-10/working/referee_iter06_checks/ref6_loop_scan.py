"""Referee check for ITER_06 card I6-05, part 2: can the leading-log one loop of the two currents open the gamma = 0
window at all (any magnitude)?

Tree: V4 = b|G|^2 - c1|G15|^2 - c3|G13|^2 (c13 = d = gamma = 0), couplings in units of b.
One loop (leading log, EFT below the heavy mass): V4 -> V4 - (L/32 pi^2) Tr[(d^2 V4)^2] (canonical fields; ref6_loop.py
checks the normalisation on O(72)). With x = b L/(32 pi^2), every gap of D5 against a competitor state Z is
    gap_Z / b = g_tree,Z(c1, c3) + x * s_Z(c1, c3),   s_Z = Tr M^4(D5) - Tr M^4(Z) per unit b^2,
and boundedness at D5 is Q(D5)/b = 1 - (3c1 + c3)/8 - x Tr M^4(D5)/b^2.
A window needs every gap > 0 and Q(D5) > 0 (necessary conditions; competitors: E, S-decuplet (two representatives),
rank-two colour T, E2, colour-rank-4 decuplet, spread point). The scan covers c1, c3 in [0, 8] and x in [0, 0.3].
Also: the same scan with a TREE (15,1,3) at ratio r (control: the ITER_05 window must reappear at x = 0).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402

T0 = time.time()
checks = []


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def gellmann(n):
    mats = []
    for j in range(n):
        for k in range(j + 1, n):
            m = np.zeros((n, n), complex); m[j, k] = m[k, j] = 1; mats.append(m)
            m = np.zeros((n, n), complex); m[j, k] = -1j; m[k, j] = 1j; mats.append(m)
    for l in range(1, n):
        m = np.zeros((n, n), complex)
        m[:l, :l] = np.eye(l); m[l, l] = -l
        mats.append(m * np.sqrt(2 / (l * (l + 1))))
    return mats


L4, L2 = gellmann(4), gellmann(2)
X11 = [np.eye(8, dtype=complex) / np.sqrt(8)]
X15 = [np.kron(T, np.eye(2)) / 2 for T in L4]
X13 = [np.kron(np.eye(4), s) / np.sqrt(8) for s in L2]
X153 = [np.kron(T, s) / 2 for T in L4 for s in L2]
Bs = []
for i in range(8):
    for j in range(i, 8):
        m = np.zeros((8, 8), complex)
        if i == j:
            m[i, i] = 1
        else:
            m[i, j] = m[j, i] = 1 / np.sqrt(2)
        Bs.append(m)
NB = len(Bs)
Nr = 2 * NB


def phi_of(H):
    z = np.array([np.trace(B.conj().T @ H) for B in Bs])
    return np.sqrt(2) * np.concatenate([z.real, z.imag])


def Amat(X):
    C = np.array([[np.trace(Bk.conj().T @ X @ Bl) for Bl in Bs] for Bk in Bs])
    return 0.5 * np.block([[C.real, -C.imag], [C.imag, C.real]])


pieces = {"1": [Amat(X) for X in X11], "15": [Amat(X) for X in X15], "3": [Amat(X) for X in X13],
          "153": [Amat(X) for X in X153]}


def hess(phi, As):
    h = np.zeros((Nr, Nr))
    for A in As:
        v = A @ phi
        h += 8 * np.outer(v, v) + 4 * (phi @ v) * A
    return h


def ket(a, al):
    v = np.zeros(8, complex)
    v[2 * a + al] = 1
    return v


def sym_from(vs, ws):
    H = sum(w * np.outer(v, v) for v, w in zip(vs, ws))
    return H / np.sqrt(np.trace(H @ H.conj().T).real)


e4 = np.eye(4)
sx = np.array([[0, 1], [1, 0]], complex)
states = {
    "D5": sym_from([ket(3, 0)], [1]),
    "E": sym_from([(ket(0, 0) + ket(1, 1)) / np.sqrt(2)], [1]),
    "S-dec(I)": np.kron(np.outer(e4[3], e4[3]), np.eye(2) / np.sqrt(2)).astype(complex),
    "S-dec(sx)": np.kron(np.outer(e4[3], e4[3]), sx / np.sqrt(2)).astype(complex),
    "T": np.kron((np.outer(e4[0], e4[0]) + np.outer(e4[1], e4[1])) / np.sqrt(2), np.outer([1, 0], [1, 0])).astype(complex),
    "E2": sym_from([(ket(0, 0) + ket(1, 1)) / np.sqrt(2), (ket(2, 0) + ket(3, 1)) / np.sqrt(2)], [1, 1]),
    "col4": np.kron(e4 / 2, np.outer([1, 0], [1, 0])).astype(complex),
    "spread": np.eye(8, dtype=complex) / np.sqrt(8),
}
# purity triples (t = 1) for the tree values
trip = {}
Tt = {}
for nm, H in states.items():
    assert np.allclose(H, H.T)
    G = H @ H.conj().T
    r4 = G.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', r4)
    rB = np.einsum('iaib->ab', r4)
    trip[nm] = (np.trace(G @ G).real, np.trace(rA @ rA).real, np.trace(rB @ rB).real)
    p = phi_of(H)
    hs = {k: hess(p, v) for k, v in pieces.items()}
    hs["G"] = hs["1"] + hs["15"] + hs["3"] + hs["153"]
    Tt[nm] = {(x, y): float(np.sum(hs[x] * hs[y])) for x in hs for y in hs}
print("states (q, pA, pB):", {k: tuple(round(v, 3) for v in t) for k, t in trip.items()})
# run-1 note: S-dec(I) and S-dec(sx) are SU(2)_R-conjugate (U U^T = i sigma_x for U = exp(i pi/4 sigma_x)), so equal
# values are expected; the run-1 check was ill-posed. Genuine non-G test: same G, different PS orbits.
v1, v2 = ket(0, 0), ket(1, 1)
Ha = (np.outer(v1, v1) + np.outer(v2, v2)) / np.sqrt(2)
Hb = (np.outer(v1, v2) + np.outer(v2, v1)) / np.sqrt(2)
check("same G = H H^+ for the two test matrices", np.allclose(Ha @ Ha.conj().T, Hb @ Hb.conj().T))
pa, pb = phi_of(Ha), phi_of(Hb)
ha = {k: hess(pa, v) for k, v in pieces.items()}
hb = {k: hess(pb, v) for k, v in pieces.items()}
t13a, t13b = float(np.sum(ha["15"] * ha["3"])), float(np.sum(hb["15"] * hb["3"]))
print(f"    non-G information: Tr[h15 h3] = {t13a:.4f} vs {t13b:.4f} at two H with the same G (different PS orbits):")
print("    the one-loop structure is " + ("NOT a function of G alone" if abs(t13a - t13b) > 1e-9 else
                                          "the same here (no non-G difference detected at this pair)"))


def Qtree(nm, c1, c3, c13):
    q, pA, pB = trip[nm]
    W = c1 * (pA - 0.25) / 2 + c3 * (pB - 0.5) / 4 + c13 * (q - pA / 2 - pB / 4 + 1 / 8)
    return q - W


def trM4(nm, c1, c3, c13):
    w = {"G": 1.0, "15": -c1, "3": -c3, "153": -c13}
    return sum(w[a] * w[b] * Tt[nm][(a, b)] for a in w for b in w)


comp = [k for k in states if k != "D5"]


def window_ok(c1, c3, c13, x):
    qd = Qtree("D5", c1, c3, c13) - x * trM4("D5", c1, c3, c13)
    if qd <= 0:
        return False, qd
    worst = np.inf
    for nm in comp:
        g = (Qtree(nm, c1, c3, c13) - x * trM4(nm, c1, c3, c13)) - qd
        worst = min(worst, g)
    return worst > 0, min(worst, qd)


# control: tree c13 at x = 0 reproduces the ITER_05 F2 window 2/3 < r < 1 at c_low = 4/(1+3r) < c < 8/(4+3r)
ctrl = []
for r in [0.7, 0.8, 0.9, 0.95]:
    lo, hi = 4 / (1 + 3 * r), 8 / (4 + 3 * r)
    cm = (lo + hi) / 2
    ctrl.append(window_ok(cm, cm, r * cm, 0.0)[0] and not window_ok(0.99 * lo, 0.99 * lo, 0.99 * lo * r, 0)[0]
                and not window_ok(1.01 * hi, 1.01 * hi, 1.01 * hi * r, 0)[0])
check("control: with a tree (15,1,3) at r in {0.7,...,0.95} the F2 window reappears at x = 0 (these necessary "
      "conditions are tight there)", all(ctrl))
ctrl2 = not any(window_ok(c, c, 0.0, 0.0)[0] for c in np.linspace(0.01, 8, 800))
check("control: with the two currents alone (r = 0) there is no tree window at x = 0", ctrl2)

# the scan (vectorised over the (c1, c3) grid)
c1s = np.linspace(0.0, 8.0, 161)
c3s = np.linspace(0.0, 8.0, 161)
xs = np.linspace(0.0, 0.3, 121)
C1, C3 = np.meshgrid(c1s, c3s, indexing='ij')
keys = ["G", "15", "3", "153"]


def trM4_grid(nm, C1, C3, C13):
    W = [np.ones_like(C1), -C1, -C3, -C13]
    out = np.zeros_like(C1)
    for i, a in enumerate(keys):
        for j, b_ in enumerate(keys):
            out += W[i] * W[j] * Tt[nm][(a, b_)]
    return out


def Qtree_grid(nm, C1, C3, C13):
    q, pA, pB = trip[nm]
    return q - (C1 * (pA - 0.25) / 2 + C3 * (pB - 0.5) / 4 + C13 * (q - pA / 2 - pB / 4 + 1 / 8))


Z = np.zeros_like(C1)
QT = {nm: Qtree_grid(nm, C1, C3, Z) for nm in states}
TM = {nm: trM4_grid(nm, C1, C3, Z) for nm in states}
found = []
best = (-np.inf, None)
for x in xs:
    qd = QT["D5"] - x * TM["D5"]
    marg = qd.copy()
    for nm in comp:
        marg = np.minimum(marg, (QT[nm] - x * TM[nm]) - qd)
    if np.any(marg > 0):
        i, j = np.unravel_index(np.argmax(marg), marg.shape)
        found.append((x, c1s[i], c3s[j], marg[i, j]))
    i, j = np.unravel_index(np.argmax(marg), marg.shape)
    if marg[i, j] > best[0]:
        best = (marg[i, j], (x, c1s[i], c3s[j]))
print(f"    scanned {len(xs) * len(c1s) * len(c3s)} points (x, c1, c3); x values with a window: {len(found)}")
if found:
    f0 = min(found, key=lambda t: t[0])
    print(f"    smallest x with a window: x = {f0[0]:.4f} at (c1, c3) = ({f0[1]:.2f}, {f0[2]:.2f}), margin {f0[3]:.4f}")
    print(f"    i.e. b L = 32 pi^2 x = {32 * np.pi ** 2 * f0[0]:.2f}")
    for t in found[:5]:
        print(f"      x = {t[0]:.4f}: best margin {t[3]:.5f} at (c1, c3) = ({t[1]:.2f}, {t[2]:.2f})")
else:
    print(f"    best margin anywhere (negative = no window): {best[0]:.4f} at (x, c1, c3) = {np.round(best[1], 3)}")
check("one-loop leading log of the two currents alone: NO gamma = 0 window on these necessary conditions, for any "
      "x = bL/32pi^2 in [0, 0.3] and c1, c3 in [0, 8] b", len(found) == 0, f"best margin {best[0]:.4f}")

# the card's own framing: only the c1 c3 cross term of the loop (the box with one heavy (15,1,1) and one heavy (1,1,3))
TM13 = {nm: 2 * C1 * C3 * Tt[nm][("15", "3")] for nm in states}
found13 = []
best13 = (-np.inf, None)
for x in xs:
    qd = QT["D5"] - x * TM13["D5"]
    marg = qd.copy()
    for nm in comp:
        marg = np.minimum(marg, (QT[nm] - x * TM13[nm]) - qd)
    i, j = np.unravel_index(np.argmax(marg), marg.shape)
    if marg[i, j] > 0:
        found13.append((x, c1s[i], c3s[j], marg[i, j]))
    if marg[i, j] > best13[0]:
        best13 = (marg[i, j], (x, c1s[i], c3s[j]))
print(f"    cross term only: x values with a window: {len(found13)}; best margin {best13[0]:.4f} at (x, c1, c3) = "
      f"{np.round(best13[1], 3)}")
check("cross term only (the card's box): NO gamma = 0 window on these necessary conditions in the same range",
      len(found13) == 0, f"best margin {best13[0]:.4f}")
print("    cross-term pattern per unit (c1 c3 L/16 pi^2): (gap_S, gap_T, gap_E, Q(D5)) = (" +
      ", ".join(f"{v:.4f}" for v in [Tt['D5'][('15', '3')] - Tt['S-dec(I)'][('15', '3')],
                                     Tt['D5'][('15', '3')] - Tt['T'][('15', '3')],
                                     Tt['D5'][('15', '3')] - Tt['E'][('15', '3')], -Tt['D5'][('15', '3')]]) +
      "); a tree c13 gives c13 (0.375, 0.25, -0.375, -0.375)")

# finer look at the binding pair: S-gap gain against the D5 boundedness cost, per unit x, at c1 = c3 = c
print("\n    per unit x at c1 = c3 = c (b = 1): S(I)-gap gain, S(sx)-gap gain, T-gap gain, E-gap gain, Q(D5) cost")
for c in [0.5, 1.0, 1.5, 2.0, 3.0]:
    t5 = trM4("D5", c, c, 0)
    row = [t5 - trM4(nm, c, c, 0) for nm in ["S-dec(I)", "S-dec(sx)", "T", "E"]] + [t5]
    print(f"    c = {c:.1f}: " + ", ".join(f"{v:8.3f}" for v in row) +
          f"   tree (gS, gT, gE, QD5) = ({Qtree('S-dec(I)', c, c, 0) - Qtree('D5', c, c, 0):.3f}, "
          f"{Qtree('T', c, c, 0) - Qtree('D5', c, c, 0):.3f}, {Qtree('E', c, c, 0) - Qtree('D5', c, c, 0):.3f}, "
          f"{Qtree('D5', c, c, 0):.3f})")

print(f"\n{sum(checks)}/{len(checks)} checks passed ({time.time() - T0:.1f} s)")
