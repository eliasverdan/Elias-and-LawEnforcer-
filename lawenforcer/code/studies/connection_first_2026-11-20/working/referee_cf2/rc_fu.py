"""Referee CF2, FOLLOW-UP: the SU(4)^3 example of REFEREE_CFF item (c)(ii), its anomaly under the full group, and a
search for (G, embedding, V) with centraliser containing Pati-Salam, V restricted = (2,16) (+ non-chiral), V free of
cubic anomalies under ALL of G.   Run: py -3.11 rc_fu.py -> out_rc_fu.txt
Anomaly test used: A(X) = tr_V X^3 for random X in the algebra (vanishes for all X iff every cubic and mixed
anomaly coefficient vanishes; no u(1) factors occur). Normalised so that one 4 of su(4) gives a nonzero number.
EXPECTATION (hand, written before the run):
 P1  SU(4)a x SU(4)b x SU(4)c, V = (4,1,4)+(1,4,4bar): centraliser dims [3,3,15]; V = doublets only; SU(4)c cubic 0;
     SU(4)a and SU(4)b cubic NOT zero (four copies of the 4 each). ANOMALOUS under G.
 P2  the same with 4 (4bar,1,1) + 4 (1,4bar,1) added (64 dims): all cubic traces 0; the added part is all doublets of
     su(2)_grav, carries (1,2,1) x 4 and (1,1,2) x 4 of H and admits a non-degenerate invariant antisymmetric
     bilinear (a mass term) under su(2)_grav x H, while the (2,16) part admits none.
 P3  SU(8) x SU(2)L x SU(2)R, su(2)_grav in su(8) with 8 = 2 (x) 4, V = (8,2,1)+(8bar,1,2): centraliser dims
     [3,3,15] EXACTLY Pati-Salam, V = (2,16) exactly (weights below), tr X^3 = 0 on all of G.  No mirror, no anomaly.
 P4  SU(2)x x SU(2)y x PS with su(2)_grav diagonal, V = (2,1;4,2,1)+(1,2;4bar,1,2): same, anomaly-free.
 P5  subalgebras between su(2)+su(4)+su(2) and su(16) on 2 (x) 4 (x) 2: exactly five (the base algebra, +(3,15,1)
     = su(8)+su(2), +(3,1,3) = su(4)+su(4), +(1,15,3) = su(2)+su(8), everything = su(16)).
 P6  on 2 (x) 16 with su(2)+so(10): the only intermediate algebras are su(2)+so(10), su(2)+su(16), su(32);
     with su(2)+PS and one cross seed: no prediction (exploratory); report dimension and anomaly.
"""
import os, itertools, numpy as np
from rc_common import *
here = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(here, "out_rc_fu.txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n"); out.flush()
rng = np.random.default_rng(99117)
I2 = np.eye(2); I4 = np.eye(4)
sp2 = spin_mats(2)
def bd(*bl):
    n = sum(b.shape[0] for b in bl); M = np.zeros((n, n), dtype=complex); o = 0
    for b in bl:
        k = b.shape[0]; M[o:o + k, o:o + k] = b; o += k
    return M
def Z(n): return np.zeros((n, n), dtype=complex)
def cubic(mats, rng, n=6):
    vals = []
    for _ in range(n):
        X = sum(rng.normal() * m for m in mats); X = X / np.sqrt(abs(np.trace(X @ X)))
        vals.append(abs(np.trace(X @ X @ X)))
    return max(vals)
def antisym_invariants(gs):
    n = gs[0].shape[0]; I = np.eye(n); rows = []
    for X in gs: rows.append(np.kron(X.T, I) + np.kron(I, X.T))
    T = np.eye(n * n)[[i * n + j for j in range(n) for i in range(n)]]
    rows.append(np.eye(n * n) + T)
    A = np.vstack(rows); w, Vv = np.linalg.eigh(A.conj().T @ A)
    N = Vv[:, w < 1e-11 * w[-1]].T
    best = 0
    if len(N):
        M = (N.T @ (rng.normal(size=len(N)) + 1j * rng.normal(size=len(N)))).reshape(n, n)
        best = np.linalg.matrix_rank(M, 1e-8)
    return len(N), best
def weights(V_T3g, T3L, T3R, BL):
    """joint eigenvalues (2 T3g, 2 T3L, 2 T3R, 3(B-L)) with multiplicities; all four commute and are anti-Hermitian"""
    R = 1.0 * V_T3g + 0.3713 * T3L + 0.1171 * T3R + 0.0531 * BL
    w, U = np.linalg.eig(R)
    res = {}
    for a in range(len(w)):
        u = U[:, a]
        key = tuple(int(round((2 if q < 3 else 3) * (1j * (u.conj() @ M @ u) / (u.conj() @ u)).real)) for q, M in enumerate((V_T3g, T3L, T3R, BL)))
        res[key] = res.get(key, 0) + 1
    return res
REF16 = {}
for sg in (1, -1):
    for c in (1, 1, 1, -3):
        for s in (1, -1):
            for key in [(sg, s, 0, c), (sg, 0, s, -c)]:
                REF16[key] = REF16.get(key, 0) + 1
BLd = 1j * np.diag([1 / 3, 1 / 3, 1 / 3, -1.0])       # B-L on the 4 (anti-Hermitian form, eigenvalue i(B-L))
BLs = -1j * np.diag([1 / 3, 1 / 3, 1 / 3, -1.0])      # sign flipped: eig() convention below uses i<M>
def conj_rep(X): return X.conj()

P("=" * 100); P("P1  SU(4)a x SU(4)b x SU(4)c, V = (4,1,4) + (1,4,4bar)")
A4 = su_basis(4)
ga = [bd(np.kron(X, I4), Z(16)) for X in A4]
gb = [bd(Z(16), np.kron(X, I4)) for X in A4]
gc = [bd(np.kron(I4, X), np.kron(I4, conj_rep(X))) for X in A4]
t4 = [np.kron(t, I2) for t in sp2]                    # su(2) (x) 1 inside su(4), 4 = 2 (x) 2
T = [bd(np.kron(t, I4), np.kron(t, I4)) for t in t4]
idims, rows = analyse(ga + gb + gc, T, rng, "SU(4)^3 on V(32)", P)
CasT = -sum(t @ t for t in T)
P("   su(2)_grav Casimir on V: eigenvalues", sorted(set(np.round(np.linalg.eigvalsh(CasT), 6))), "(3/4 = doublets only)")
P("   |tr X^3|: SU(4)a %.3e  SU(4)b %.3e  SU(4)c %.3e  all of G %.3e   [single 4 of su(4): %.3e]" %
  (cubic(ga, rng), cubic(gb, rng), cubic(gc, rng), cubic(ga + gb + gc, rng), cubic(A4, rng)))
Q = 1j * np.diag([1, 1, 1, -3.0])
P("   tr_V Q^3 / i^3 with Q = diag(1,1,1,-3): SU(4)a %g, SU(4)b %g, SU(4)c %g  [one 4: -24]" % tuple(
    (np.trace(M @ M @ M) / (1j) ** 3).real for M in (bd(np.kron(Q, I4), Z(16)), bd(Z(16), np.kron(Q, I4)), bd(np.kron(I4, Q), np.kron(I4, Q.conj())))))
def w_su4cube():
    T3g = T[2]
    T3L = bd(np.kron(np.kron(I2, sp2[2]), I4), Z(16)); T3R = bd(Z(16), np.kron(np.kron(I2, sp2[2]), I4))
    BL = bd(np.kron(I4, BLs), np.kron(I4, BLs.conj()))
    return weights(T3g, T3L, T3R, BL)
ww = w_su4cube()
P("   weights (2T3g, 2T3L, 2T3R, 3(B-L)) equal those of 2 (x) [(4,2,1)+(4bar,1,2)] up to an overall sign convention:",
  ww == REF16 or {tuple(-x for x in k): v for k, v in ww.items()} == REF16 or {(k[0], k[1], k[2], -k[3]): v for k, v in ww.items()} == REF16)
hgens = [bd(np.kron(np.kron(I2, t), I4), Z(16)) for t in sp2] + [bd(Z(16), np.kron(np.kron(I2, t), I4)) for t in sp2] + gc
P("   invariant antisymmetric bilinears (mass terms) on V under su(2)_grav + H: (count, max rank) =", antisym_invariants(T + hgens))

P("=" * 100); P("P2  the same plus 4 x (4bar,1,1) + 4 x (1,4bar,1)   (64 dims)")
def ext(Mv, Xa=None, Xb=None):
    ea = np.kron(conj_rep(Xa), I4) if Xa is not None else Z(16)       # (4bar_a) (x) flavour 4
    eb = np.kron(conj_rep(Xb), I4) if Xb is not None else Z(16)
    return bd(Mv, ea, eb)
ga2 = [ext(m, Xa=X) for m, X in zip(ga, A4)]
gb2 = [ext(m, Xb=X) for m, X in zip(gb, A4)]
gc2 = [ext(m) for m in gc]
T2 = [ext(Tm, Xa=t, Xb=t) for Tm, t in zip(T, t4)]
P("   |tr X^3|: SU(4)a %.3e  SU(4)b %.3e  SU(4)c %.3e  all of G %.3e" % (cubic(ga2, rng), cubic(gb2, rng), cubic(gc2, rng), cubic(ga2 + gb2 + gc2, rng)))
Cas2 = -sum(t @ t for t in T2)
P("   su(2)_grav Casimir on V(64):", sorted(set(np.round(np.linalg.eigvalsh(Cas2), 6))))
# the added part alone, as a representation of su(2)_grav + H
hx = [np.kron(conj_rep(np.kron(I2, t)), I4) for t in sp2]
tx = [np.kron(conj_rep(t), I4) for t in t4]
P("   added (4bar,1,1) x 4 under su(2)_grav + su(2)_L: invariant antisymmetric bilinears (count, max rank of a generic one) =",
  antisym_invariants(tx + hx), " [rank 16 = full: a mass term exists; H-vectorlike]")
P("   (so the chiral content under su(2)_grav x H is (2,16) and nothing else; the additions are massive-able doublets)")

P("=" * 100); P("P3  SU(8) x SU(2)L x SU(2)R, V = (8,2,1) + (8bar,1,2); su(2)_grav in su(8), 8 = 2 (x) 4")
A8 = su_basis(8); I8 = np.eye(8)
g8 = [bd(np.kron(X, I2), np.kron(conj_rep(X), I2)) for X in A8]
gL = [bd(np.kron(I8, t), Z(16)) for t in sp2]
gR = [bd(Z(16), np.kron(I8, t)) for t in sp2]
t8 = [np.kron(t, I4) for t in sp2]
T3 = [bd(np.kron(t, I2), np.kron(conj_rep(t), I2)) for t in t8]
idims, rows = analyse(g8 + gL + gR, T3, rng, "SU(8)xSU(2)xSU(2) on V(32)", P)
P("   su(2)_grav Casimir on V:", sorted(set(np.round(np.linalg.eigvalsh(-sum(t @ t for t in T3)), 6))))
P("   |tr X^3|: SU(8) %.3e  SU(2)L %.3e  SU(2)R %.3e  all of G %.3e   [single 8 of su(8): %.3e]" %
  (cubic(g8, rng), cubic(gL, rng), cubic(gR, rng), cubic(g8 + gL + gR, rng), cubic(A8, rng)))
c4 = [bd(np.kron(np.kron(I2, X), I2), np.kron(conj_rep(np.kron(I2, X)), I2)) for X in A4]
BL8 = bd(np.kron(np.kron(I2, BLs), I2), np.kron(np.kron(I2, BLs.conj()), I2))
ww = weights(T3[2], gL[2], gR[2], BL8)
ok = any(m == REF16 for m in (ww, {(-k[0], k[1], k[2], k[3]): v for k, v in ww.items()}, {(k[0], k[1], k[2], -k[3]): v for k, v in ww.items()},
                             {(-k[0], k[1], k[2], -k[3]): v for k, v in ww.items()}))
P("   weights equal those of 2 (x) [(4,2,1)+(4bar,1,2)]:", ok)
P("   SU(4)c cubic on V: %.3e ; invariant antisymmetric bilinears under su(2)_grav + H: %s" % (cubic(c4, rng), antisym_invariants(T3 + c4 + gL + gR)))
P("   Witten: SU(2)L doublets = 8, SU(2)R doublets = 8 (even).  No u(1) factor, so no mixed anomaly.")

P("=" * 100); P("P4  SU(2)x x SU(2)y x SU(4) x SU(2)L x SU(2)R, su(2)_grav = diag(x,y); V = (2,1;4,2,1) + (1,2;4bar,1,2)")
gx = [bd(np.kron(t, I8), Z(16)) for t in sp2]; gy = [bd(Z(16), np.kron(t, I8)) for t in sp2]
g4 = [bd(np.kron(I2, np.kron(X, I2)), np.kron(I2, np.kron(conj_rep(X), I2))) for X in A4]
gL4 = [bd(np.kron(np.eye(8), t), Z(16)) for t in sp2]; gR4 = [bd(Z(16), np.kron(np.eye(8), t)) for t in sp2]
T4 = [a + b for a, b in zip(gx, gy)]
analyse(gx + gy + g4 + gL4 + gR4, T4, rng, "SU(2)^2 x PS on V(32)", P)
P("   |tr X^3| all of G: %.3e" % cubic(gx + gy + g4 + gL4 + gR4, rng))

P("=" * 100); P("P5  subalgebras of su(16) on 2 (x) 4 (x) 2 containing su(2)_g + su(4) + su(2)_L")
s2 = [1j * np.array([[0, 1], [1, 0]]), np.array([[0, 1], [-1, 0]], dtype=complex), 1j * np.diag([1.0, -1])]   # i sigma (anti-Herm)
h2 = [s / 1j for s in s2]                              # Hermitian sigma
A4h = [X / 1j for X in A4]                             # Hermitian traceless
base = [np.kron(np.kron(s, I4), I2) for s in s2] + [np.kron(np.kron(I2, X), I2) for X in A4] + [np.kron(np.kron(I2, I4), s) for s in s2]
comp = {"(3,15,1)": [1j * np.kron(np.kron(a, X), I2) for a in h2 for X in A4h],
        "(3,1,3)": [1j * np.kron(np.kron(a, I4), b) for a in h2 for b in h2],
        "(1,15,3)": [1j * np.kron(np.kron(I2, X), b) for X in A4h for b in h2],
        "(3,15,3)": [1j * np.kron(np.kron(a, X), b) for a in h2 for X in A4h for b in h2]}
names = list(comp)
closed = []
for r in range(0, 5):
    for sub in itertools.combinations(names, r):
        seeds = base + [m for nme in sub for m in comp[nme]]
        d0 = len(onb(seeds)); B = close_algebra(seeds, rng)
        if B.shape[0] == d0: closed.append((sub, d0))
for sub, d in closed: P("   closed:", sub if sub else "(base)", "dim", d)
P("   number of intermediate subalgebras:", len(closed), "(the components are pairwise inequivalent, so every such subalgebra is a sum of components)")

P("=" * 100); P("P6  V = 2 (x) 16 irreducible cases (gamma-matrix construction of the 16 of so(10))")
sx = np.array([[0, 1], [1, 0]], dtype=complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1]).astype(complex)
gam = []
for kq in range(5):
    for s in (sx, sy):
        M = np.array([[1.0]], dtype=complex)
        for q in range(5):
            M = np.kron(M, sz if q < kq else (s if q == kq else I2))
        gam.append(M)
chi = np.array([[1.0]], dtype=complex)
for q in range(5): chi = np.kron(chi, sz)
w, U = np.linalg.eigh(chi); Pp = U[:, w > 0]
def S16(a, b): return Pp.conj().T @ (0.25 * (gam[a] @ gam[b] - gam[b] @ gam[a])) @ Pp
so10 = {(a, b): S16(a, b) for a in range(10) for b in range(a + 1, 10)}
ps = [so10[(a, b)] for (a, b) in so10 if (a < 6 and b < 6) or (a >= 6 and b >= 6)]
cross = [so10[(a, b)] for (a, b) in so10 if a < 6 and b >= 6]
I16 = np.eye(16)
su2g = [np.kron(s, I16) for s in s2]
kps = su2g + [np.kron(I2, X) for X in ps]
def report(label, seeds):
    B = close_algebra(seeds, rng)
    m = B.shape[0]; n = 32
    mats = [unflat(B[a], n) for a in range(m)]
    an = cubic(mats, rng, 4)
    C = np.vstack([np.array([flat(t @ X - X @ t) for X in mats]).T for t in su2g])
    s = np.linalg.svd(C, compute_uv=False); cen = m - int((s > 1e-8 * s[0]).sum())
    P(f"   {label}: generated dim {m} ; centraliser of su(2)_grav in it: dim {cen} ; |tr X^3| = {an:.2e}")
    return m
report("su(2)+PS + (1;6,2,2) one copy [= so(10) generators]", kps + [np.kron(I2, X) for X in cross])
report("su(2)+PS + (3;6,2,2) one copy [sigma_i (x) Sigma_ab]", kps + [np.kron(h, X) for h in h2 for X in cross])
D = 1j * np.kron(I2, np.diag(np.sign(np.round(np.real(np.diag(-sum(X @ X for X in ps[:15]))), 6) - 1e9) * 0 + 1))  # placeholder, replaced below
# chirality-type generator: i(+1 on (4,2,1), -1 on (4bar,1,2)); (4,2,1) = kernel of the su(2)_R Casimir on the 16
soR = [so10[(6, 7)] + so10[(8, 9)], so10[(6, 8)] - so10[(7, 9)], so10[(6, 9)] + so10[(7, 8)]]
CR = -sum(X @ X for X in soR); CL_ = -sum(X @ X for X in [so10[(6, 7)] - so10[(8, 9)], so10[(6, 8)] + so10[(7, 9)], so10[(6, 9)] - so10[(7, 8)]])
wR = np.round(np.linalg.eigvalsh(CR), 6); wL = np.round(np.linalg.eigvalsh(CL_), 6)
P("   su(2) Casimirs on the 16 (two commuting su(2) in so(4)):", sorted(set(wR)), sorted(set(wL)))
ev, Uv = np.linalg.eigh(CR)
Dm = Uv @ np.diag(np.where(ev > 1e-6, -1.0, 1.0)) @ Uv.conj().T
D = 1j * np.kron(I2, Dm)
report("su(2)+PS + (1;6,2,2) both copies [so(10) generators and their rotation by the chirality u(1)]",
       kps + [np.kron(I2, X) for X in cross] + [np.kron(I2, 1j * (Dm @ X)) for X in cross])
# (10,2,2)+cc components: project random anti-Hermitian cross matrices on the complement of the 6
def cross_random(with_sigma):
    seeds = []
    PL = Uv @ np.diag(np.where(ev > 1e-6, 0.0, 1.0)) @ Uv.conj().T; PR = I16 - PL
    six = np.array([flat(X) for X in onb(cross + [1j * (Dm @ X) for X in cross])])
    for _ in range(3):
        Mx = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
        Mx = PL @ Mx @ PR; Mx = Mx - Mx.conj().T
        v = flat(Mx); v = v - six.T @ (six @ v)
        seeds.append(unflat(v, 16))
    if with_sigma: return [np.kron(h2[q % 3], X) for q, X in enumerate(seeds)]
    return [np.kron(I2, X) for X in seeds]
report("su(2)+PS + (1;10,2,2)+cc (random elements)", kps + cross_random(False))
report("su(2)+PS + (3;10,2,2)+cc (random elements)", kps + cross_random(True))
P("   --- with H containing so(10): su(2) + so(10) on 2 (x) 16; components (1,210), (3,45), (3,210)")
k10 = su2g + [np.kron(I2, X) for X in so10.values()]
def four(a, b, c, d): return Pp.conj().T @ (gam[a] @ gam[b] @ gam[c] @ gam[d]) @ Pp
f210 = [four(*q) for q in itertools.combinations(range(10), 4)]
f210 = [X if np.allclose(X, -X.conj().T) else 1j * X for X in f210]
comp10 = {"(1,210)": [np.kron(I2, X) for X in f210],
          "(3,45)": [np.kron(h, X) for h in h2 for X in so10.values()],
          "(3,210)": [np.kron(h, X) for h in h2 for X in f210]}   # corrected after run 1: X/1j made the seed Hermitian
for r in range(0, 4):
    for sub in itertools.combinations(list(comp10), r):
        seeds = k10 + [m for nme in sub for m in comp10[nme]]
        d0 = len(onb(seeds)); B = close_algebra(seeds, rng, maxdim=1023)
        mats = [unflat(B[a], 32) for a in range(min(B.shape[0], 400))]
        P(f"   {sub if sub else '(base)'}: span dim {d0}, generated dim {B.shape[0]}, closed: {B.shape[0] == d0}, |tr X^3| = {cubic(mats, rng, 3):.2e}")
out.close()
