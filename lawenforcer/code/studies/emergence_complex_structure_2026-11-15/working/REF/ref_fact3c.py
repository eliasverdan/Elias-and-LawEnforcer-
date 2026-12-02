# ref_fact3c.py - Referee of Scoping EMJ. Fact 3 with a REAL soldering into the Spin(10) bundle E (metric delta),
# as in the soldering-numbers scoping: composite = Lambda^5 sigma (omega#), sigma = D_phi K_u M, spinors of Cl(E, delta).
#  (a) aligned (M = 1): D_phi = diag(1^6, s 1^4), s real (s^2 = phi_-/phi_+, a free ratio of the 54 vev); the
#      Majorana-block part is SO(3)_u-invariant; find its rank as a function of s.
#  (b) not aligned (M a boost of so(6,4) on V): minimise s2/s1 of the Majorana block, tracking ||X||.
import numpy as np, itertools
from ref_common import *

rng = np.random.default_rng(7)
np.set_printoptions(precision=4, suppress=True, linewidth=140)
ROTf = [to_f(rho(X)) for X in ROT]
BOOf = [to_f(rho(X)) for X in BOOST]
SUB5 = list(itertools.combinations(range(10), 5)); IDX5 = {I: k for k, I in enumerate(SUB5)}
PCOUNT = np.array([sum(1 for i in I if i < 6) for I in SUB5])


def wedge_action(X):
    M = np.zeros((252, 252), complex)
    for col, I in enumerate(SUB5):
        for pos, i in enumerate(I):
            for j in range(10):
                c = X[j, i]
                if abs(c) < 1e-14:
                    continue
                L = list(I); L[pos] = j
                if len(set(L)) < 5:
                    continue
                perm = sorted(range(5), key=lambda t: L[t])
                M[IDX5[tuple(sorted(L))], col] += np.linalg.det(np.eye(5)[perm]) * c
    return M


ns5 = nullspace(np.vstack([wedge_action(X) for X in ROTf + BOOf]))
w_a, w_b = np.real(ns5[:, 0]), np.real(ns5[:, 1])
if np.linalg.norm(np.imag(ns5)) > 1e-10:      # make a real basis of the invariant space
    R2 = np.hstack([np.real(ns5), np.imag(ns5)]); u, sv, vh = np.linalg.svd(R2, full_matrices=False)
    w_a, w_b = u[:, 0], u[:, 1]
print(f"real invariant 5-vectors: residual {max(np.linalg.norm(wedge_action(X) @ w) for X in ROTf + BOOf for w in (w_a, w_b)):.1e}")
# parity: P acts on V as +1 on V+ and (-,-,-,+) on V- (record time-direction note l.148-152)
Pv = np.diag([1.0] * 6 + [-1, -1, -1, 1])
def lam5(Mv):
    out = np.zeros((252, 252))
    for col, I in enumerate(SUB5):
        sub = Mv[:, list(I)]
        for row, Jx in enumerate(SUB5):
            out[row, col] = np.linalg.det(sub[list(Jx), :])
    return out
P5 = lam5(Pv)
for name, w in (("w_a", w_a), ("w_b", w_b)):
    print(f"  {name}: P-eigen? +: {np.linalg.norm(P5 @ w - w):.1e}  -: {np.linalg.norm(P5 @ w + w):.1e};"
          f" weight by p = #V+ indices: {[round(float(np.linalg.norm(w[PCOUNT == p])), 4) for p in range(6)]}")

gE = [GAM[a] if a < 6 else -1j * GAM[a] for a in range(10)]          # Cl(10,0) gammas
chk("Cl(10,0): gE_a^2 = 1", all(np.linalg.norm(g @ g - np.eye(32)) < 1e-12 for g in gE))
CE = np.linalg.multi_dot([gE[a] for a in range(10) if np.linalg.norm(gE[a].T + gE[a]) < 1e-12])
wc, Vc = np.linalg.eigh(CHI)


def block(chi, c4):
    P = Vc[:, np.abs(wc - chi) < 1e-6]
    m = P.conj().T @ C4 @ P; w, V = np.linalg.eigh((m + m.conj().T) / 2)
    return P @ V[:, np.abs(w - c4) < 1e-6]


GI = [np.linalg.multi_dot([gE[i] for i in I]) for I in SUB5]


def maj_block(w5, s, PB):
    Gm = sum(w5[k] * (s ** (5 - PCOUNT[k])) * GI[k] for k in range(252) if abs(w5[k]) > 1e-14)
    return PB.T @ CE @ Gm @ PB


print("\n(a) aligned real soldering, D_phi = diag(1^6, s 1^4): Majorana-block singular values vs s")
for chi, c4 in ((1, 1), (1, -1)):
    PB = block(chi, c4)
    for name, w in (("w_a", w_a), ("w_b", w_b)):
        Ms = {p: PB.T @ CE @ sum(w[k] * GI[k] for k in range(252) if PCOUNT[k] == p and abs(w[k]) > 1e-14) @ PB
              if np.any((PCOUNT == p) & (np.abs(w) > 1e-14)) else np.zeros((8, 8)) for p in range(6)}
        norms = {p: round(float(np.linalg.norm(Ms[p])), 4) for p in range(6)}
        # rank-drop condition: det(sum_p s^(5-p) M_p) = 0 as a polynomial in s
        ss = np.linspace(-3, 3, 6001)
        mins = []
        for s in ss:
            Mtot = sum((s ** (5 - p)) * Ms[p] for p in range(6))
            sv = np.linalg.svd(Mtot, compute_uv=False)
            mins.append(sv[-1] / sv[0] if sv[0] > 1e-14 else 0.0)
        mins = np.array(mins)
        loc = [i for i in range(1, len(ss) - 1) if mins[i] <= mins[i - 1] and mins[i] <= mins[i + 1] and mins[i] < 1e-2]
        info = []
        for i in loc:
            s0 = ss[i]
            # refine by golden search
            a_, b_ = s0 - 1e-3, s0 + 1e-3
            f = lambda s: (lambda sv: sv[-1] / sv[0])(np.linalg.svd(sum((s ** (5 - p)) * Ms[p] for p in range(6)), compute_uv=False))
            for _ in range(80):
                m1, m2 = a_ + (b_ - a_) * 0.382, a_ + (b_ - a_) * 0.618
                if f(m1) < f(m2):
                    b_ = m2
                else:
                    a_ = m1
            s_star = (a_ + b_) / 2
            Mst = sum((s_star ** (5 - p)) * Ms[p] for p in range(6))
            sv = np.linalg.svd(Mst, compute_uv=False)
            info.append((round(s_star, 6), int((sv / sv[0] > 1e-7).sum()), np.round(sv / sv[0], 6)))
        print(f"  CHI={chi:+d} C4={c4:+d} {name}: ||M_p|| by p = {norms}")
        for s_star, r, sv in info:
            print(f"      rank drop at s = {s_star}: rank {r}, sv {sv}")
        s1 = 1.0
        sv1 = np.linalg.svd(sum((s1 ** (5 - p)) * Ms[p] for p in range(6)), compute_uv=False)
        print(f"      at s = 1 (phi_- = phi_+): sv {np.round(sv1 / sv1[0], 4)}")

print("\n(b) non-aligned real solderings: sigma = D_phi K_u exp(X), X a boost of so(6,4) on V; s = 1")
PB = block(1, 1)


def boost_X(v):
    X = np.zeros((10, 10)); Bm = v.reshape(6, 4); X[:6, 6:] = Bm; X[6:, :6] = Bm.T
    return X


def sv_nonaligned(v, s=1.0):
    W = expm(wedge_action(boost_X(v)))
    w5 = W @ w_a
    Mb = maj_block(w5, s, PB)
    return np.linalg.svd(Mb, compute_uv=False)


for scale in (0.3, 1.0, 2.0):
    r2 = []
    for _ in range(40):
        sv = sv_nonaligned(rng.normal(size=24) * scale); r2.append((sv[1] / sv[0], sv[-1] / sv[0]))
    print(f"  random boosts, scale {scale}: min s2/s1 = {min(r[0] for r in r2):.3e}, min s8/s1 = {min(r[1] for r in r2):.3e}")
print("  pattern search on s2/s1 with ||X|| capped (to separate finite minima from runaway to infinity):")
for cap in (1.0, 2.0, 4.0):
    best = (np.inf, None)
    for rs in range(4):
        x = rng.normal(size=24) * 0.5
        f = lambda v: (lambda sv: sv[1] / sv[0])(sv_nonaligned(v))
        fx = f(x); step = 0.3
        for it in range(250):
            t = x + rng.normal(size=24) * step
            if np.linalg.norm(t) > cap:
                t = t * cap / np.linalg.norm(t)
            ft = f(t)
            if ft < fx:
                x, fx = t, ft
            else:
                step *= 0.99
        if fx < best[0]:
            best = (fx, x.copy())
    sv = sv_nonaligned(best[1])
    print(f"    ||X|| <= {cap}: best s2/s1 = {best[0]:.3e} at ||X|| = {np.linalg.norm(best[1]):.3f}; sv {np.round(sv / sv[0], 4)}")
