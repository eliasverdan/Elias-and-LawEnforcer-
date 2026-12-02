# ref_fact3b.py - Referee of Scoping EMJ. Fact 3, scope: the Majorana-block rank of the Lorentz-invariant 126
# composite when the soldering is NOT aligned with an observer (the PS split pulled back to V is a general majorant).
import numpy as np, itertools
from ref_common import *

rng = np.random.default_rng(3)
np.set_printoptions(precision=4, suppress=True, linewidth=140)
ROTf = [to_f(rho(X)) for X in ROT]
BOOf = [to_f(rho(X)) for X in BOOST]
SUB5 = list(itertools.combinations(range(10), 5)); IDX5 = {I: k for k, I in enumerate(SUB5)}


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


def Gam5(w):
    return sum(w[k] * np.linalg.multi_dot([GAM[i] for i in I]) for k, I in enumerate(SUB5) if abs(w[k]) > 1e-14)


anti = [a for a in range(10) if np.linalg.norm(GAM[a].T + GAM[a]) < 1e-12]
C = np.linalg.multi_dot([GAM[a] for a in anti])
wc, Vc = np.linalg.eigh(CHI)


def block(chi, c4):
    P = Vc[:, np.abs(wc - chi) < 1e-6]
    m = P.conj().T @ C4 @ P; w, V = np.linalg.eigh((m + m.conj().T) / 2)
    return P @ V[:, np.abs(w - c4) < 1e-6]


B0 = C @ Gam5(ns5[:, 0]); B1 = C @ Gam5(ns5[:, 1])
P16 = Vc[:, np.abs(wc - 1) < 1e-6]
b0 = P16.T @ B0 @ P16; b1 = P16.T @ B1 @ P16
c = np.vdot(b0.ravel(), b1.ravel()) / np.vdot(b0.ravel(), b0.ravel())
print(f"on the 16: B1 = c B0 with c = {np.round(c, 4)}, residual {np.linalg.norm(b1 - c * b0):.1e}"
      " -> the real 2-dim invariant space is ONE complex line in the 126 (Hodge dual pair)")
PB = block(1, 1)
print(f"aligned soldering (observer u = e0): R-block singular values {np.round(np.linalg.svd(PB.T @ B0 @ PB, compute_uv=False), 4)}")


def boost_X(Bm):
    X = np.zeros((10, 10)); X[:6, 6:] = Bm; X[6:, :6] = Bm.T
    return X


def sv_moved(Bm, Bmat=B0):
    S = expm(spin(boost_X(Bm)))
    U = np.linalg.solve(S, PB)
    return np.linalg.svd(U.T @ Bmat @ U, compute_uv=False)


print("\nrandom non-aligned majorants R' = K R K^-1, K = exp(boost part of so(6,4)), the composite fixed:")
for scale in (0.1, 0.5, 1.0, 2.0):
    ratios2 = []; ratios8 = []
    for _ in range(300):
        sv = sv_moved(rng.normal(size=(6, 4)) * scale)
        ratios2.append(sv[1] / sv[0]); ratios8.append(sv[7] / sv[0])
    print(f"  scale {scale}: min s2/s1 = {min(ratios2):.3e}, min s8/s1 = {min(ratios8):.3e}")

# majorants of the form R(u') for another time direction u' (Lorentz-aligned): rank should stay 8 (Lorentz covariance)
print("\nmajorants of other observers R(u'), u' = boosted e0 (control: must equal the aligned case):")
for i in range(3):
    Xb = BOOf[i] * 0.7
    S = expm(spin(Xb)); U = np.linalg.solve(S, PB)
    print(f"  boost along axis {i}: sv {np.round(np.linalg.svd(U.T @ B0 @ U, compute_uv=False), 4)}")

# local minimisation of s2/s1 over the 24-dim majorant space (random restarts, simple pattern search)
print("\nminimising s2/s1 over non-aligned majorants (24 parameters, 12 restarts):")
best_all = np.inf
for rs in range(12):
    x = rng.normal(size=24) * 1.0
    f = lambda v: (lambda s: s[1] / s[0])(sv_moved(v.reshape(6, 4)))
    fx = f(x); step = 0.5
    for it in range(600):
        trial = x + rng.normal(size=24) * step
        ft = f(trial)
        if ft < fx:
            x, fx = trial, ft
        else:
            step *= 0.995
        if step < 1e-4:
            break
    sv = sv_moved(x.reshape(6, 4))
    best_all = min(best_all, fx)
    print(f"  restart {rs}: s/s1 = {np.round(sv / sv[0], 4)}")
print(f"best s2/s1 found: {best_all:.3e}")
