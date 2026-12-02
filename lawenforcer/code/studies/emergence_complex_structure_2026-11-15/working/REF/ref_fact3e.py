# ref_fact3e.py - ref_fact3c.py's preamble (5-forms, Cl(10,0), blocks) + the analysis below.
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



# ---- ref_fact3e: corrected rank-drop analysis for real combinations cos(t) w_a + sin(t) w_b, aligned real soldering ----
PB = block(1, 1)
def part(w, p):
    return PB.T @ CE @ sum(w[k] * GI[k] for k in range(252) if PCOUNT[k] == p and abs(w[k]) > 1e-14) @ PB
A1, A3, A3p, A5 = part(w_a, 1), part(w_a, 3), part(w_b, 3), part(w_b, 5)
H10 = A3 / np.linalg.norm(A3); H6 = A1 / np.linalg.norm(A1)
c3p = np.vdot(H10.ravel(), A3p.ravel()); c5 = np.vdot(H6.ravel(), A5.ravel())
print(f"A3' = {np.round(c3p,4)} H10 (resid {np.linalg.norm(A3p - c3p*H10):.1e}); A5 = {np.round(c5,4)} H6 (resid {np.linalg.norm(A5 - c5*H6):.1e});"
      f" |A3| = {np.linalg.norm(A3):.4f}, |A1| = {np.linalg.norm(A1):.4f}")
ev_ = np.linalg.eigvals(np.linalg.solve(H6, H10))
print("eigenvalues nu of H6^-1 H10 (rank of x H10 + y H6 drops iff y/x = -nu):", np.round(ev_, 4))
for nu in sorted(set(np.round(ev_, 6)), key=lambda z: z.real):
    sv = np.linalg.svd(H10 - nu * H6, compute_uv=False)
    print(f"   y/x = {np.round(-nu,4)}: rank {(sv / sv[0] > 1e-8).sum()}")
def Mts(t, s):
    return np.cos(t) * s**2 * (s**2 * A1 + A3) + np.sin(t) * (s**2 * A3p + A5)
print("analytic candidates: tan 2t = sqrt2 with s^2 = tan^2 t  [A]")
for t in (0.5 * np.arctan(np.sqrt(2)), 0.5 * np.arctan(np.sqrt(2)) + np.pi / 2):
    s = abs(np.tan(t))
    sv = np.linalg.svd(Mts(t, s), compute_uv=False)
    print(f"   t = {t:.6f}, s = {s:.6f} (phi-/phi+ = {s*s:.6f}): sv/s1 = {np.round(sv / sv[0], 8)} -> rank {(sv / sv[0] > 1e-8).sum()}")
# brute-force grid with the correct criterion: smallest singular value ratio over (t, s)
best = (1.0, None)
for t in np.linspace(0, np.pi, 721)[:-1]:
    for s in np.linspace(0.05, 4, 400):
        sv = np.linalg.svd(Mts(t, s), compute_uv=False)
        if sv[-1] / sv[0] < best[0]:
            best = (sv[-1] / sv[0], (t, s))
print(f"grid minimum of s8/s1: {best[0]:.3e} at (t, s) = ({best[1][0]:.4f}, {best[1][1]:.4f})")
for name, t in (("omega4^g alone (t = 0)", 0.0), ("omega5 alone (t = pi/2, the P-even form)", np.pi / 2)):
    m = min(np.linalg.svd(Mts(t, s), compute_uv=False)[-1] / np.linalg.svd(Mts(t, s), compute_uv=False)[0] for s in np.linspace(0.01, 10, 5000))
    print(f"   {name}: min over s of s8/s1 = {m:.4f} (rank 8 throughout)")
