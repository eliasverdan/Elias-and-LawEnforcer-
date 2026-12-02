"""O13 (vacuum-bit loop, iteration 4), part 2: magnitude for the cleanest atlas entry, the pp (35,1,5) exchange, on the
strict-K2 linear arena H in Sym^2(C^8). Post-hoc scoping computation (exact algebra plus numerical optimisation).

Record conventions (G_o13_groundwork.txt B.3-B.8): the spectral H potential is V_sp|_H = 2 c4 q - 2 c2 t, with
t = tr H H^dagger and q = tr (H H^dagger)^2 (RA l.110-116); a positive double trace gamma t^2 is absent from the a4
spectral action and appears only as a declared coupling (RA Thm 10.2's lambda_H; TJ's cone gamma). A heavy field adds
-kappa F(H), F = || P_(35,5)(H (x) H) ||^2 (o13_atlas_lib.py; F = |H|^4 exactly on pure points).
At fixed t = 1 the quartic is v(H) = 2 c4 q(H) + gamma - kappa F(H).
 - Alignment: D5 (q = F = 1) is the fixed-norm minimum iff kappa >= 2 c4 rho, rho = sup_H (1 - q(H)) / (1 - F(H)).
 - Boundedness along the SM ray: v(D5) = 2 c4 + gamma - kappa > 0. (The heavy field's own quartic, which can bound
   the full theory beyond this edge (TJ l.212-213), is not modelled: this is the tree-level EFT statement.)
 - So an EFT window needs gamma > 2 c4 (rho - 1). rho is found from the representatives, the transverse directions at D5
   (the local ratio of curvatures, which is the tachyon-lifting condition) and a global search.
"""
import os
import sys
import math
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
sys.path.insert(0, HERE)
import numpy as np                      # noqa: E402
from scipy.optimize import minimize     # noqa: E402
import o13_atlas_lib as L               # noqa: E402

rng = np.random.default_rng(1314)
checks = []
T0 = time.time()


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


C4, C2, P = L.casimir_blocks('pp')
C4 = (C4 + C4.conj().T) / 2
C2 = (C2 + C2.conj().T) / 2
if np.trace(C4).real < 0:
    C4, C2 = -C4, -C2
w, U = np.linalg.eigh(C4 + 0.001 * C2)
sel = np.abs(w - (12.0 + 0.001 * 6.0)) < 1e-5            # SU(4) [4,0,0] (C = 12), SU(2)_R spin 2 (C = 6)
B35 = P @ U[:, sel]
check("M1 the (35,1,5) block has dimension 175", B35.shape[1] == 175, str(B35.shape))


def norm1(H):
    return H / np.linalg.norm(H)


def Fq(H):
    H = norm1(H)
    h = L.to_vec(H)
    F = float(np.real(np.vdot(B35.conj().T @ np.kron(h, h), B35.conj().T @ np.kron(h, h))))
    G = H @ H.conj().T
    q = float(np.real(np.trace(G @ G)))
    return F, q


LEP, UP, DN = 3, 0, 1
e4 = lambda i: np.eye(4, dtype=complex)[i]
e2 = lambda i: np.eye(2, dtype=complex)[i]
D5 = np.kron(np.outer(e4(LEP), e4(LEP)), np.outer(e2(UP), e2(UP)))
FD5, qD5 = Fq(D5)
check("M2 F = q = 1 on D5 (pure)", abs(FD5 - 1) < 1e-12 and abs(qD5 - 1) < 1e-12)
EPS2 = np.array([[0, 1], [-1, 0]], complex)
reps = {
    'linear-arena spread (eight equal Takagi values, I_8)': np.eye(8, dtype=complex),
    'cone spread (four equal Takagi values)': None,
    'S-invertible decuplet': np.kron(np.outer(e4(LEP), e4(LEP)), np.eye(2)),
    'rank-two colour T (x) up up^T': np.kron(np.outer(e4(LEP), e4(LEP)) + np.outer(e4(0), e4(0)), np.outer(e2(UP), e2(UP))),
    'colour sextet': np.kron(np.outer(e4(0), e4(1)) - np.outer(e4(1), e4(0)), EPS2),
    'real sextet (lepton-colour)': np.kron(np.outer(e4(LEP), e4(0)) - np.outer(e4(0), e4(LEP)), EPS2),
    'colour rank 4 decuplet (I_4 (x) up up^T)': np.kron(np.eye(4), np.outer(e2(UP), e2(UP))),
}
X = np.zeros((4, 2), complex)
X[LEP, UP] = X[0, DN] = 1 / math.sqrt(2)
reps['cone spread (four equal Takagi values)'] = L.composite(X)
print("\nrepresentative                                   F       q      (1 - q)/(1 - F)")
rho_reps = 0.0
for k, H in reps.items():
    F, q = Fq(H)
    ratio = (1 - q) / (1 - F) if 1 - F > 1e-12 else math.inf
    rho_reps = max(rho_reps, ratio)
    print(f"   {k:46s} {F:6.3f}  {q:6.3f}   {ratio:7.4f}")

# local ratios along transverse directions at D5 (cone colour, linear kappa and eta, charge)
dirs = []
for c in range(3):
    for ph in (1.0, 1j):
        Y = np.zeros((4, 2), complex)
        Y[LEP, UP] = 1.0
        Yd = np.zeros((4, 2), complex)
        Yd[c, DN] = ph
        dirs.append(('cone colour', lambda t, Yd=Yd: L.composite(np.array(Y) + t * Yd)))
for c in range(3):
    for ph in (1.0, 1j):
        dirs.append(('lin kappa', lambda t, c=c, ph=ph: np.kron(np.outer(e4(LEP), e4(LEP)) + ph * t * np.outer(e4(c), e4(c)),
                                                               np.outer(e2(UP), e2(UP)))))
for (c, d) in [(LEP, 0), (LEP, 1), (LEP, 2), (0, 1), (0, 2), (1, 2)]:
    for ph in (1.0, 1j):
        A = np.outer(e4(c), e4(d)) - np.outer(e4(d), e4(c))
        dirs.append(('lin eta', lambda t, A=A, ph=ph: D5 + ph * t * np.kron(A, EPS2)))
for ph in (1.0, 1j):
    dirs.append(('charge', lambda t, ph=ph: np.kron(np.outer(e4(LEP), e4(LEP)),
                                                     np.outer(e2(UP), e2(UP)) + ph * t * np.outer(e2(DN), e2(DN)))))
loc = {}
for nm, path in dirs:
    t = 1e-3
    Fp, qp = Fq(path(t))
    Fm, qm = Fq(path(-t))
    a = (2 - qp - qm) / t ** 2          # -(d2 q)
    b = (2 - Fp - Fm) / t ** 2          # -(d2 F)
    loc.setdefault(nm, []).append(a / b if b > 1e-9 else (math.inf if a > 1e-9 else 0.0))
print("\nlocal ratio (curvature of q)/(curvature of F) at D5, the tachyon-lifting threshold kappa/(2 c4):")
for nm, v in loc.items():
    print(f"   {nm:12s} max {max(v):.4f}  (over {len(v)} directions)")
rho_loc = max(max(v) for v in loc.values())


# global search for sup (1 - q)/(1 - F) on the unit sphere of Sym^2(C^8)
def neg_ratio(x):
    h = x[:36] + 1j * x[36:]
    H = L.to_mat(h)
    F, q = Fq(H)
    if 1 - F < 1e-9:
        return 0.0
    return -(1 - q) / (1 - F)


best = rho_reps
for k in range(60):
    if k < 30:
        x0 = rng.normal(size=72)
    else:                                   # near D5, to probe the local supremum
        h0 = L.to_vec(D5)
        x0 = np.concatenate([h0.real, h0.imag]) + 0.2 * rng.normal(size=72)
    r = minimize(neg_ratio, x0, method='L-BFGS-B', options={'maxiter': 400})
    best = max(best, -r.fun)
rho = max(best, rho_loc)
print(f"\nrho = sup (1 - q)/(1 - F): representatives {rho_reps:.4f}, local {rho_loc:.4f}, global search {best:.4f}")
print(f"EFT window for the (35,1,5) exchange alone: 2 c4 rho = {2 * rho:.3f} c4 <= kappa < 2 c4 + gamma, "
      f"which needs gamma > {2 * (rho - 1):.3f} c4")
check("M3 the window needs a positive double trace (rho > 1): no EFT window at gamma = 0, as TJ's CONE-NO-GO", rho > 1 + 1e-6,
      f"rho = {rho:.4f}")
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
