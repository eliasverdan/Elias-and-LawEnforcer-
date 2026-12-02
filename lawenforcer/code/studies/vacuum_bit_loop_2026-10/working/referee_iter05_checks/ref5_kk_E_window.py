"""Referee check for ITER_05 I5-02's C2'' label ("insufficient"): with H H^dagger-aligned (15,1,1) and (15,1,3)
couplings and NO (1,1,3) (the record's KK representation content), is there a gamma = 0 window for the maximally
entangled point E instead (i.e. does the content select AGAINST D5)?
Same density-matrix reduction as ref5_windows.py: Q = b q - W is linear in (q, pA, pB); E-side rays from the valid
inequalities pB >= 1/2, pA >= q/2, |pA - pB| <= 1 - q, q <= 1: E2 (-1,-1/2,0), Sinv (-1,1,0), D5 (0,1,1), and
(-1,-1/2,1/2). With c3 = 0 the E window conditions are
   (E2)  c1 + 3 c13 > 4b,   (Sinv)  3 c13 - c1 > 2b,   (D5)  3 c13 > 2 c1,   (ray 3)  c1/4 + 7 c13/8 > b,
   bounded at E:  c1/8 + 3 c13/4 + d < b.
Example: (c1, c13) = (1.0, 1.05) b. Checked by direct global minimisation over density matrices.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
import time

sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

rng = np.random.default_rng(5171021)
T0 = time.time()


def purities(rho):
    r4 = rho.reshape(4, 2, 4, 2)
    rA = np.einsum('iaja->ij', r4)
    rB = np.einsum('iaib->ab', r4)
    return np.trace(rho @ rho).real, np.trace(rA @ rA).real, np.trace(rB @ rB).real, rA, rB


def lin_coeffs(c1, c3, c13, d, gamma=0.0, b=1.0):
    return b - c13, -(c1 - c13) / 2, -(c3 - c13) / 4, gamma + (c1 + c3 - c13) / 8 - d


def Q_and_grad(x, co):
    M = (x[:64] + 1j * x[64:]).reshape(8, 8)
    n = np.trace(M @ M.conj().T).real
    rho = M @ M.conj().T / n
    q, pA, pB, rA, rB = purities(rho)
    Qv = co[0] * q + co[1] * pA + co[2] * pB + co[3]
    Lam = 2 * (co[0] * rho + co[1] * np.kron(rA, np.eye(2)) + co[2] * np.kron(np.eye(4), rB))
    Lt = Lam - np.trace(Lam @ rho).real * np.eye(8)
    g = 2 / n * (Lt @ M)
    return Qv, np.concatenate([g.real.reshape(64), g.imag.reshape(64)])


def gmin(co, n=40):
    best, bx = np.inf, None
    for _ in range(n):
        r = minimize(Q_and_grad, rng.normal(size=128), args=(co,), jac=True, method='L-BFGS-B',
                     options={'maxiter': 3000, 'gtol': 1e-12, 'ftol': 1e-15})
        if r.fun < best:
            best, bx = r.fun, r.x
    M = (bx[:64] + 1j * bx[64:]).reshape(8, 8)
    rho = M @ M.conj().T
    rho /= np.trace(rho).real
    return best, purities(rho)[:3]


tE = (1.0, 0.5, 0.5)
tD5 = (1.0, 1.0, 1.0)
print("(c1, c13) with c3 = d = 0; predicted E window iff all E-side conditions and boundedness hold")
nmatch, ntot = 0, 0
for c1, c13 in ((1.0, 1.05), (0.9, 1.1), (1.2, 1.05), (0.5, 1.2), (1.0, 1.0), (2.0, 1.4), (0.8, 1.3), (1.3, 0.95)):
    conds = [c1 + 3 * c13 - 4, 3 * c13 - c1 - 2, 3 * c13 - 2 * c1, c1 / 4 + 7 * c13 / 8 - 1, 1 - c1 / 8 - 3 * c13 / 4]
    pred = all(z > 0 for z in conds)
    co = lin_coeffs(c1, 0.0, c13, 0.0)
    mQ, trip = gmin(co)
    QE = co[0] * tE[0] + co[1] * tE[1] + co[2] * tE[2] + co[3]
    QD5 = co[0] + co[1] + co[2] + co[3]
    num = QE > 0 and mQ > QE - 1e-9 and np.allclose(trip, tE, atol=1e-5)
    ntot += 1
    nmatch += (num == pred)
    print(f"   ({c1:.2f}, {c13:.2f}): predicted E window {pred}; numerics: min Q {mQ:+.5f} at {tuple(round(z, 4) for z in trip)}, "
          f"Q(E) {QE:+.5f}, Q(D5) {QD5:+.5f} -> E window {num}")
print(f"\n{nmatch}/{ntot} agree; an E window with c3 = 0 at (1.0, 1.05) means the KK-type content can select AGAINST D5 "
      f"at gamma = 0  ({time.time() - T0:.0f} s)")
