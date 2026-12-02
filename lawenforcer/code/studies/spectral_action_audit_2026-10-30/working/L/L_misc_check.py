"""
Auditor L, 30 Oct 2026.  Small checks for L9 and for record wording.

 (1) RS prop:doublet (uses the spectral density of lem:density): with H = w e_nu e_nu^T,
     c_up - c_down = (Lambda^2/pi^2) int_0^{w^2/Lambda^2} f(v) dv, for a sign-changing f too.
     Own D_E; density (Lambda^4/4pi^2) sum F(mu/Lambda^2), Lambda = 1.
     Control: the same formula with F in place of f must fail.
 (2) orch_lock_check.py's 40 random cutoffs: how many are sign-changing? (RS/LOCK say 34 of 40;
     RA sec7_spectral l.673-674 and SYNTHESIS l.28 say "forty random sign-changing cutoffs").
     Replays the script's RNG draws only (no integrals).
 (3) SM vacuum with phi != 0 versus the bound V >= 32 min F (any cutoff with f(0) > 0): strict.
"""
import numpy as np
from scipy import integrate

def DE(phi, H):
    blk = np.zeros((4, 4), complex); blk[0:2, 2:4] = phi; blk[2:4, 0:2] = phi.conj().T
    A = np.kron(np.eye(4), blk)
    T = np.zeros((16, 8))
    for I in range(4):
        for a in range(2):
            T[4 * I + 2 + a, 2 * I + a] = 1.0
    Mm = T @ H @ T.T
    return np.block([[A, Mm], [Mm.conj().T, A.conj()]])

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# (1)
f = lambda v: np.exp(-v) * np.cos(4 * v)                         # sign-changing
def F(m):
    z = 1 - 4j
    return np.real(np.exp(-z * m) / z ** 2)                      # int_m^inf (v-m) e^{-v} cos 4v dv
def dens(phi, H):
    ev = np.linalg.eigvalsh(DE(phi, H)) ** 2
    return np.sum(F(ev)) / (4 * np.pi ** 2)
for w in [0.4, 0.9, 1.5]:
    e_nu = np.zeros(8); e_nu[6] = 1.0                           # (colour 4, R-up) -> index 2*3+0
    H = w * np.outer(e_nu, e_nu)
    h = 1e-3
    def coef(col):
        phi = np.zeros((2, 2), complex); phi[0, col] = h       # one entry of the column coupling to R-slot col
        return (dens(phi, H) - dens(np.zeros((2, 2)), H)) / h ** 2
    cu, cd = coef(0), coef(1)
    pred = integrate.quad(f, 0, w * w)[0] / np.pi ** 2
    ctl = integrate.quad(lambda v: F(v), 0, w * w)[0] / np.pi ** 2
    P("(1) w = %.2f : c_up - c_down (FD) = %+.6e ; (1/pi^2) int_0^{w^2} f = %+.6e ; control with F: %+.6e" % (w, cu - cd, pred, ctl))
P("    (one bidoublet entry; the formula counts one entry's m^2 coefficient, as in the RS proof)")

# (2)
rng = np.random.default_rng(20260922)
M = 0.3; n_sc = 0; kinds = []
for trial in range(40):
    if trial % 2 == 0:
        A = rng.uniform(0.5, 6.0); c = rng.uniform(0.0, M); w = rng.uniform(0.02, 0.3)
        v = np.linspace(0, 20, 200001)
        sc = np.min(np.exp(-v) - A * np.exp(-((v - c) / w) ** 2)) < 0
        kinds.append(("dip", sc))
    else:
        A = rng.uniform(0.5, 3.0); k = rng.uniform(2.0, 40.0)
        sc = A > 1.0
        kinds.append(("osc", sc))
    n_sc += sc
P("(2) orch_lock_check.py random cutoffs: %d of 40 sign-changing (dip: %d/20, osc: %d/20)"
  % (n_sc, sum(s for kd, s in kinds if kd == "dip"), sum(s for kd, s in kinds if kd == "osc")))

# (3) SM-like vacuum with phi != 0: V(SM) - 32 min F > 0 for f(0) > 0
f2 = lambda v: 2 * np.exp(-2 * v) - np.exp(-v)                    # f(0) = 1 > 0, sign-changing, f2 = 0
F2 = lambda m: 0.5 * np.exp(-2 * m) - np.exp(-m)
grid = np.linspace(0, 20, 200001); Fmin = F2(grid).min()
e_nu = np.zeros(8); e_nu[6] = 1.0
for (wR, mt, mb) in [(1.0, 0.1, 0.02), (0.3, 1e-3, 1e-4), (1.2, 0.5, 0.3)]:
    ev = np.linalg.eigvalsh(DE(np.diag([mt, mb]).astype(complex), wR * np.outer(e_nu, e_nu))) ** 2
    P("(3) SM-like vacuum w = %.2f, (m_up, m_dn) = (%.0e, %.0e): V - 32 min F = %+.4e (> 0: never a global minimum)"
      % (wR, mt, mb, np.sum(F2(ev)) - 32 * Fmin))

open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
