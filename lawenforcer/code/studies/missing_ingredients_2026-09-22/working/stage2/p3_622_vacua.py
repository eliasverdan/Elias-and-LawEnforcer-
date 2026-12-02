# P3 stage-2: vacua of a (6,2,2) field B (real 6x4, B -> O6 B O4^T) under Pati-Salam SO(6)xSO(4).
# Quartic PS-invariant potential: V = -m^2 tr(BB^T) + a (tr BB^T)^2 + b tr((BB^T)^2)  (epsilon invariants start at degree 6/8)
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def so(n):
    L = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n)); A[i, j] = 1; A[j, i] = -1; L.append(A)
    return L
S6, S4 = so(6), so(4)
def stab(B):
    cols = [(X @ B).ravel() for X in S6] + [(-B @ Y).ravel() for Y in S4]   # d/dt O6 B O4^T with O4 = exp(tY): -B Y (Y^T=-Y)
    M = np.array(cols).T
    r = np.linalg.matrix_rank(M, tol=1e-9)
    _, _, Vt = np.linalg.svd(M); ker = Vt[r:]
    # dimension of kernel restricted to so(6) directions only (pure colour part)
    M6 = np.array([(X @ B).ravel() for X in S6]).T
    k6 = 15 - np.linalg.matrix_rank(M6, tol=1e-9)
    return 21 - r, k6
Beq = np.vstack([np.eye(4), np.zeros((2, 4))])          # equal singular values (b > 0 minimum)
B1 = np.zeros((6, 4)); B1[0, 0] = 1                     # rank one (b < 0 minimum)
for nm, B in [("equal singular values (b>0)", Beq), ("rank one (b<0)", B1)]:
    d, k6 = stab(B)
    P(f"{nm}: stabiliser dim in so(6)+so(4) = {d}; pure-so(6) part = {k6} (su(3) would need >= 8 inside so(6)~su(4))")
# minimise over singular values s1..s4 to confirm the two phases
from scipy.optimize import minimize
for b in (0.5, -0.2):
    f = lambda s: -np.sum(s**2) + 1.0 * np.sum(s**2)**2 + b * np.sum(s**4)
    best = min((minimize(f, np.random.default_rng(i).uniform(0, 1, 4)) for i in range(40)), key=lambda r: r.fun)
    P(f"b={b}: minimising singular values = {np.round(np.sort(np.abs(best.x)), 4)}")
P("(6,2,2) under SU(3)xU(1)_{B-L}: 6 -> 3 + 3bar (B-L = -+2/3): no colour singlet, so every vacuum B != 0 breaks colour")
open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out))
