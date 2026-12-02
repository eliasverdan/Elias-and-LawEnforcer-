# P3 stage-2: explicit unbounded directions of every renormalisable SO(6,4)-invariant potential of the 54'
# (eta-selfadjoint traceless S on R^{6,4}).  V = -(m/2) t2 + (c/3) t3 + (l1/4) t2^2 + (l2/4) t4.
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
eta = np.diag([1.] * 6 + [-1.] * 4)
def blk(a, b, i, j):  # eta-selfadjoint on (e_i +, e_j -): [[a, b], [-b, a]] eigen a +- ib
    S = np.zeros((10, 10)); S[i, i] = a; S[j, j] = a; S[i, j] = b; S[j, i] = -b; return S
def diag(vals, idx):
    S = np.zeros((10, 10))
    for v, i in zip(vals, idx): S[i, i] = v
    return S
def inv(S): return [float(np.real(np.trace(np.linalg.matrix_power(S, k)))) for k in (2, 3, 4)]
def ok(S): return np.abs(S.T @ eta - eta @ S).max() < 1e-12 and abs(np.trace(S)) < 1e-12
def V(S, m, c, l1, l2):
    t2, t3, t4 = inv(S); return -m / 2 * t2 + c / 3 * t3 + l1 / 4 * t2**2 + l2 / 4 * t4

# family A (kills l2 > 0): two complex pairs z, -zbar with z = 1+i: t2 = 0, t3 = 0, t4 = -16
SA = blk(1, 1, 0, 6) + blk(-1, 1, 1, 7)
# family B (kills l2 < 0): real +-1 on positive vectors, imaginary pair +-i on a (1,1) plane: t2 = 0, t3 = 0, t4 = 4
SB = diag([1, -1], [2, 3]) + blk(0, 1, 0, 6)
# family C (kills c != 0 at l2 = 0): real (2,-1,-1) on positive vectors + imaginary pairs cancelling t2 = 6
SC = diag([2, -1, -1], [3, 4, 5]) + blk(0, np.sqrt(1.5), 0, 6) + blk(0, np.sqrt(1.5), 1, 7)
for nm, S in [("A", SA), ("B", SB), ("C", SC)]:
    P(f"family {nm}: eta-selfadjoint & traceless: {ok(S)}; (t2,t3,t4) = {np.round(inv(S), 10)}; eigenvalues {np.round(np.sort_complex(np.linalg.eigvals(S)), 4)}")
for (m, c, l1, l2) in [(1, 0, 1, 0.3), (1, 0, 1, -0.3), (1, 0.5, 1, 0), (1, -0.5, 1, 0), (1, -0.1, 1, 0.5)]:
    vals = {nm: [round(V(s * S, m, c, l1, l2), 2) for s in (1, 3, 10)] for nm, S in [("A", SA), ("B", SB), ("C", SC), ("-C", -SC)]}
    P(f"(m,c,l1,l2)=({m},{c},{l1},{l2}): V along s*S for s=1,3,10: {vals}")
P("=> for every (c, l2) != (0, 0) some real 54' direction has V -> -inf; for c = l2 = 0, V = V(t2) and its minimum set {t2 = m/l1}")
P("   is a 53-dimensional hypersurface containing orbits of every stabiliser type (not a PS orbit).")
# check the last claim: points with t2 = 1 of different stabiliser types
def stab_dim(S):
    L = []
    for a in range(10):
        for b in range(a + 1, 10):
            A = np.zeros((10, 10)); A[a, b] = 1; A[b, a] = -1; L.append(np.linalg.inv(eta) @ A)
    M = np.array([(X @ S - S @ X).ravel() for X in L]).T
    return 45 - np.linalg.matrix_rank(M, tol=1e-9)
cands = {
  "PS split (6,4)": diag([2] * 6 + [-3] * 4, range(10)),
  "SO(9)-type (9,1) on + vectors": diag([1] * 9 + [-9], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]),
  "SO(5,5)-type (5,5)": diag([1] * 5 + [-1] * 5, [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]),
  "complex+real (family B + 0.5 real)": SB + diag([0.7, -0.7], [4, 5]),
}
for nm, S in cands.items():
    t2 = inv(S)[0]; S1 = S / np.sqrt(t2)
    P(f"  t2=1 point '{nm}': stabiliser dim in so(6,4) = {stab_dim(S1)}")
open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out))
