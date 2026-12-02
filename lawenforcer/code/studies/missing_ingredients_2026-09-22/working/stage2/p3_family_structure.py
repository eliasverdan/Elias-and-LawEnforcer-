# P3 stage-2: (a) commutant of Pati-Salam spin(6)+spin(4) on the Cl(6,4) spinor module (any family group?)
# (b) soldering-vacuum stabiliser in PS x Lorentz; (c) A1+++ low-level data (level 1 sl(4) rep, Lorentz singlets)
# (d) family multiplicities from Clifford enlargements Spin(10+2m) -> Spin(10) x Spin(2m)
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from functools import reduce
from itertools import product
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
def kron(*m): return reduce(np.kron, m)
def cliff(sig):
    k = len(sig) // 2; E = []
    for j in range(k):
        E.append(kron(*([s3] * j + [s1] + [I2] * (k - j - 1)))); E.append(kron(*([s3] * j + [s2] + [I2] * (k - j - 1))))
    return [e if sg > 0 else 1j * e for e, sg in zip(E, sig)]
g = cliff([1] * 6 + [-1] * 4); d = 32
gens = [0.5 * g[a] @ g[b] for a in range(6) for b in range(a + 1, 6)] + [0.5 * g[a] @ g[b] for a in range(6, 10) for b in range(a + 1, 10)]
# commutant: X with [X, T] = 0 for all T
M = np.vstack([np.kron(np.eye(d), T) - np.kron(T.T, np.eye(d)) for T in gens])
sv = np.linalg.svd(M, compute_uv=False)
P("(a) complex dimension of the commutant of spin(6)+spin(4) on the 32-dim Cl(6,4) spinor module:", int(sum(sv < 1e-9)),
  "(4 = four inequivalent irreducibles (4,2,1),(4b,1,2),(4b,2,1),(4,1,2), each once: abelian, no family group)")
# (b) soldering stabiliser: computed in p3_fibre_algebra.py: dim(Lorentz image cap k) = 3 -> diag SO(3) only
P("(b) soldering vacuum sigma_0: E = V: stabiliser in (so(6)+so(4)) x so(1,3) = {(rho(X), X): rho(X) in k} = rotations, dim 3")
P("    (from p3_fibre_algebra_output.txt: dim(Lorentz image cap k) = 3; boosts have zero k-part)")
# (c) A1+++ : Cartan matrix, level-1 sl(4) representation
A = np.array([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -2], [0, 0, -2, 2]])
P("(c) A1+++ Cartan matrix:", A.tolist(), " det =", round(np.linalg.det(A)), " eigenvalues", np.round(np.linalg.eigvalsh(A), 4))
lab = [-A[j, 3] for j in range(3)]
def weyl_dim_sl4(l):
    a1, a2, a3 = [x + 1 for x in l]
    return a1 * a2 * a3 * (a1 + a2) * (a2 + a3) * (a1 + a2 + a3) // 12
P("    level-1 sl(4) Dynkin labels", lab, "-> dim", weyl_dim_sl4(lab), "(symmetric R^{ab}: the dual graviton; Sym^2 = 9 + 1 under SO(1,3))")
P("    K(A1+++) at levels 0, +-1: so(1,3) (6) + 10 compact combinations; Lorentz singlets among them: 1 (the trace) -> centraliser of so(1,3) there is 1-dim (abelian)")
# (d) Clifford enlargement multiplicities
for m in range(1, 5):
    half = 2 ** (m - 1)
    P(f"(d) Spin({10+2*m}) half-spinor -> Spin(10) x Spin({2*m}): (16, {half}) + (16bar, {half}); chiral 16 families minus mirror = {half} - {half} = 0 (vectorlike) unless projected; multiplicities are powers of 2")
open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out))
