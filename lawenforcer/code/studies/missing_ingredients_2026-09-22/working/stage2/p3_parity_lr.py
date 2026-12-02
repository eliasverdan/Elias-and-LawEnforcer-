# P3 stage-2: does spacetime parity act on the fibre V = Sym^2(T*X) as left-right parity?
# Explicit Clifford computation in Cl(6,4) (fibre) and Cl(7,7) (total space, base Cl(1,3)).
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from functools import reduce
out = []
def P_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex); I2 = np.eye(2)
def kron(*m): return reduce(np.kron, m)
def cliff(sig):
    # sig: list of +1/-1 ; returns gammas with g_a^2 = sig_a, via Jordan-Wigner (n even)
    n = len(sig); assert n % 2 == 0; k = n // 2
    E = []
    for j in range(k):
        E.append(kron(*([s3] * j + [s1] + [I2] * (k - j - 1))))
        E.append(kron(*([s3] * j + [s2] + [I2] * (k - j - 1))))
    return [e if sg > 0 else 1j * e for e, sg in zip(E, sig)]
def chir(g):
    G = reduce(np.matmul, g); G2 = G @ G
    c = G2[0, 0]; G = G / np.sqrt(c); assert np.allclose(G @ G, np.eye(G.shape[0])); return G

# ---- fibre: adapted basis 0..5 = V+ (5 shears, positive scalar), 6,7,8 = shifts, 9 = negative scalar ----
eta = np.array([1.] * 6 + [-1.] * 4)
g = cliff(list(eta)); d = g[0].shape[0]
for a in range(10):
    for b in range(10):
        ac = g[a] @ g[b] + g[b] @ g[a]
        assert np.allclose(ac, 2 * (eta[a] if a == b else 0) * np.eye(d))
Gam = chir(g)
P_("Cl(6,4): spinor dim", d, "; chirality squares to 1, half-spin dims", int(round(np.trace(np.eye(d) + Gam).real / 2)), int(round(np.trace(np.eye(d) - Gam).real / 2)))
def rho(a, b):   # spinor image of the rotation generator in the (a,b) plane: (1/2) g_a g_b  (a != b)
    return 0.5 * g[a] @ g[b]
# su(2)_L, su(2)_R inside so(4) on indices (6,7,8,9); self-dual / anti-self-dual
sh = [6, 7, 8]; c4 = 9
def Jpm(i, s):
    j, k = (i + 1) % 3, (i + 2) % 3
    return 0.5 * (rho(sh[j], sh[k]) + s * rho(sh[i], c4))
JA = [Jpm(i, +1) for i in range(3)]; JB = [Jpm(i, -1) for i in range(3)]
comm = max(np.abs(A @ B - B @ A).max() for A in JA for B in JB)
P_("[su2_A, su2_B] max =", comm)
CA = sum(A @ A for A in JA); CB = sum(B @ B for B in JB)
# so(6) Cartan on V+ planes (0,1),(2,3),(4,5)
H = 1.0 * rho(0, 1) + 2.0 * rho(2, 3) + 3.0 * rho(4, 5)
def proj(M, val, tol=1e-8):
    w, U = np.linalg.eigh((M + M.conj().T) / 2) if np.allclose(M, M.conj().T) else np.linalg.eig(M)
    return U[:, np.abs(w - val) < tol]
Pp = (np.eye(d) + Gam) / 2; Pm = (np.eye(d) - Gam) / 2
# restrict Casimirs to each chirality
def subspace(Pr, C, val):
    # vectors in range(Pr) with C v = val v
    w, U = np.linalg.eig(Pr @ C @ Pr + 10 * (np.eye(d) - Pr))
    return U[:, np.abs(w - val) < 1e-6]
# anti-hermitian generators: Casimir sum J^2 = -j(j+1)
for nm, Pr in [("16 (Gamma=+1)", Pp), ("16bar (Gamma=-1)", Pm)]:
    wa = np.round(np.linalg.eigvals(Pr @ CA @ Pr)[np.abs(np.diag(Pr).real) >= 0].real, 6)
    A_ = subspace(Pr, CA, -0.75); B_ = subspace(Pr, CB, -0.75)
    P_(f"{nm}: dim with su2_A doublet = {A_.shape[1]}, with su2_B doublet = {B_.shape[1]}")
# parity on V: x -> (t, -x): h00 +, h0i -, hij + => on adapted basis: +1 on 0..5, -1 on shifts 6,7,8, +1 on 9
Pv = np.diag([1.] * 6 + [-1.] * 3 + [1.])
P_("parity on V: det on V+ =", np.prod(np.diag(Pv)[:6]), ", det on V- =", np.prod(np.diag(Pv)[6:]), "=> component of O(6,4) with (det+,det-) = (+1,-1)")
# time reversal on V: t -> -t: same signs (h00 +, h0i -, hij +)
P_("time reversal on V: identical matrix to parity (h0i odd, h00 and hij even); PT acts trivially on V")
Phat = g[6] @ g[7] @ g[8]
# twisted adjoint check: Phat g(v) Phat^-1 = -g(Pv)
Pinv = np.linalg.inv(Phat)
tw = max(np.abs(Phat @ g[a] @ Pinv + Pv[a, a] * g[a]).max() for a in range(10))
P_("Pin lift Phat = g6 g7 g8: |Phat g_a Phat^-1 + g(P e_a)| max =", tw, "(twisted adjoint = P)")
P_("Phat anticommutes with chirality:", np.allclose(Phat @ Gam, -Gam @ Phat), " => 16 <-> 16bar")
# commutes with so(6) spinor generators (P fixes V+ pointwise)
c6 = max(np.abs(Phat @ rho(a, b) - rho(a, b) @ Phat).max() for a in range(6) for b in range(6) if a != b)
P_("Phat commutes with spin(6) (colour SU(4)) generators: max comm =", c6)
# maps su2_A -> su2_B
sw = max(np.abs(Phat @ JA[i] @ Pinv - JB[i]).max() for i in range(3))
P_("Phat J_A Phat^-1 = J_B : max dev =", sw, " => SU(2)_L <-> SU(2)_R")
# explicit: image of the (4,2,1) part of 16 lies in the (4,1,2) part of 16bar with the same SU(4) weights
A16 = subspace(Pp, CA, -0.75); img = Phat @ A16
inB16bar = np.linalg.norm(img - subspace(Pm, CB, -0.75) @ np.linalg.lstsq(subspace(Pm, CB, -0.75), img, rcond=None)[0])
P_("Phat maps the su2_A-doublet part of 16 (dim", A16.shape[1], ") into the su2_B-doublet part of 16bar: residual", inB16bar)
def Hweights(Vs):
    Q, _ = np.linalg.qr(Vs); M = Q.conj().T @ H @ Q
    return np.sort(np.round((np.linalg.eigvals(M) / 1j).real, 6))
P_("SU(4) Cartan weights (x2) on (A-doublet in 16):   ", Hweights(A16))
P_("SU(4) Cartan weights (x2) on (B-doublet in 16bar):", Hweights(subspace(Pm, CB, -0.75)))
P_("SU(4) Cartan weights (x2) on (B-doublet in 16):   ", Hweights(subspace(Pp, CB, -0.75)))
P_(" => labelling su2_A = SU(2)_L: 16 = (4,2,1)+(4bar,1,2) and Phat: (4,2,1) -> (4,1,2) (same SU(4) weights): left-right parity")

# ---- total space Cl(7,7) = Cl(1,3) (base, time +) graded-tensor Cl(6,4) ----
gb = cliff([1, -1, -1, -1]); Gb = chir(gb)
I4 = np.eye(4); I32 = np.eye(32)
G14 = [np.kron(x, I32) for x in gb] + [np.kron(Gb, y) for y in g]
for a in range(14):
    for b in range(a + 1, 14):
        assert np.allclose(G14[a] @ G14[b] + G14[b] @ G14[a], 0)
Gtot = chir(G14)
P_("Cl(7,7) built: dim", G14[0].shape[0], "; total chirality ok")
# parity on X: flips x1,x2,x3 -> lift gb1 gb2 gb3 (x) ; on V: Phat. Total lift = product of the 6 gammas
Ptot = G14[1] @ G14[2] @ G14[3] @ G14[4 + 6] @ G14[4 + 7] @ G14[4 + 8]
P_("P_total lift commutes with total chirality:", np.allclose(Ptot @ Gtot, Gtot @ Ptot), " => the Majorana-Weyl content (2,16)+(2bar,16bar) is mapped to itself")
# which blocks: base chirality Gb (x) 1 and fibre chirality 1 (x) Gam (in graded product the fibre chirality is Gb^? ); use
Gbase = np.kron(Gb, I32); Gfib = np.kron(np.eye(4), Gam)
P_("  P_total anticommutes with base chirality:", np.allclose(Ptot @ Gbase, -Gbase @ Ptot), "; with fibre chirality:", np.allclose(Ptot @ Gfib, -Gfib @ Ptot))
P_("  => (2,16) <-> (2bar,16bar): left-handed (4,2,1) <-> right-handed (4,1,2), the LR-model parity, as a symmetry of the total-space spinor bundle")
Ttot = G14[0] @ G14[4 + 6] @ G14[4 + 7] @ G14[4 + 8]
P_("T_total lift (time + the three shift directions) commutes with total chirality:", np.allclose(Ttot @ Gtot, Gtot @ Ttot))
open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out))
