#!/usr/bin/env python3
"""Referee checks for Scoping EDS (independent of eds.py; no import of eds.py).
Run: py -3.11 -I ref_eds.py   (user site added explicitly below because numpy lives there)
R1  S4 reproduced with a numerically chosen G-orthonormal basis (Gram eigenvectors, not hand-picked),
    the block class read as a component invariant in a RANDOM polarisation, an explicit Cl(6,4) with
    Gamma_a^2 = sign G, the lift checked as a genuine lift (twisted adjoint), and NEGATIVE CONTROLS.
R2  Pin+ check: rho = id + Sym^2 : O(4) -> SO(14); reflection lift square, 2pi-loop class.
R3  Fibre loop of Y_L: endpoint and component.
R4  Twist table recomputed from the stated maps (own construction), real dims even/odd.
R5  The script's PR2 random-point check: is it tautological?
"""
import site, sys, itertools
site.addsitedir(site.getusersitepackages())
sys.dont_write_bytecode = True
import numpy as np

rng = np.random.default_rng(777)
NP = NF = 0


def ck(label, cond, detail=""):
    global NP, NF
    NP += bool(cond); NF += (not cond)
    print(f"  [{'PASS' if cond else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""))


def expm(X, terms=60):
    # scaling and squaring
    n = max(0, int(np.ceil(np.log2(max(1e-16, np.abs(X).max() * X.shape[0])))) + 1)
    Y = X / 2 ** n
    R = np.eye(X.shape[0], dtype=X.dtype); T = np.eye(X.shape[0], dtype=X.dtype)
    for k in range(1, terms):
        T = T @ Y / k; R = R + T
    for _ in range(n):
        R = R @ R
    return R


# ------------------------------------------------------------ R1
print("[R1] S4 reproduced independently")
ETA = np.diag([1.0, -1, -1, -1]); LAM = -0.5
IDX = [(k, l) for k in range(4) for l in range(k, 4)]


def Emat(a):
    k, l = IDX[a]; E = np.zeros((4, 4)); E[k, l] = E[l, k] = 1.0; return E


def Gf(h, k, g=ETA):
    gi = np.linalg.inv(g)
    return np.trace(gi @ h @ gi @ k) + LAM * np.trace(gi @ h) * np.trace(gi @ k)


def coords(h):
    return np.array([h[k, l] for (k, l) in IDX])


Gram = np.array([[Gf(Emat(a), Emat(b)) for b in range(10)] for a in range(10)])
# random positive coordinate inner product -> eigen-basis that is NOT the hand-picked one
Qr = np.linalg.qr(rng.normal(size=(10, 10)))[0]
D, U = np.linalg.eigh(Gram)
F = U / np.sqrt(np.abs(D))            # columns: G-orthonormal basis (coordinates in E basis)
sig = np.sign(D)
print(f"  Gram signature: (+{int((sig>0).sum())}, -{int((sig<0).sum())})")
ck("signature (6,4) at eta, lambda=-1/2", ((sig > 0).sum(), (sig < 0).sum()) == (6, 4))
Bs = np.diag(sig)
ck("F^T Gram F = diag(sign)", np.allclose(F.T @ Gram @ F, Bs))
# Euclidean signature control: at g = 1 the DeWitt form is (9,1)
GramE = np.array([[Gf(Emat(a), Emat(b), np.eye(4)) for b in range(10)] for a in range(10)])
sE = np.sign(np.linalg.eigvalsh(GramE))
print(f"  [note] DeWitt at a POSITIVE form g=1: ({int((sE>0).sum())},{int((sE<0).sum())})")


def Sym2(A):
    return np.column_stack([coords(A @ Emat(a) @ A.T) for a in range(10)])


def inF(A):
    return np.linalg.solve(F, Sym2(A) @ F)


def block_class(M, g0):
    Mp = np.linalg.solve(g0, M @ g0)
    pos = np.where(sig > 0)[0]; neg = np.where(sig < 0)[0]
    return int(np.sign(np.linalg.det(Mp[np.ix_(pos, pos)]))), int(np.sign(np.linalg.det(Mp[np.ix_(neg, neg)])))


K = rng.normal(size=(10, 10)); K = 0.6 * (K - K.T)
g0 = expm(Bs @ K)                       # random element of SO0(6,4): moves the polarisation
ck("g0 is a G-isometry (random boost of the polarisation)", np.allclose(g0.T @ Bs @ g0, Bs))
refl = {"P1": np.diag([1, -1, 1, 1.0]), "P": np.diag([1, -1, -1, -1.0]), "T": np.diag([-1, 1, 1, 1.0]),
        "PT": -np.eye(4)}
# general improper Lorentz elements: boost * rotation * P, etc.
def lorentz_boost(r):
    v = rng.normal(size=3); v = r * v / np.linalg.norm(v)
    Kb = np.zeros((4, 4)); Kb[0, 1:] = v; Kb[1:, 0] = v
    Rb = np.zeros((4, 4)); w = rng.normal(size=3)
    Rb[1:, 1:] = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return expm(Kb) @ expm(Rb)
L0 = lorentz_boost(0.9)
ck("random L0 in SO+(3,1)", np.allclose(L0.T @ ETA @ L0, ETA) and np.linalg.det(L0) > 0 and L0[0, 0] > 0)
refl["L0*P*L0^-1*boost"] = lorentz_boost(0.4) @ refl["P"]
refl["boost*T"] = lorentz_boost(1.3) @ refl["T"]
expect = {"P1": (1, -1), "P": (1, -1), "T": (1, -1), "PT": (1, 1), "L0*P*L0^-1*boost": (1, -1), "boost*T": (1, -1)}
for nm, A in refl.items():
    M = inF(A)
    iso = np.allclose(M.T @ Bs @ M, Bs)
    bc = block_class(M, g0); bc0 = block_class(M, np.eye(10))
    ck(f"{nm}: Sym^2 is a G-isometry; block class (random pol.) {bc} = (std pol.) {bc0} = expected {expect[nm]}",
       iso and bc == bc0 == expect[nm])

# Clifford Cl(6,4) with Gamma_a^2 = sig_a (own Jordan-Wigner, reversed order)
X2 = np.array([[0, 1], [1, 0]], complex); Y2 = np.array([[0, -1j], [1j, 0]]); Z2 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)
def jw(n):
    m = n // 2; out = []
    for k in range(m):
        for P_ in (Y2, X2):
            mats = [I2] * (m - k - 1) + [P_] + [Z2] * k
            M = mats[0]
            for A in mats[1:]:
                M = np.kron(M, A)
            out.append(M)
    return out
Eu = jw(10)
Gam = [Eu[a] * (1 if sig[a] > 0 else 1j) for a in range(10)]
ck("Cl(6,4) relations {G_a,G_b} = 2 sig_a delta_ab",
   all(np.allclose(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * sig[a] * (a == b) * np.eye(32)) for a in range(10) for b in range(10)))
chir = np.eye(32, dtype=complex)
for g in Gam:
    chir = chir @ g
chir = chir / np.sqrt((chir @ chir)[0, 0])
ck("chirality squares to 1", np.allclose(chir @ chir, np.eye(32)))
def cl(v):
    return sum(v[a] * Gam[a] for a in range(10))
pos = np.where(sig > 0)[0]; neg = np.where(sig < 0)[0]
def sd_asd(nvecs):
    e = [Gam[i] for i in nvecs]
    b = lambda i, j: e[i] @ e[j]
    SD = [b(0, 1) + b(2, 3), b(0, 2) - b(1, 3), b(0, 3) + b(1, 2)]
    AS = [b(0, 1) - b(2, 3), b(0, 2) + b(1, 3), b(0, 3) - b(1, 2)]
    return SD, AS
def resid(Mx, basis):
    A = np.column_stack([x.reshape(-1) for x in basis])
    c, *_ = np.linalg.lstsq(A, Mx.reshape(-1), rcond=None)
    return float(np.abs(A @ c - Mx.reshape(-1)).max())
SD, AS = sd_asd(neg)
sp6 = [Gam[a] @ Gam[b] for a, b in itertools.combinations(pos, 2)]

def lift_of(M):
    """Cartan-Dieudonne style lift of an isometry that is a product of reflections in its -1 eigenspace
    (valid when M is a G-orthogonal involution): product of Clifford images of a G-orthonormal basis of ker(M+1)."""
    w, V = np.linalg.eig(M)
    Vm = np.real(V[:, np.abs(w + 1) < 1e-8])
    # G-orthonormalise (Gram-Schmidt in the indefinite form; the -1 space is nondegenerate)
    vs = []
    for v in Vm.T:
        for u in vs:
            v = v - (u @ Bs @ v) / (u @ Bs @ u) * u
        vs.append(v / np.sqrt(abs(v @ Bs @ v)))
    Lh = np.eye(32, dtype=complex)
    for v in vs:
        Lh = Lh @ cl(v)
    return Lh, len(vs)

for nm in ("P1", "P", "T", "PT"):
    M = inF(refl[nm])
    ck(f"{nm}: Sym^2 acts as an involution preserving the eigen-polarisation",
       np.allclose(M @ M, np.eye(10)) and np.allclose(M[np.ix_(pos, neg)], 0))
    Lh, k = lift_of(M)
    Li = np.linalg.inv(Lh)
    genuine = all(np.allclose(Lh @ Gam[a] @ Li, (-1) ** k * cl(M[:, a])) for a in range(10))
    ck(f"{nm}: L Gamma(w) L^-1 = (-1)^k Gamma(Mw) (genuine lift, k={k})", genuine)
    anti = np.allclose(Lh @ chir, -chir @ Lh); comm = np.allclose(Lh @ chir, chir @ Lh)
    d6 = max(resid(Lh @ x @ Li, sp6) for x in sp6)
    sw = max(max(resid(Lh @ x @ Li, AS) for x in SD), max(resid(Lh @ x @ Li, SD) for x in AS))
    kp = max(max(resid(Lh @ x @ Li, SD) for x in SD), max(resid(Lh @ x @ Li, AS) for x in AS))
    s2 = Lh @ Lh
    sq = int(np.round(s2[0, 0].real)) if np.allclose(s2, s2[0, 0] * np.eye(32)) else None
    if nm == "PT":
        ck("PT: lift is trivial (k=0), commutes with chirality, keeps SD and ASD", k == 0 and comm and kp < 1e-9)
    else:
        ck(f"{nm}: anticommutes with chirality; spin(6) kept; SD<->ASD swapped; lift^2={sq} (e^2=signG)",
           anti and d6 < 1e-9 and sw < 1e-9 and sq == 1, f"d6 {d6:.1e} swap {sw:.1e}")
# negative controls: an orientation-preserving element of SO(4) on V- must NOT swap
R = np.eye(10); i, j = neg[0], neg[1]; R[i, i] = R[j, j] = 0; R[i, j] = -1; R[j, i] = 1   # pi/2 rotation in V-
Lr = expm(np.pi / 4 * Gam[i] @ Gam[j] * (-1 if sig[i] < 0 else 1))
Lri = np.linalg.inv(Lr)
sw_r = max(resid(Lr @ x @ Lri, AS) for x in SD); kp_r = max(resid(Lr @ x @ Lri, SD) for x in SD)
ck("NEGATIVE CONTROL: rotation in V- keeps SD (swap test fails as it should)", sw_r > 0.1 and kp_r < 1e-9,
   f"swap resid {sw_r:.2f}, keep resid {kp_r:.1e}")
Mc = np.eye(10); Mc[pos[0], pos[0]] = -1; Mc[neg[0], neg[0]] = -1
Lc, kc = lift_of(Mc); Lci = np.linalg.inv(Lc)
d6c = max(resid(Lc @ x @ Lci, sp6) for x in sp6)
ck("NEGATIVE CONTROL: a (-1,-1)-class element is even (commutes with chir) - the chirality test discriminates",
   np.allclose(Lc @ chir, chir @ Lc))

# ------------------------------------------------------------ R2
print("\n[R2] Pin+ : rho = id + Sym^2 on O(4) (Euclidean)")
r = np.diag([-1.0, 1, 1, 1])
def sym2_full(A):
    n = A.shape[0]; idx = [(k, l) for k in range(n) for l in range(k, n)]
    S = np.zeros((len(idx), len(idx)))
    for c, (k, l) in enumerate(idx):
        E = np.zeros((n, n)); E[k, l] = E[l, k] = 1.0
        Fm = A @ E @ A.T
        S[:, c] = [Fm[i, j] for (i, j) in idx]
    return S
S_r = sym2_full(r)
nflip = 1 + int((np.diag(S_r) < 0).sum())
print(f"  rho(r) flips {nflip} directions (1 in R^4, {nflip-1} in Sym^2); det rho = {np.linalg.det(S_r)*np.linalg.det(r):+.0f}")
ck("rho(reflection) in SO(14) flipping an even number (4) of directions -> lift squares to +1 in both conventions "
   "(Pin+ only; a Pin- lift would need square -1)", nflip == 4)
# 2pi loop class of Sym^2: sum of positive weights of the generator mod 2
Jg = np.zeros((4, 4)); Jg[1, 2] = -1; Jg[2, 1] = 1
Sg = (sym2_full(expm(1e-6 * Jg)) - np.eye(10)) / 1e-6
wts = np.sort(np.abs(np.linalg.eigvals(Sg).imag))[::2]
print(f"  weights of the (1,2) rotation on Sym^2 R^4: {np.round(wts, 3)} -> class {int(round(wts.sum())) % 2}")
ck("Sym^2 of the 2pi loop is trivial in pi_1 SO(10); rho(2pi loop) has class 1 -> Spin(4)->Spin(14) sends -1 to -1",
   int(round(wts.sum())) % 2 == 0)

# ------------------------------------------------------------ R3
print("\n[R3] Fibre loop of Y_L")
th = np.pi
Rpi = np.eye(4); Rpi[0, 0] = Rpi[1, 1] = np.cos(th); Rpi[0, 1] = -np.sin(th); Rpi[1, 0] = np.sin(th)
ck("R(pi) eta R(pi)^T = eta (closed loop in the fibre)", np.allclose(Rpi @ ETA @ Rpi.T, ETA))
ck("R(pi) in SO(3,1), det +1, time-reversing (PT component, with -1)",
   np.allclose(Rpi.T @ ETA @ Rpi, ETA) and np.linalg.det(Rpi) > 0 and Rpi[0, 0] < 0)

# ------------------------------------------------------------ R4
print("\n[R4] Twist table from the stated maps (own construction)")
def even_odd(dim_real, P):
    tr = np.trace(P); return int(round((dim_real + tr) / 2)), int(round((dim_real - tr) / 2))
# R+L: swap of two complex 30-dim spaces -> real 120
Pswap = np.block([[np.zeros((60, 60)), np.eye(60)], [np.eye(60), np.zeros((60, 60))]])
print("  R+L:", even_odd(120, Pswap))
# Phi -> Phi^dag on 2x2 complex, real coordinates
def realmap(f, shape, basis_proj=None):
    n = int(np.prod(shape)); cols = []
    basis = []
    for k in range(n):
        for z in (1, 1j):
            x = np.zeros(n, complex); x[k] = z; basis.append(x.reshape(shape))
    if basis_proj is not None:
        basis = [basis_proj(b) for b in basis]
    B = np.column_stack([np.concatenate([b.real.ravel(), b.imag.ravel()]) for b in basis])
    rank = np.linalg.matrix_rank(B)
    Ub = np.linalg.svd(B)[0][:, :rank]
    img = np.column_stack([np.concatenate([f(b).real.ravel(), f(b).imag.ravel()]) for b in
                           [ (Ub[:n, c] + 1j * Ub[n:, c]).reshape(shape) for c in range(rank)]])
    Pm = Ub.T @ img
    return rank, Pm
rk, Pp = realmap(lambda P: P.conj().T, (2, 2)); print("  Phi:", even_odd(rk, Pp))
def proj_traceless(S):
    t = np.einsum('iiab->ab', S) / 4; return S - np.einsum('ij,ab->ijab', np.eye(4), t)
rk, Ps = realmap(lambda S: np.einsum('jiba->ijab', S.conj()), (4, 4, 2, 2), proj_traceless); print("  Sigma:", rk, even_odd(rk, Ps))
def proj_anti(Xm):
    return (Xm - Xm.T) / 2
rk, Px = realmap(lambda Xm: Xm, (4, 4), proj_anti); print("  sextet (antisym 4x4):", rk, even_odd(rk, Px))
ck("twist table 60/60, 4/4, 60/60, 12/0 reproduced", even_odd(120, Pswap) == (60, 60) and even_odd(8, Pp) == (4, 4)
   and even_odd(120, Ps) == (60, 60) and even_odd(12, Px) == (12, 0))
# Sector dependence: holonomy P*g with g = (i*1_4, 1, -1_R).  (Pg)^2 = (-1,-1,-1) = 1 in G_PS, so this is a flat
# G_PS x| Z2 sector with no extra obstruction; g is not twisted-conjugate to 1.  g acts: 10 of SU(4): i^2 = -1;
# 15: +1; 6: i^2 = -1; SU(2)_R doublet: -1.  So on D_R (10,1,3): -1; D_L (10,3,1): -1; Phi (1,2,2): -1;
# Sigma (15,2,2): -1; sextet (6,1,1): -1.
rk, Pp2 = realmap(lambda P: -P.conj().T, (2, 2))
rk2, Ps2 = realmap(lambda S: -np.einsum('jiba->ijab', S.conj()), (4, 4, 2, 2), proj_traceless)
rkx, Px2 = realmap(lambda Xm: -Xm, (4, 4), proj_anti)
tab2 = dict(RL=even_odd(120, -Pswap), Phi=even_odd(8, Pp2), Sigma=even_odd(120, Ps2), X=even_odd(12, Px2))
print("  sector P*(i 1_4, 1, -1_R):", tab2, " (even parts: D_R = -D_L, Phi anti-Hermitian, sextet NONE)")
ck("sector dependence: in the P*(i,1,-1) sector the sextet is 0/12 (all twisted), not 12/0", tab2['X'] == (0, 12))
print("  (i,1,-1): SU(4) part i is not +-1 -> not twisted-conjugate to 1 (inequivalent flat sector)")
print("  (i,1,1): (Pg)^2 = (-1,1,1) = c -> needs a lift of the deck map squaring to (-1)^F: Pin- type, obstructed on RP^4 "
      "(w2 + w1^2 = a^2 != 0); excluded")

# ------------------------------------------------------------ R5
print("\n[R5] eds.py PR2 random-point check")
x = rng.normal(size=5); x /= np.linalg.norm(x)
Q, _ = np.linalg.qr(np.column_stack([x, rng.normal(size=(5, 4))]))
Fx = np.column_stack([Q[:, 1:], x]); Fy = -Fx
ck("Fy = -Fx identically, so M = Fy Fx^-1 = -1_5 at every point (check is the identity Sym^2(-1)=1 repeated)",
   np.allclose(Fy @ np.linalg.inv(Fx), -np.eye(5)))
print(f"\nSummary: {NP} PASS, {NF} FAIL")
