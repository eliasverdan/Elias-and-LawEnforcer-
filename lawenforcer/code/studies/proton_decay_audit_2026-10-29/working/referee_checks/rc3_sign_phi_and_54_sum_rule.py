"""rc3_sign_phi_and_54_sum_rule.py -- referee check (29 Oct 2026), written from scratch.

A. sign(Phi) on the soldered sector (Phi0 = diag(a 1_6, -b 1_4)):
   - SO(10) covariance and D-invariance (D = diag(1,1,1,1,1,-1, 1,1,1,-1), det -1 on each block);
   - finite block-diagonal fluctuations (20', (1,3,3), singlets) leave sign(Phi) unchanged exactly;
   - off-diagonal (Goldstone, (6,2,2)) fluctuations: d sign(Phi) = 2 dPhi/(a+b) at first order, i.e. the c' term
     carries Goldstone couplings suppressed by the vev (a+b) = M_X/g: power-counting non-renormalisable.
B. The D-even, PS-invariant quadratic forms on so(10) at the vacuum: coefficients on so(6), so(4) and the 24 mixed
   generators for tr(F F), tr(F S F), tr(F S F S), tr(F Phi^-1 F Phi). The (6,2,2) coefficient is a third,
   independent number once sign(Phi) is admitted; and a term splitting so(4) into su(2)_L vs su(2)_R needs the
   4-plane orientation, which D flips.
C. The 54 remnants: L3/L4's cubic P(phi) = 4 c4 (phi - a)(phi - r2)(phi + b) gives
   m^2(20') = P'(a) = 4 c4 (a+b)(a - r2),  m^2(1,3,3) = P'(-b) = 4 c4 (a+b)(b + r2),  sum = 4 c4 (a+b)^2 = 4 c4 M_X^2/g^2
   (canonical generators, M_X = g (a+b)). The audit's favourable corner (20' at M_X/5, (1,3,3) at 5 M_X) then needs
   x = (a - r2)/(a + b) = 1/626 and c4 = 25.04 g^2/4. The 54-scale threshold factor on M_X is recomputed for
   generic (x, c4) with the audit's T3 formula (one-loop slope for K2), including L3's one-loop floors.
"""
import math
import sys

import numpy as np
from scipy.linalg import expm

sys.stdout.reconfigure(newline="\n")
PI = math.pi
rng = np.random.default_rng(291026)


def msign(P):
    w, V = np.linalg.eigh(P)
    assert np.min(np.abs(w)) > 1e-12
    return V @ np.diag(np.sign(w)) @ V.T


a, b = 1.3, 0.9
S0 = np.diag([1.0] * 6 + [-1.0] * 4)
Phi0 = np.diag([a] * 6 + [-b] * 4)
print("A  sign(Phi) on the sector")
# covariance
X = rng.normal(size=(10, 10))
O = expm(X - X.T)
print(f"   SO(10) covariance |sign(O Phi O^T) - O sign(Phi) O^T| = {np.max(np.abs(msign(O @ Phi0 @ O.T) - O @ S0 @ O.T)):.1e}")
D = np.diag([1, 1, 1, 1, 1, -1, 1, 1, 1, -1.0])
print(f"   D commutes with Phi0: {np.allclose(D @ Phi0, Phi0 @ D)}; det D = {np.linalg.det(D):+.0f}; "
      f"det on blocks {np.linalg.det(D[:6, :6]):+.0f}, {np.linalg.det(D[6:, 6:]):+.0f}")
# finite block-diagonal fluctuation
A6 = rng.normal(size=(6, 6)); A6 = 0.08 * (A6 + A6.T)
B4 = rng.normal(size=(4, 4)); B4 = 0.05 * (B4 + B4.T)
dPhi = np.zeros((10, 10)); dPhi[:6, :6] = A6; dPhi[6:, 6:] = B4
P1 = Phi0 + dPhi
ok = np.all(np.linalg.eigvalsh(P1[:6, :6]) > 0) and np.all(np.linalg.eigvalsh(P1[6:, 6:]) < 0)
assert ok
print(f"   finite block-diagonal fluctuation (blocks keep their signs: {ok}): |sign(Phi) - S0| = "
      f"{np.max(np.abs(msign(P1) - S0)):.1e}")
# off-diagonal first-order response
Y = rng.normal(size=(6, 4))
dOff = np.zeros((10, 10)); dOff[:6, 6:] = Y; dOff[6:, :6] = Y.T
eps = 1e-6
dS = (msign(Phi0 + eps * dOff) - msign(Phi0 - eps * dOff)) / (2 * eps)
print(f"   off-diagonal fluctuation: d sign(Phi) / d Phi_off = {np.max(np.abs(dS)) / np.max(np.abs(dOff)):.6f} "
      f"vs 2/(a+b) = {2 / (a + b):.6f};  |dS - 2 dPhi/(a+b)| = {np.max(np.abs(dS - 2 * dOff / (a + b))):.1e}")
print("   => in unitary gauge sign(Phi) = S0 exactly (no physical-scalar couplings); in a renormalisable gauge the c'")
print("      term carries Goldstone couplings 2 c' g / M_X: a non-linearly realised (HEFT-like) operator.")

print("=" * 100)
print("B  D-even, PS-invariant forms on so(10) at Phi0: coefficient relative to tr(F^T F) on each block")


def gens(block):
    out = []
    if block == "so6":
        idx = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    elif block == "so4":
        idx = [(i, j) for i in range(6, 10) for j in range(i + 1, 10)]
    else:
        idx = [(i, j) for i in range(6) for j in range(6, 10)]
    for (i, j) in idx:
        m = np.zeros((10, 10)); m[i, j] = 1; m[j, i] = -1
        out.append(m)
    return out


Pinv = np.linalg.inv(Phi0)
forms = {"tr(F^T F)": lambda F: np.trace(F.T @ F),
         "tr(F^T S F)  [c' term]": lambda F: np.trace(F.T @ S0 @ F),
         "tr(F^T S F S) [beta term]": lambda F: np.trace(F.T @ S0 @ F @ S0),
         "tr(F^T Phi^-1 F Phi) [transported DeWitt]": lambda F: np.trace(F.T @ Pinv @ F @ Phi0)}
for name, f in forms.items():
    vals = []
    for blk in ("so6", "so4", "X"):
        r = [f(F) / np.trace(F.T @ F) for F in gens(blk)]
        assert np.allclose(r, r[0])
        vals.append(r[0])
    print(f"   {name:44s} so(6) {vals[0]:+.4f}  so(4) {vals[1]:+.4f}  (6,2,2) {vals[2]:+.4f}")
print(f"   (analytic for the DeWitt row: X block -(a/b + b/a)/2 = {-(a / b + b / a) / 2:+.4f})")
# su(2)_L vs su(2)_R splitting needs the orientation of the 4-plane
e4 = np.zeros((4, 4, 4, 4))
for p in __import__("itertools").permutations(range(4)):
    sgn = np.linalg.det(np.eye(4)[list(p)])
    e4[p] = sgn
Fs = gens("so4")
M = np.zeros((6, 6))
for i, F in enumerate(Fs):
    for j, G in enumerate(Fs):
        M[i, j] = np.einsum("abcd,ab,cd->", e4, F[6:, 6:], G[6:, 6:])
Dm = D[6:, 6:]
M_D = np.zeros((6, 6))
for i, F in enumerate(Fs):
    for j, G in enumerate(Fs):
        M_D[i, j] = np.einsum("abcd,ab,cd->", e4, Dm @ F[6:, 6:] @ Dm.T, Dm @ G[6:, 6:] @ Dm.T)
w = np.linalg.eigvalsh(M)
print(f"   eps_abcd F^ab G^cd on so(4): eigenvalues {np.round(w, 3)} (splits su(2)_L from su(2)_R); under D the form "
      f"changes sign: {np.allclose(M_D, -M)} (when written in the D-transformed basis, M_D = -M means D-odd)")

print("=" * 100)
print("C  54 remnants: sum rule and the threshold factor on M_X for generic potentials (K2, one-loop slope)")
g = math.sqrt(4 * PI / 37.25)            # K2's alpha_U
floor20, floor133 = 12 * g * g / (16 * PI * PI), 18 * g * g / (16 * PI * PI)   # in units of M_X^2 (L3)
slope = (26 / 3 - 4 / 3) / (2 * PI)       # d(1/a4 - 1/aL)/d ln mu, K2
vec = 2 / (12 * PI)


def factor(m20sq, m133sq):
    d = vec - (4 / 3 * 0.5 * math.log(m20sq) - 1.0 * 0.5 * math.log(m133sq)) / (2 * PI)
    return math.exp((d - vec) / slope)    # relative to the vector-constant-only point, as the audit's x factors


# the audit's corner
x_c = 0.04 / (0.04 + 25.0)
c4_c = 25.04 * g * g / 4
print(f"   audit's favourable corner (20' at M_X/5, (1,3,3) at 5 M_X): tree sum 25.04 M_X^2 -> c4 = {c4_c:.2f} "
      f"(lambda = 4 c4 = {4 * c4_c:.1f}; ceiling c4 = pi), x = (a - r2)/(a+b) = {x_c:.5f} (1 in {1 / x_c:.0f}); "
      f"factor (one loop) x {factor(0.04, 25.0):.3f}")
# with the one-loop floors added on top of the tree masses
vals = []
for _ in range(200000):
    x = rng.uniform(0, 1)
    c4 = math.exp(rng.uniform(math.log(0.05), math.log(PI)))
    m20 = 4 * c4 * x / (g * g) + floor20
    m133 = 4 * c4 * (1 - x) / (g * g) + floor133
    vals.append(factor(m20, m133))
vals = np.array(vals)
q = np.quantile(vals, [0.05, 0.5, 0.95])
print(f"   generic potentials (x uniform in (0,1), c4 log-uniform in [0.05, pi], plus L3 floors): factor 5-50-95 % = "
      f"{q[0]:.3f} {q[1]:.3f} {q[2]:.3f}; P(factor >= 1.5) = {np.mean(vals >= 1.5):.4f}; max {vals.max():.3f}")
for c4 in (0.25, 1.0, PI):
    xs = np.linspace(1e-4, 1 - 1e-4, 20001)
    fs = np.array([factor(4 * c4 * x / g ** 2 + floor20, 4 * c4 * (1 - x) / g ** 2 + floor133) for x in xs])
    print(f"   c4 = {c4:.2f}: factor over x in (0,1): min {fs.min():.3f}, max {fs.max():.3f}; at x = 1/2: "
          f"{factor(2 * c4 / g ** 2 + floor20, 2 * c4 / g ** 2 + floor133):.3f}; fraction of x with factor >= 1.3: "
          f"{np.mean(fs >= 1.3):.4f}")
print("   (audit T3: independent log-uniform draws of both masses in [0.2, 5] M_X give 0.70-1.39 and corners 1.65)")

print("=" * 100)
print("D  the X coefficient f_X: four-fermion coefficient g_X^2/M_X^2 at fixed M_X scales as 1/f_X")
for fX in (1.0, 4.0, 13.0):
    print(f"   f_X/fbar = {fX:5.1f}: g_X^2 = g^2/f_X -> rate x {1 / fX ** 2:.4f}, tau x {fX ** 2:.0f} (at fixed M_X, alpha_U)")
# f_X needed at c' = 0 to put M_U at M_*: M_* scales as f_X^(-1/2), so f_X = (M_*/M_U)^2 (audit table, 2022 / 2017 W0)
for name, r22, r17 in (("K0", 0.257, 0.239), ("K1", 0.161, 0.150), ("K2", 0.240, 0.222), ("K3", 0.180, 0.167),
                       ("K2+X3", 0.566, 0.524)):
    print(f"   {name:6s}: M_U/M_* = {r22:.3f} (2022) -> f_X/fbar needed at c' = 0: {1 / r22 ** 2:5.1f}  "
          f"(2017: {1 / r17 ** 2:5.1f})")
# equivalent dimension-5 scale of the c' term at the vacuum: c/M = 2 c' g / M_X  ->  M = M_X / (2 g c') at c = 1
for name, MX, cp, ainv in (("K0", 5.123e15, 0.0175, 46.26), ("K2", 5.645e15, 0.0238, 35.67)):
    gg = math.sqrt(4 * PI / ainv)
    print(f"   {name}: c' = {cp} at M_X = {MX:.3e} is Tr(F Phi F)/M at the vacuum with M = M_X/(2 g c') = "
          f"{MX / (2 * gg * cp):.2e} GeV (= Mbar_Pl / {2.435e18 / (MX / (2 * gg * cp)):.1f})")

print("=" * 100)
print("E  an X-fermion coupling shift on the sector: [S, D_mu S] with S = sign(Phi), unitary gauge (S = S0)")
# D_mu S = -i g [A_mu, S0]; for A in the PS blocks [A, S0] = 0; for A in the mixed block [S0, D S] = 4 i g A
for blk in ("so6", "so4", "X"):
    worst = 0.0
    for F in gens(blk):
        A_ = 1j * F                     # Hermitian generator (i x real antisymmetric)
        DS = -1j * (A_ @ S0 - S0 @ A_)
        comm = S0 @ DS - DS @ S0
        target = 4j * A_ if blk == "X" else np.zeros_like(A_)
        worst = max(worst, np.max(np.abs(comm - target)))
    print(f"   {blk:4s}: max |[S0, D S] - ({'4 i A' if blk == 'X' else '0'})| = {worst:.1e}  (g = 1)")
print("   => kappa psi^+ sbar^mu Gamma([S, D_mu S]) psi / (4 i) is SO(10)-covariant, Lorentz-invariant, degree 0 in Phi,")
print("      and in unitary gauge equals kappa g psi^+ sbar^mu Gamma(A_X mu) psi: a free shift of the X-fermion coupling.")
