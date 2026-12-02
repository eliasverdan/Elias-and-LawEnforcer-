"""Referee 4 independent checks for S8 Proposition scope:prop:vertical (17 Nov 2026).
Independent of vsb_check.py / vsb_classify.py: works with explicit matrices, not with assumed weights.
Run: py -3.11 ref4_check.py > ref4_check_output.txt
"""
import itertools
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
import sympy as sp

np.set_printoptions(precision=4, suppress=True, linewidth=150)

# ---------------------------------------------------------------- (A) Stiefel-Whitney classes
print("(A) Stiefel-Whitney classes by the splitting principle, mod 2")
t = sp.Symbol('t')
def sw(roots, gens):
    p = sp.Poly(sp.expand(sp.prod([1 + t * r for r in roots])), t)
    out = []
    for d in (1, 2):
        c = sp.expand(p.coeff_monomial(t**d))
        out.append(sp.Poly(c, *gens, modulus=2).as_expr())
    return out
x = sp.symbols('x1:5')
sym2 = [2 * xi for xi in x] + [x[i] + x[j] for i in range(4) for j in range(i + 1, 4)]
lam2 = [x[i] + x[j] for i in range(4) for j in range(i + 1, 4)]
w1T = sum(x); w2T = sum(x[i] * x[j] for i in range(4) for j in range(i + 1, 4))
w1, w2 = sw(sym2, x)
print("  w1(Sym^2 T) + w1(T)      =", sp.Poly(w1 + w1T, *x, modulus=2).as_expr())
print("  w2(Sym^2 T) + w1(T)^2    =", sp.Poly(sp.expand(w2 + w1T**2), *x, modulus=2).as_expr())
# general (not time-orientable) case: TX = l + W, w1(l) = a, W roots y1,y2,y3 with y1+y2+y3 = a (X oriented)
a, y1, y2 = sp.symbols('a y1 y2'); g = (a, y1, y2)
y3 = a + y1 + y2
W = [y1, y2, y3]
w2W = sp.Poly(sp.expand(y1 * y2 + y1 * y3 + y2 * y3), *g, modulus=2).as_expr()
Ep = [W[0] + W[1], W[0] + W[2], W[1] + W[2], 0, 0, 0]          # Sym^2_0 W + R  (roots of Sym^2 W: 2y_i=0, y_i+y_j; drop one 0; add lapse)
Em = [a + yy for yy in W] + [0]                                # (l tensor W) + R
for nm, r in (("E+ = Sym^2_0 W + R", Ep), ("E- = l(x)W + R", Em)):
    u1, u2 = sw(r, g)
    print(f"  X oriented, time line bundle l with w1 = a:  w1({nm}) = {u1};  w2 + w2(W) = "
          f"{sp.Poly(sp.expand(u2 + w2W), *g, modulus=2).as_expr()}")
print("  => E+ and E- are orientable on every oriented X; w2(E+) = w2(E-) = w2(W) + a^2; sum = 0.")
print("     With a = 0 (time-oriented): w2(E+) = w2(E-) = w2(W) = w2(TX).")

# ---------------------------------------------------------------- (B) explicit polarisation and rotation
print("\n(B) explicit DeWitt form, observer polarisation and rotation generator on Sym^2 R^{1,3}")
eta = np.diag([-1.0, 1, 1, 1])
def G(h, k):                                      # G_{-1/2}
    return np.trace(eta @ h @ eta @ k) - 0.5 * np.trace(eta @ h) * np.trace(eta @ k)
def E(i, j):
    m = np.zeros((4, 4)); m[i, j] += 1; m[j, i] += 1
    return m / (2 if i == j else 1)
# V+: five traceless spatial + lapse-like diag(1,1/3,1/3,1/3);  V-: three shifts + conformal mode eta
Vp = [E(1, 2), E(1, 3), E(2, 3), np.diag([0, 1.0, -1, 0]), np.diag([0, 1.0, 1, -2]), np.diag([1, 1 / 3, 1 / 3, 1 / 3])]
Vm = [E(0, 1), E(0, 2), E(0, 3), eta.copy()]
basis = Vp + Vm
gram = np.array([[G(h, k) for k in basis] for h in basis])
print("  Gram matrix block V+ x V- is zero:", np.allclose(gram[:6, 6:], 0))
print("  eigenvalues of G on V+:", np.round(np.linalg.eigvalsh(gram[:6, :6]), 4))
print("  eigenvalues of G on V-:", np.round(np.linalg.eigvalsh(gram[6:, 6:]), 4))
# orthonormalise w.r.t. majorant
def orthonormal(vs, sign):
    out = []
    for v in vs:
        w = v.copy()
        for o in out:
            w = w - sign * G(w, o) * o
        out.append(w / np.sqrt(sign * G(w, w)))
    return out
ep, em = orthonormal(Vp, +1), orthonormal(Vm, -1)
def gen(axis):
    om = np.zeros((4, 4)); i, j = [(2, 3), (3, 1), (1, 2)][axis]
    om[i, j] = -1; om[j, i] = 1
    return om
def rep(om, frame, sign):
    return np.array([[sign * G(e, om @ f + f @ om.T) for f in frame] for e in frame])
Ap = [rep(gen(k), ep, +1) for k in range(3)]; Am = [rep(gen(k), em, -1) for k in range(3)]
print("  generators antisymmetric (rotations preserve the polarisation):",
      all(np.allclose(M, -M.T) for M in Ap + Am))
# check boosts do NOT preserve polarisation
bo = np.zeros((4, 4)); bo[0, 1] = bo[1, 0] = 1
mix = max(abs(G(e, bo @ f + f @ bo.T)) for e in ep for f in em)
print("  a boost mixes V+ and V- (max matrix element):", round(mix, 4))
print("  weights of J_3 on V+:", np.round(np.sort(np.linalg.eigvals(Ap[2]).imag), 4))
print("  weights of J_3 on V-:", np.round(np.sort(np.linalg.eigvals(Am[2]).imag), 4))
casp = -sum(M @ M for M in Ap); casm = -sum(M @ M for M in Am)
print("  Casimir on V+ (j(j+1): 6 = spin 2, 0 = spin 0):", np.round(np.sort(np.linalg.eigvalsh((casp + casp.T) / 2)), 4))
print("  Casimir on V- (2 = spin 1, 0 = spin 0):        ", np.round(np.sort(np.linalg.eigvalsh((casm + casm.T) / 2)), 4))

# ---------------------------------------------------------------- (C) spin lift
print("\n(C) spin lift to Cl(6,4) and the 2*pi rotation")
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
def kron(*ms):
    out = np.eye(1)
    for m in ms:
        out = np.kron(out, m)
    return out
gam = []
for k in range(5):
    gam.append(kron(*([s3] * k + [s1] + [I2] * (4 - k))))
    gam.append(kron(*([s3] * k + [s2] + [I2] * (4 - k))))
Gam = gam[:6] + [1j * gm for gm in gam[6:]]       # squares +1 on V+, -1 on V-
sig = [1] * 6 + [-1] * 4
ok = all(np.allclose(Gam[i] @ Gam[j] + Gam[j] @ Gam[i], 2 * (sig[i] if i == j else 0) * np.eye(32)) for i in range(10) for j in range(10))
print("  Clifford relations of Cl(6,4):", ok)
chi = np.eye(32, dtype=complex)
for gm in Gam:
    chi = chi @ gm
chi = chi / np.sqrt((chi @ chi)[0, 0])
def lift(Ap_, Am_):
    A = np.zeros((10, 10)); A[:6, :6] = Ap_; A[6:, 6:] = Am_
    S = np.zeros((32, 32), complex)
    for i in range(10):
        for j in range(10):
            S += 0.25 * A[i, j] * sig[j] * Gam[i] @ Gam[j]
    return S, A
S3, A3 = lift(Ap[2], Am[2])
# check it is the lift: [S, Gam(v)] = Gam(A v)
okl = all(np.allclose(S3 @ Gam[j] - Gam[j] @ S3, sum(A3[i, j] * Gam[i] for i in range(10))) for j in range(10))
print("  [S, Gamma_j] = Gamma(A e_j) (S is the spin lift of J_3):", okl)
from scipy.linalg import expm
U = expm(2 * np.pi * S3)
print("  exp(2 pi S) on the 32 = +1:", np.allclose(U, np.eye(32)), " (so the lifted loop ends at (-1,-1) ~ 1 in Spin(6,4))")
# separate blocks
Sp, _ = lift(Ap[2], np.zeros((4, 4))); Sm, _ = lift(np.zeros((6, 6)), Am[2])
print("  exp(2 pi S_+) = -1 (class 1 in pi_1 SO(6)):", np.allclose(expm(2 * np.pi * Sp), -np.eye(32)),
      ";  exp(2 pi S_-) = -1 (class 1 in pi_1 SO(4)):", np.allclose(expm(2 * np.pi * Sm), -np.eye(32)))
S_all = [lift(Ap[k], Am[k])[0] for k in range(3)]
cas = -sum(S @ S for S in S_all)
for sgn in (+1, -1):
    P = (np.eye(32) + sgn * chi) / 2
    ev = np.linalg.eigvals(cas @ P + 99 * (np.eye(32) - P)).real
    ev = np.round(ev[ev < 50], 4)
    c = Counter(ev.tolist())
    print(f"  half-spin module chi = {sgn:+d}: Casimir j(j+1) multiplicities {dict(sorted(c.items()))}"
          f"  -> spin 2 x {c.get(6.0, 0) // 5}, spin 1 x {c.get(2.0, 0) // 3}, spin 0 x {c.get(0.0, 0)}")

# ---------------------------------------------------------------- (D) the eight structures, by SU(2) characters
print("\n(D) eight observer-associated structures, via SU(2) -> SU(4) x SU(2)_L x SU(2)_R (independent of the weight method)")
def cg(j1, j2):
    out = Counter(); j = abs(j1 - j2)
    while j <= j1 + j2:
        out[j] += 1; j += 1
    return out
def tens(c1, c2):
    out = Counter()
    for j1, m1 in c1.items():
        for j2, m2 in c2.items():
            for j, m in cg(j1, j2).items():
                out[j] += m * m1 * m2
    return out
h = Fr(1, 2)
four = {"5+1": Counter({3 * h: 1}), "3+3": Counter({Fr(1): 1, Fr(0): 1}), "3+1+1+1": Counter({h: 2}), "1^6": Counter({Fr(0): 4})}
a6 = {"5+1": 1, "3+3": 0, "3+1+1+1": 1, "1^6": 0}
doub = {"3+1": (Counter({h: 1}), Counter({h: 1})), "1^4": (Counter({Fr(0): 2}), Counter({Fr(0): 2}))}
b4 = {"3+1": 1, "1^4": 0}
# sanity: Lambda^2 of the 4 gives R6
def lam2c(c):
    ws = []
    for j, m in c.items():
        for _ in range(m):
            k = -j
            while k <= j:
                ws.append(k); k += 1
    pair = Counter(ws[i] + ws[j] for i in range(len(ws)) for j in range(i + 1, len(ws)))
    out = Counter()
    while pair:
        m = max(pair); out[m] += 1
        k = -m
        while k <= m:
            pair[k] -= 1
            if pair[k] == 0: del pair[k]
            k += 1
    return dict(sorted(out.items()))
for k6, c4 in four.items():
    print(f"   4 = {dict(c4)}: Lambda^2 4 = {lam2c(c4)}  (should be {k6})")
print(f"   {'R6':8s} {'R4':5s} (a,b) lifts_GPS flux    16 under SO(3)                 spinor x 16")
allok = True
for k6, c4 in four.items():
    for k4, (dl, dr) in doub.items():
        c16 = tens(c4, dl) + tens(c4, dr)
        tot = tens(c16, Counter({h: 1}))
        aa, bb = a6[k6], b4[k4]
        half = all(j.denominator == 2 for j in c16); integ = all(j.denominator == 1 for j in c16)
        allok &= (half == ((aa + bb) % 2 == 1)) and (integ == ((aa + bb) % 2 == 0))
        f = lambda d: '{' + ', '.join(f'{k}: {v}' for k, v in sorted(d.items())) + '}'
        print(f"   {k6:8s} {k4:5s} ({aa},{bb}) {'yes' if aa == bb else 'no ':9s} {'w2(TX)' if (aa + bb) % 2 else '0':7s} {f(c16):30s} {f(tot)}")
print("   flux = w2(TX) <=> all spins in the 16 half-integer; flux = 0 <=> all integer:", allok)

# ---------------------------------------------------------------- (E) Pontryagin number of the canonical bundles
print("\n(E) p1 of the blocks (sum of squared weights x p1(W)), to show the flux-carrying choices are different bundles")
for nm, ws in (("E+ = 5+1", [2, 1]), ("E- = 3+1", [1]), ("3+3", [1, 1]), ("3+1+1+1", [1])):
    print(f"   p1({nm}) = {sum(w * w for w in ws)} p1(W) = {sum(w * w for w in ws)} p1(TX)")
