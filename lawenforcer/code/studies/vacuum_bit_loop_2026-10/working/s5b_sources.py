"""Vacuum-bit loop, iteration 5, seed S5-b: does the bundle tie a (15,1,3) to the fibre-algebra currents, and fix the
sign of eta_eff? Protocol frozen in working/S5b_FROZEN.txt before this script was run.

Part A (Q1a, Q1b): explicit Cl(10) and Cl(6,4) gamma matrices. End(16) = 1 + 45 + 210 (grades 0, 2, 4 of the even
Clifford algebra). For X = 0_L (+) G, with G Hermitian on the right half R of the 16, the share of each PS piece of G
in the 1, the 45 and the 210. PS pieces on R are built from the actual so(6) and su(2)_R generators restricted to R.
The (6,4) check: only theta-even elements (an even number of V_4 indices) overlap X, and the induced (6,4) form is
positive on them.

Part B (Q3, Q4): the window at gamma = 0 on the linear arena for the two coupling families of the protocol,
  F1 (Clifford-graded): c1 = c (1 + s)/2, c3 = c, c13 = s c, d = s c/16       (eta_eff = c (1 - s));
  F2 (free currents):   c1 = c3 = c, c13 = r c, d = 0                         (eta_eff = (3/2) c (1 - r)).
The window in c is (b rho, b / w(ref)), rho = sup (1 - q)/(w(ref) - w(H)) on |H| = 1, with ref = D5 (eta_eff > 0) or
the maximally entangled rank-one point E (eta_eff < 0). Confirmed by direct global minimisation of
V = -2 c2 t + b q - W(H) (units b = 1, c2 = 1).
"""
import itertools
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np                      # noqa: E402
from scipy.optimize import minimize     # noqa: E402

rng = np.random.default_rng(20261017 + 5)
checks = []
T0 = time.time()


def check(name, cond, detail=""):
    checks.append(bool(cond))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""), flush=True)


def onb(mats):
    """Orthonormal basis (Frobenius, real span of Hermitian matrices) of the span of the given Hermitian matrices."""
    V = np.array([m.reshape(-1) for m in mats]).T
    Vr = np.concatenate([V.real, V.imag])
    U, s, _ = np.linalg.svd(Vr, full_matrices=False)
    k = int(np.sum(s > 1e-9 * s[0]))
    B = U[:, :k]
    n = V.shape[0]
    return [(B[:n, i] + 1j * B[n:, i]).reshape(mats[0].shape) for i in range(k)]


def proj(basis, X):
    return sum(np.real(np.vdot(b, X)) * b for b in basis)


def n2(X):
    return float(np.real(np.vdot(X, X)))


# ---------------------------------------------------------------------------------------------------------------------
# Part A: the Clifford algebra
# ---------------------------------------------------------------------------------------------------------------------
print("PART A: End(16) = 1 + 45 + 210 and the share of each PS piece of G", flush=True)
s0 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kron_all(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


Gam = []
for k in range(5):
    pre = [s3] * k
    post = [s0] * (4 - k)
    Gam.append(kron_all(pre + [s1] + post))
    Gam.append(kron_all(pre + [s2] + post))
ok = all(np.allclose(Gam[a] @ Gam[b] + Gam[b] @ Gam[a], 2 * (a == b) * np.eye(32)) for a in range(10) for b in range(10))
check("A0 ten Hermitian 32x32 gamma matrices with {G_a, G_b} = 2 delta_ab", ok and all(np.allclose(g, g.conj().T) for g in Gam))
G11 = kron_all([s3] * 5)
check("A0b chirality Gamma_11 = (-i)^5 Gamma_1 ... Gamma_10", np.allclose(G11, (-1j) ** 5 * np.linalg.multi_dot(Gam)))
w, U = np.linalg.eigh(G11)
U16 = U[:, w > 0]                                   # the 16
r16 = lambda M: U16.conj().T @ M @ U16              # restriction to the 16 (every even element preserves it)

V6, V4 = range(0, 6), range(6, 10)
S = {(a, b): r16(0.5 * Gam[a] @ Gam[b]) for a in range(10) for b in range(a + 1, 10)}     # so(10) on the 16
om4 = r16(Gam[6] @ Gam[7] @ Gam[8] @ Gam[9])
check("A1 omega_4 = Gamma_7 Gamma_8 Gamma_9 Gamma_10 on the 16 is Hermitian, squares to 1, trace 0",
      np.allclose(om4, om4.conj().T) and np.allclose(om4 @ om4, np.eye(16)) and abs(np.trace(om4)) < 1e-12)
J = lambda i, j: S[(6 + i, 6 + j)] if i < j else -S[(6 + j, 6 + i)]
su2p = [J(0, 1) + J(2, 3), J(0, 2) - J(1, 3), J(0, 3) + J(1, 2)]
su2m = [J(0, 1) - J(2, 3), J(0, 2) + J(1, 3), J(0, 3) - J(1, 2)]
wo, Uo = np.linalg.eigh(om4)
halves = {'+': Uo[:, wo > 0], '-': Uo[:, wo < 0]}
# R is the half on which su2m acts trivially? Find, for each half, which su(2) acts.
act = {h: (max(np.abs(Uh.conj().T @ g @ Uh).max() for g in su2p), max(np.abs(Uh.conj().T @ g @ Uh).max() for g in su2m))
       for h, Uh in halves.items()}
print("   largest matrix element of (su2+, su2-) on each omega_4 half:", {h: tuple(round(x, 3) for x in v) for h, v in act.items()})
hR = [h for h, v in act.items() if v[1] < 1e-12 and v[0] > 0.1]
check("A2 each omega_4 half carries exactly one of the two su(2)'s of so(4)", len(hR) == 1 and
      any(v[0] < 1e-12 and v[1] > 0.1 for v in act.values()))
UR = halves[hR[0]]                                   # R: the half on which su2+ (called su(2)_R) acts
UL = halves['-' if hR[0] == '+' else '+']
rR = lambda M: UR.conj().T @ M @ UR
T15 = [1j * rR(S[(a, b)]) for a in V6 for b in V6 if a < b]          # su(4) on R, Hermitian
T3 = [1j * rR(g) for g in su2p]                                       # su(2)_R on R, Hermitian
T153 = [x @ y for x in T15 for y in T3]
check("A3 on R: su(4) and su(2)_R commute, and the products are Hermitian",
      max(np.abs(x @ y - y @ x).max() for x in T15 for y in T3) < 1e-12 and
      max(np.abs(m - m.conj().T).max() for m in T153) < 1e-12)
B15, B3, B153 = onb(T15), onb(T3), onb(T153)
B11 = [np.eye(8) / np.sqrt(8)]
allB = B11 + B15 + B3 + B153
gram = np.array([[np.real(np.vdot(x, y)) for y in allB] for x in allB])
check("A4 Herm(R) = (1,1) + (15,1) + (1,3) + (15,3), orthonormal: dimensions 1 + 15 + 3 + 45 = 64",
      (len(B15), len(B3), len(B153)) == (15, 3, 45) and np.allclose(gram, np.eye(64)), f"{len(B15)}, {len(B3)}, {len(B153)}")
# End(16): grades 0, 2, 4
E1 = [np.eye(16) / 4.0]
E45 = onb([1j * m for m in S.values()])
quads = list(itertools.combinations(range(10), 4))
E210_raw = {Q: r16(Gam[Q[0]] @ Gam[Q[1]] @ Gam[Q[2]] @ Gam[Q[3]]) for Q in quads}
E210 = onb(list(E210_raw.values()))
allE = E1 + E45 + E210
gramE = np.array([[np.real(np.vdot(x, y)) for y in allE] for x in allE])
check("A5 End(16) Hermitian part = 1 + 45 + 210, mutually orthogonal (256 = 1 + 45 + 210)",
      (len(E45), len(E210)) == (45, 210) and np.allclose(gramE, np.eye(256)), f"{len(E45)}, {len(E210)}")
embed = lambda Gm: UR @ Gm @ UR.conj().T
pred = {'(1,1)': (0.5, 0.0, 0.5), '(15,1)': (0.0, 0.5, 0.5), '(1,3)': (0.0, 1.0, 0.0), '(15,3)': (0.0, 0.0, 1.0)}
worst = 0.0
print("   share of |G_piece|^2 in (1, 45, 210):")
for name, Bp in (('(1,1)', B11), ('(15,1)', B15), ('(1,3)', B3), ('(15,3)', B153)):
    for _ in range(5):
        Gm = sum(rng.normal() * b for b in Bp)
        X = embed(Gm)
        sh = (n2(proj(E1, X)) / n2(Gm), n2(proj(E45, X)) / n2(Gm), n2(proj(E210, X)) / n2(Gm))
        worst = max(worst, max(abs(a - b) for a, b in zip(sh, pred[name])))
    print(f"      {name:7s} {sh[0]:.6f}  {sh[1]:.6f}  {sh[2]:.6f}   (predicted {pred[name]})")
check("A6 the 45 takes 1/2 of (15,1) and all of (1,3); the 210 takes 1/2 of (15,1), all of (15,3), 1/2 of (1,1); "
      "the 1 takes 1/2 of (1,1)", worst < 1e-10, f"{worst:.1e}")


def pieces_R(Gm):
    return {n: proj(Bp, Gm) for n, Bp in (('11', B11), ('151', B15), ('13', B3), ('153', B153))}


# rank-one G = h h^dagger on R: the Clifford-graded exchange is affine in delta with slope -(c45 - c210)
worst7, worst7b = 0.0, 0.0
for _ in range(40):
    h = rng.normal(size=8) + 1j * rng.normal(size=8)
    h /= np.linalg.norm(h)
    Gm = np.outer(h, h.conj())
    P = pieces_R(Gm)
    d = 0.25 - 2 * n2(P['13'])                          # |G_(1,3)|^2 = (1/2 - 2 delta)/4
    X = embed(Gm)
    worst7 = max(worst7, abs(n2(proj(E45, X)) - (5 / 16 - d)), abs(n2(proj(E210, X)) - (10 / 16 + d)),
                 abs(n2(proj(E1, X)) - 1 / 16))
    worst7b = max(worst7b, abs(n2(P['151']) - (0.75 - 2 * d) / 2), abs(n2(P['153']) - (0.375 + 1.5 * d)))
check("A7 rank-one h h^dagger on R: |P_45 X|^2 = 5/16 - delta, |P_210 X|^2 = 10/16 + delta, |P_1 X|^2 = 1/16, so "
      "eta_eff = c45 - c210", worst7 < 1e-10, f"{worst7:.1e}")
check("A7b the same h: |G_(15,1)|^2 = (3/4 - 2 delta)/2 and |G_(15,3)|^2 = 3/8 + 3 delta/2 (the arena's closed forms)",
      worst7b < 1e-10, f"{worst7b:.1e}")

# (6,4): Gamma'_i = i Gamma_i on V_4. Overlaps of X with the Lambda^2 and Lambda^4 basis elements, by the number of
# V_4 indices; the induced (6,4) norm of e_A is (-1)^(number of V_4 indices).
Xr = embed(sum(rng.normal() * b for b in allB))
over = {}
for a, b in itertools.combinations(range(10), 2):
    n4 = (a >= 6) + (b >= 6)
    M = r16(0.5 * Gam[a] @ Gam[b]) * (1j ** n4)
    over.setdefault((2, n4), []).append(abs(np.vdot(M, Xr)))
for Q in quads:
    n4 = sum(x >= 6 for x in Q)
    M = E210_raw[Q] * (1j ** n4)
    over.setdefault((4, n4), []).append(abs(np.vdot(M, Xr)))
print("   (6,4): largest overlap with X by (grade, number of V_4 indices); induced norm sign (-1)^n4")
ok8 = True
for key in sorted(over):
    mx = max(over[key])
    print(f"      grade {key[0]}, n4 = {key[1]}: {mx:.3e}   sign {(-1) ** key[1]:+d}")
    if key[1] % 2 == 1:
        ok8 &= mx < 1e-12
    else:
        ok8 &= ((-1) ** key[1] == 1)
check("A8 only theta-even elements (n4 even) overlap X, and the (6,4)-induced norm is +1 on all of them", ok8)

# ---------------------------------------------------------------------------------------------------------------------
# Part B: windows on the linear arena
# ---------------------------------------------------------------------------------------------------------------------
print("\nPART B: the window at gamma = 0 (units b = 2 c4 = 1, c2 = 1)", flush=True)


def as4(Gm):
    return Gm.reshape(4, 2, 4, 2)


def pieces(Gm):
    G4 = as4(Gm)
    t = np.trace(Gm).real
    A = np.einsum('iaja->ij', G4)
    B = np.einsum('iaib->ab', G4)
    A0 = A - t / 4 * np.eye(4)
    B0 = B - t / 2 * np.eye(2)
    g11 = t / 8 * np.eye(8)
    g151 = np.kron(A0, np.eye(2)) / 2
    g13 = np.kron(np.eye(4), B0) / 4
    g153 = Gm - g11 - g151 - g13
    return t, g151, g13, g153


LEP, UP, DN = 3, 0, 1
e4 = lambda i: np.eye(4, dtype=complex)[i]
e2 = lambda i: np.eye(2, dtype=complex)[i]
D5 = np.kron(np.outer(e4(LEP), e4(LEP)), np.outer(e2(UP), e2(UP)))
hE = (np.kron(e4(LEP), e2(UP)) + np.kron(e4(0), e2(DN))) / np.sqrt(2)
ENT = np.outer(hE, hE)
EPS2 = np.array([[0, 1], [-1, 0]], complex)


def composite(Xm):
    return np.einsum('ja,ib->iajb', Xm, Xm).reshape(8, 8)


Xc = np.zeros((4, 2), complex)
Xc[LEP, UP] = Xc[0, DN] = 1 / np.sqrt(2)
REPS = {
    'spread I_8': np.eye(8, dtype=complex),
    'cone spread': composite(Xc),
    'S-invertible decuplet': np.kron(np.outer(e4(LEP), e4(LEP)), np.eye(2)),
    'rank-two colour T': np.kron(np.outer(e4(LEP), e4(LEP)) + np.outer(e4(0), e4(0)), np.outer(e2(UP), e2(UP))),
    'colour sextet': np.kron(np.outer(e4(0), e4(1)) - np.outer(e4(1), e4(0)), EPS2),
    'real sextet': np.kron(np.outer(e4(LEP), e4(0)) - np.outer(e4(0), e4(LEP)), EPS2),
    'colour-rank-4 decuplet': np.kron(np.eye(4), np.outer(e2(UP), e2(UP))),
    'D5': D5,
    'maximally entangled E': ENT,
}


def family(kind, x):
    """(w1, w3, w13, wd): W = c (w1 |G151|^2 + w3 |G13|^2 + w13 |G153|^2 + wd t^2)."""
    if kind == 'F1':
        return ((1 + x) / 2, 1.0, x, x / 16)
    return (1.0, 1.0, x, 0.0)


def Wn(Hm, wts):
    Gm = Hm @ Hm.conj().T
    t, g151, g13, g153 = pieces(Gm)
    return wts[0] * n2(g151) + wts[1] * n2(g13) + wts[2] * n2(g153) + wts[3] * t ** 2


def tq(Hm):
    Gm = Hm @ Hm.conj().T
    return np.trace(Gm).real, np.trace(Gm @ Gm).real


def H_of(z):
    S_ = (z[:64] + 1j * z[64:]).reshape(8, 8)
    return S_ + S_.T


def z_of(Hm):
    S_ = Hm / 2
    return np.concatenate([S_.real.reshape(64), S_.imag.reshape(64)])


def grad_from_M(Hm, M):
    Z = Hm.conj().T @ M
    Zs = Z + Z.T
    return np.concatenate([2 * Zs.real.reshape(64), -2 * Zs.imag.reshape(64)])


def ratio_fg(z, wts, wref):
    """R = f/g, f = t^2 - q, g = wref t^2 - Wn; homogeneous of degree 0. Returns -R and its gradient."""
    Hm = H_of(z)
    Gm = Hm @ Hm.conj().T
    t, g151, g13, g153 = pieces(Gm)
    q = np.trace(Gm @ Gm).real
    f = t ** 2 - q
    W = wts[0] * n2(g151) + wts[1] * n2(g13) + wts[2] * n2(g153) + wts[3] * t ** 2
    g = wref * t ** 2 - W
    if g <= 1e-14 * t ** 2:
        return (-1e6 if f > 1e-9 * t ** 2 else 0.0), np.zeros_like(z)
    Mf = 2 * t * np.eye(8) - 2 * Gm
    K = wts[0] * g151 + wts[1] * g13 + wts[2] * g153
    Mg = 2 * (wref - wts[3]) * t * np.eye(8) - 2 * K
    MR = (g * Mf - f * Mg) / g ** 2
    return -f / g, -grad_from_M(Hm, MR)


def gmin_fn(z, wts, wref):
    Hm = H_of(z)
    t, _ = tq(Hm)
    Gm = Hm @ Hm.conj().T
    _, g151, g13, g153 = pieces(Gm)
    W = wts[0] * n2(g151) + wts[1] * n2(g13) + wts[2] * n2(g153) + wts[3] * t ** 2
    val = wref - W / t ** 2
    K = wts[0] * g151 + wts[1] * g13 + wts[2] * g153
    # d(W/t^2) = (2 <K, dG> + 2 wd t dt)/t^2 - 2 W dt/t^3
    M = (2 * K + 2 * wts[3] * t * np.eye(8)) / t ** 2 - 2 * W / t ** 3 * np.eye(8)
    return val, -grad_from_M(Hm, M)


def rho_search(wts, ref, nstart=60):
    wref = Wn(ref, wts) / tq(ref)[0] ** 2
    best, arg = 0.0, None
    starts = []
    for k, Hm in REPS.items():
        if k in ('D5', 'maximally entangled E'):
            continue
        starts.append(z_of(Hm / np.linalg.norm(Hm)) + 0.01 * rng.normal(size=128))
    for k in range(nstart):
        if k < nstart // 3:
            starts.append(z_of(ref) + rng.uniform(0.01, 0.3) * rng.normal(size=128) / np.sqrt(128))
        else:
            starts.append(rng.normal(size=128))
    for z0 in starts:
        r = minimize(ratio_fg, z0, args=(wts, wref), jac=True, method='L-BFGS-B',
                     options={'maxiter': 2000, 'gtol': 1e-11})
        if -r.fun > best:
            best, arg = -r.fun, r.x
    # is w(H) <= w(ref) everywhere?  (if not, ref is never the global minimum)
    gm = 1.0
    for k in range(20):
        z0 = rng.normal(size=128) if k >= 5 else z_of(list(REPS.values())[k]) + 0.01 * rng.normal(size=128)
        r = minimize(gmin_fn, z0, args=(wts, wref), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        gm = min(gm, r.fun)
    return best, wref, gm, arg


def V_and_grad(z, wts, c):
    Hm = H_of(z)
    Gm = Hm @ Hm.conj().T
    t, g151, g13, g153 = pieces(Gm)
    q = np.trace(Gm @ Gm).real
    W = wts[0] * n2(g151) + wts[1] * n2(g13) + wts[2] * n2(g153) + wts[3] * t ** 2
    V = -2 * t + q - c * W
    K = wts[0] * g151 + wts[1] * g13 + wts[2] * g153
    M = -2 * np.eye(8) + 2 * Gm - c * (2 * K + 2 * wts[3] * t * np.eye(8))
    return V, grad_from_M(Hm, M)


def classify(z):
    Hm = H_of(z)
    t, q = tq(Hm)
    Gm = Hm @ Hm.conj().T
    w_, U_ = np.linalg.eigh(Gm)
    sv = np.linalg.svd(U_[:, -1].reshape(4, 2), compute_uv=False)
    d = (sv[0] * sv[1]) ** 2 / (sv[0] ** 2 + sv[1] ** 2) ** 2
    return t, q / t ** 2, d


def global_min(wts, c, nstart=40):
    res = []
    for k in range(nstart):
        r = minimize(V_and_grad, rng.normal(size=128) * 0.5, args=(wts, c), jac=True, method='L-BFGS-B',
                     options={'maxiter': 4000, 'gtol': 1e-10})
        t, rk, d = classify(r.x)
        res.append((r.fun, t, rk, d))
    res = np.array(res)
    if not np.all(np.isfinite(res[:, 0])) or res[:, 0].min() < -1e7 or res[:, 1].max() > 1e3:
        return 'unbounded', res
    Vmin = res[:, 0].min()
    glob = res[np.abs(res[:, 0] - Vmin) < 1e-6 * abs(Vmin)]
    if np.all(np.abs(glob[:, 2] - 1) < 1e-6) and np.all(glob[:, 3] < 1e-6):
        lab = 'D5'
    elif np.all(np.abs(glob[:, 2] - 1) < 1e-6) and np.all(np.abs(glob[:, 3] - 0.25) < 1e-6):
        lab = 'E'
    else:
        lab = f'other (q/t^2 {glob[:, 2].min():.3f}-{glob[:, 2].max():.3f}, delta {glob[:, 3].min():.3f}-{glob[:, 3].max():.3f})'
    return lab + f' [{len(glob)}/{nstart}, V {Vmin:.4f}]', res


def scan(kind, xs, ref, ref_name):
    rows = []
    for x in xs:
        wts = family(kind, x)
        rho, wref, gm, _ = rho_search(wts, ref)
        lo, hi = rho, 1.0 / wref
        win = (gm > -1e-9) and (rho * wref < 1 - 1e-6)      # run 2: strict (run 1 counted the marginal s = 1/2)
        eta = wts[0] + wts[1] / 2 - 1.5 * wts[2]
        line = (f"   {kind} {x:5.2f}  eta_eff/c {eta:+.4f}  w({ref_name}) {wref:.5f}  rho {rho:.5f}  "
                f"rho*w {rho * wref:.4f}  min(w(ref)-w) {gm:+.2e}  ")
        if win:
            mid = 0.5 * (lo + hi)
            lab_mid, _ = global_min(wts, mid)
            lab_lo, _ = global_min(wts, 0.98 * lo)
            lab_hi, _ = global_min(wts, 1.02 * hi)
            line += (f"WINDOW {lo:.4f} < c < {hi:.4f} (width {hi / lo - 1:.2%}); at mid: {lab_mid}; "
                     f"at 0.98 lo: {lab_lo}; at 1.02 hi: {lab_hi}")
            rows.append((x, True, lo, hi, lab_mid, lab_lo, lab_hi))
        else:
            line += "no window"
            rows.append((x, False, lo, hi, None, None, None))
        print(line, flush=True)
        RHO[(kind, x, ref_name)] = (rho, wref)
    return rows


RHO = {}


# controls: the U(8) point of F2 (rho = 1, w = 7/8) and the U(16) point of F1 (rho = 1, w = 15/16)
for kind, x, wexp in (('F2', 1.0, 7 / 8), ('F1', 1.0, 15 / 16)):
    wts = family(kind, x)
    wr = Wn(D5, wts)
    ok_c = abs(wr - wexp) < 1e-12
    Hs = [rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)) for _ in range(20)]
    Hs = [(m + m.T) / np.linalg.norm(m + m.T) for m in Hs]
    dev = max(abs((wr - Wn(Hm, wts)) - (1 - tq(Hm)[1])) for Hm in Hs)
    check(f"B0 control {kind} at {x}: w(D5) = {wexp:.4f} and w(D5) - w(H) = 1 - q for every H (so rho = 1)",
          ok_c and dev < 1e-12, f"{wr:.6f}, {dev:.1e}")

print("\nQ3, eta_eff > 0, reference D5:")
rowsF2 = scan('F2', [0.0, 0.25, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.98], D5, 'D5')
rowsF1 = scan('F1', [0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.98], D5, 'D5')
print("\nQ4, eta_eff < 0, reference E (maximally entangled):")
rowsF2E = scan('F2', [1.02, 1.05, 1.1], ENT, 'E')
rowsF1E = scan('F1', [1.02, 1.05, 1.1], ENT, 'E')


def first_window(rows):
    w_ = [r for r in rows if r[1]]
    return min(r[0] for r in w_) if w_ else None


rF2, rF1 = first_window(rowsF2), first_window(rowsF1)
print(f"\nsmallest ratio on the grid with a D5 window: F2 r = {rF2}, F1 s = {rF1}")
mid_ok = all(r[4].startswith('D5') for r in rowsF2 + rowsF1 if r[1])
edge_ok = all((not r[5].startswith('D5')) and r[6].startswith('unbounded') for r in rowsF2 + rowsF1 if r[1])
check("B1 every D5 window found by rho is confirmed by direct minimisation at its midpoint", mid_ok)
check("B2 just outside each D5 window the minimum leaves D5 (0.98 c_low) or V is unbounded (1.02 c_high)", edge_ok)
ent_rows = rowsF2E + rowsF1E
check("B3 with eta_eff < 0 a window still exists, with every global minimum at the maximally entangled point",
      any(r[1] for r in ent_rows) and all(r[4].startswith('E') for r in ent_rows if r[1]))

# Post hoc (closed forms read off run 1; not part of the frozen protocol's decision rule).
# D5 side: the S-invertible decuplet (q = 1/2) gives rho = 4/(1 + 3x) in both families; w(D5) = (4 + 3r)/8 (F2),
# (5 + 10s)/16 (F1). So the D5 window is 2/3 < r < 1 (F2) and 1/2 < s < 1 (F1), widths (3r - 2)/(4 + 3r) and
# (2s - 1)/(5 + 10s). E side: rho_E = 4/(1 + 3r) (F2), 8/(1 + 7s) (F1); w(E) = (1 + 6r)/8, (1 + 14s)/16; widths
# 1/(1 + 6r) and 1/(1 + 14s), for every r, s > 1.
Sinv = REPS['S-invertible decuplet'] / np.linalg.norm(REPS['S-invertible decuplet'])
worstD, worstE, worstS = 0.0, 0.0, 0.0
for (kind, x, ref_name), (rho, wref) in RHO.items():
    wts = family(kind, x)
    if ref_name == 'D5':
        rho_cf = 4 / (1 + 3 * x)
        w_cf = (4 + 3 * x) / 8 if kind == 'F2' else (5 + 10 * x) / 16
        ratio_S = (1 - tq(Sinv)[1]) / (wref - Wn(Sinv, wts))
        worstD = max(worstD, abs(rho - rho_cf), abs(wref - w_cf))
        worstS = max(worstS, abs(ratio_S - rho_cf))
    else:
        rho_cf = 4 / (1 + 3 * x) if kind == 'F2' else 8 / (1 + 7 * x)
        w_cf = (1 + 6 * x) / 8 if kind == 'F2' else (1 + 14 * x) / 16
        worstE = max(worstE, abs(rho - rho_cf), abs(wref - w_cf))
check("B4 (post hoc) D5 side: rho = 4/(1 + 3x) and w(D5) in closed form at every grid point; the S-invertible decuplet "
      "attains it", worstD < 1e-6 and worstS < 1e-12, f"{worstD:.1e}, {worstS:.1e}")
check("B5 (post hoc) E side: rho_E = 4/(1 + 3r) (F2), 8/(1 + 7s) (F1), and w(E) in closed form", worstE < 1e-6,
      f"{worstE:.1e}")
for kind, x in (('F2', 2 / 3), ('F1', 0.5)):
    wts = family(kind, x)
    rho, wref, gm, _ = rho_search(wts, D5)
    check(f"B6 (post hoc) the D5 window closes exactly at {kind} = {x:.4f}: rho w(D5) = 1", abs(rho * wref - 1) < 1e-6,
          f"rho w = {rho * wref:.8f}")
print(f"\n{sum(checks)}/{len(checks)} checks passed  ({time.time() - T0:.0f} s)")
