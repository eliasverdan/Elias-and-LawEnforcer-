"""K11b: the author's confirmation of the second referee's findings G2, G4 and G10 on K11 (28 Oct 2026).

Standalone; it rebuilds the pieces of hg_checks.py it needs (same bases, same normalisations) rather than importing
that script, which runs every check at import. Reference: working/referee_k11.txt and referee_checks/rc6*.

  (1) LK, the non-D5 minimiser of K11 at s = 0 (referee G4): closed form sum_m tau_m^(34) (x) e_m, with the colour in
      the (e3, e4) block locked to SU(2)_R; its K11 invariants, stabiliser, vector and Majorana spectra.
  (2) Pairwise crossings in the K11 indicator (s = 0, K11's baseline): D5 = LK and D5 = KB-real.
  (3) The radiative reading at x = 1 (G2(a)): (20',1,1) vanishes at D5 and at KB, so t*(KB)/t*(D5) =
      [V_D(KB)/V_D(D5)] b(D5)/b(KB) for any F-term weight.
  (4) The singlet reversal (G2(d)): x = 0.1, a Delta Delta-bar singlet coupling at w = 34.3 (|y| = 1.07 g); crossing
      logs t* = lambda0/b for D5 and LK without and with the singlet's F-term in the light mode's scalar loops.
  (5) The tuning arithmetic with n families (G10).
"""
import itertools
import numpy as np


def su_n_generators(n):
    gens = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, n):
        m = np.zeros((n, n), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        gens.append(m / np.sqrt(2 * k * (k + 1)))
    return gens


T4 = su_n_generators(4)
E10 = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4), complex)
        if i == j:
            m[i, i] = 1
        else:
            m[i, j] = m[j, i] = 1 / np.sqrt(2)
        E10.append(m)
E10 = np.array(E10)


def rep10(T):
    return np.array([[np.trace(E10[k].conj().T @ (T @ E10[l] + E10[l] @ T.T)) for l in range(10)] for k in range(10)])


T10 = [rep10(T) for T in T4]
eps = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    eps[i, j, k] = s
L3 = [-1j * eps[k] for k in range(3)]
I10, I3 = np.eye(10), np.eye(3)
G4 = [np.kron(t, I3) for t in T10]
G2 = [np.kron(I10, l) for l in L3]
GEN = G4 + G2


def vec_from_S(Slist):
    c = np.array([[np.trace(E10[k].conj().T @ Slist[m]) for m in range(3)] for k in range(10)])
    v = c.reshape(-1)
    return v / np.linalg.norm(v)


def S_from_vec(v):
    c = v.reshape(10, 3)
    return [np.einsum('k,kij->ij', c[:, m], E10) for m in range(3)]


e4 = np.zeros(4); e4[3] = 1
t_iso = np.array([1, 1j, 0]) / np.sqrt(2)
t_real = np.array([0, 0, 1.0])
A_rank1 = np.outer(e4, e4).astype(complex)
A_rank4 = np.eye(4, dtype=complex) / 2


def factorised(A, t):
    return vec_from_S([A * t[m] for m in range(3)])


def stabiliser_dim(v):
    cols = np.array([g @ v for g in GEN]).T
    s = np.linalg.svd(np.vstack([cols.real, cols.imag]), compute_uv=False)
    return int(np.sum(s < 1e-9))


def dterm(v):
    mu = np.array([np.real(np.vdot(v, g @ v)) for g in GEN])
    return 0.5 * mu @ mu


sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
epsm = np.array([[0, 1], [-1, 0]], complex)


def vmass(v):
    w = np.array([g @ v for g in GEN])
    return 2 * np.real(w.conj() @ w.T)


def trv4(v):
    return float(np.sum(np.linalg.eigvalsh(vmass(v)) ** 2))


def maj_singular(v):
    S = S_from_vec(v)
    return np.linalg.svd(sum(np.kron(S[m], sig[m] @ epsm) for m in range(3)), compute_uv=False)


def sf(v):
    return float(np.sum(maj_singular(v) ** 4) / 4)


RG = np.array([np.block([[np.real(g), -np.imag(g)], [np.imag(g), np.real(g)]]) for g in GEN])


def scalar_m2(v):
    psi = np.concatenate([v.real, v.imag])
    Rp = RG @ psi
    return 2 * Rp.T @ Rp + np.einsum('a,aij->ij', Rp @ psi, RG)


def trs4(v):
    return float(np.sum(np.linalg.eigvalsh(scalar_m2(v)) ** 2))


G2_, FG, NF = 0.5, 1.0, 3
L11 = np.log((5e17 / 4.43e13) ** 2)
C64 = 1 / (64 * np.pi ** 2)


def indicator(inv, x, g2=G2_, fg=FG, nf=NF, s=0):
    VD, TV, SF, TS = inv
    cth4 = ((1 + np.sqrt(x)) / 2) ** 2
    return x * g2 * VD - L11 * C64 * g2 ** 2 * (3 * TV - 2 * nf * fg ** 4 * cth4 * SF + s * x ** 2 * TS)


def invariants(v):
    return dterm(v), trv4(v), sf(v), trs4(v)


# ---------------------------------------------------------------- (1) LK
def block34(M2):
    M = np.zeros((4, 4), complex)
    M[2:, 2:] = M2
    return M


LK = vec_from_S([block34(sig[m] @ epsm) for m in range(3)])
LKp = vec_from_S([block34(sg * sig[m] @ epsm) for m, sg in zip(range(3), (1, 1, -1))])   # reflected locking
ORB = {"D5": factorised(A_rank1, t_iso), "KB": factorised(A_rank4, t_iso), "KB-real": factorised(A_rank4, t_real),
       "LK": LK, "LK'": LKp}
INV = {n: invariants(v) for n, v in ORB.items()}
print("K11b (1) LK = sum_m tau_m^(34) (x) e_m (referee G4), against the reference orbits (unit norm):")
for n, v in ORB.items():
    VD, TV, SF, TS = INV[n]
    print(f"    {n:8s} V_D {VD:.6f}  Tr m_V^4 {TV:9.6f}  S_F {SF:.6f}  Tr m_S^2 {np.trace(scalar_m2(v)):.4f}  "
          f"Tr m_S^4 {TS:10.6f}  stabiliser dim {stabiliser_dim(v)}")
print(f"    exact values claimed for LK: V_D 1/4, Tr m_V^4 73/3 = {73 / 3:.6f}, S_F 7/12 = {7 / 12:.6f}, "
      f"Tr m_S^4 127/3 = {127 / 3:.6f}")
ev = np.sort(np.linalg.eigvalsh(vmass(LK)))[::-1]
print("    LK vector mass^2 spectrum (nonzero):", np.round(ev[ev > 1e-9], 6))
print("    LK Majorana singular values (nonzero):", np.round(np.sort(maj_singular(LK))[::-1][:4], 6),
      f"(sqrt3/2 = {np.sqrt(3) / 2:.6f}, 1/(2 sqrt3) = {1 / (2 * np.sqrt(3)):.6f})")
mu4 = np.array([np.real(np.vdot(LK, g @ LK)) for g in G4]); mu2 = np.array([np.real(np.vdot(LK, g @ LK)) for g in G2])
print(f"    LK moment maps: |mu4|^2 = {mu4 @ mu4:.6f}, |mu2|^2 = {mu2 @ mu2:.2e}")


# ---------------------------------------------------------------- (2) pairwise crossings in the K11 indicator
def crossing(name, s=0, lo=1e-6, hi=1.0):
    f = lambda x: indicator(INV[name], x, s=s) - indicator(INV["D5"], x, s=s)
    if f(lo) * f(hi) > 0:
        return None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(lo) * f(mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


print("\nK11b (2) pairwise crossings with D5 in the K11 indicator, s = 0, baseline (g^2 0.5, f = g, n_f 3, L 18.66):")
for n in ("LK", "KB-real"):
    xc = crossing(n)
    print(f"    D5 = {n:8s} at x = {xc:.4f}, |B|/|dm^2| = {0.5 * np.sqrt(1 / xc - 1):.4f}")
for n in ("LK", "KB-real"):
    d = indicator(INV[n], 1.0) - indicator(INV["D5"], 1.0)
    print(f"    x = 1: I({n}) - I(D5) = {d:+.5f}")
VD, TV, SF, TS = INV["LK"]; VD5, TV5, SF5, TS5 = INV["D5"]
print(f"    margins against LK at x = 1: tree {G2_ * (VD5 - VD):.4f}, gauge box {L11 * C64 * G2_ ** 2 * 3 * (TV5 - TV):.4f},"
      f" scalar loops {L11 * C64 * G2_ ** 2 * (TS5 - TS):.4f}, Majorana {L11 * C64 * G2_ ** 2 * 2 * NF * (SF5 - SF):+.4f}")


# ---------------------------------------------------------------- (3) radiative reading at x = 1
def bcoef(inv, x, g2, fg, nf, s, extra=0.0):
    VD, TV, SF, TS = inv
    cth4 = ((1 + np.sqrt(x)) / 2) ** 2
    return C64 * (g2 ** 2 * (3 * TV - 2 * nf * fg ** 4 * cth4 * SF + s * x ** 2 * TS) + extra)


print("\nK11b (3) radiative reading at x = 1 (B = 0): (20',1,1) is 0 at D5 and at KB (NOTE.md 3.3 table), so")
print("    t*(KB)/t*(D5) = [V_D(KB)/V_D(D5)] b(D5)/b(KB) whatever the F-term weight; < 1 means KB destabilises first.")
for fg, nf, lab in ((1.0, 3, "f = g, 3 families"), (1.633, 3, "record, 3 families"), (2.828, 1, "record, 1 family")):
    for s in (0, 1):
        bD, bK = bcoef(INV["D5"], 1, G2_, fg, nf, s), bcoef(INV["KB"], 1, G2_, fg, nf, s)
        r = (INV["KB"][0] / INV["D5"][0]) * bD / bK if bD > 0 else float("nan")
        print(f"    {lab:20s} s={s}: b(D5) {bD:+.5f}, b(KB) {bK:+.5f}, t*(KB)/t*(D5) = "
              + (f"{r:.3f}" if bD > 0 else "n/a (b(D5) < 0: D5 never destabilises)"))


# ---------------------------------------------------------------- (4) the singlet reversal
def hf_canonical(v, kappa):
    """Canonical-field Hessian of kappa |chi|^4 (same normalisation as scalar_m2)."""
    psi = np.concatenate([v.real, v.imag])
    return kappa * (2 * np.eye(60) + 4 * np.outer(psi, psi))


x, w = 0.1, 34.3
kappa = w * G2_ * (1 - x) / 4 / 30
print(f"\nK11b (4) singlet reversal (referee G2(d)): x = {x}, w = {w} (|y|/g = {np.sqrt(w / 30):.3f}), "
      f"kappa = {kappa:.4f} per |chi|^4, s = 1")
for loops in (False, True):
    out = []
    for n in ("D5", "LK"):
        v = ORB[n]
        lam0 = x * G2_ * INV[n][0] + kappa
        if loops:
            H = x * G2_ * scalar_m2(v) + hf_canonical(v, kappa)
            extra = float(np.sum(np.linalg.eigvalsh(H) ** 2)) - x ** 2 * G2_ ** 2 * INV[n][3]
            cross = 2 * np.trace(scalar_m2(v) @ hf_canonical(v, kappa)) / kappa
        else:
            extra, cross = 0.0, float("nan")
        b = bcoef(INV[n], x, G2_, FG, NF, 1, extra)
        out.append((n, lam0, b, lam0 / b, cross / 2))
    tag = "with the F-term in the scalar loops" if loops else "tree-level F-term only"
    print(f"    {tag}: " + "; ".join(f"{n}: lambda0 {l0:.4f}, b {b:.5f}, t* {t:.3f}" for n, l0, b, t, c in out)
          + f"  -> first: {min(out, key=lambda p: p[3])[0]}")
    if loops:
        for n, l0, b, t, c in out:
            print(f"      check Tr(H_D H_F)/kappa at {n}: {c:.4f} vs 26 + 24 V_D = {26 + 24 * INV[n][0]:.4f}")

# ---------------------------------------------------------------- (5) tuning arithmetic
print("\nK11b (5) the tuning |dm^2| <~ eps mbar^2 against dm^2 ~ (n f^2/8 pi^2) M_s^2: eps (8 pi^2/(n f^2)) (m_R/M_s)^2")
for n, f2 in ((1, 1.0), (3, 1.0), (3, 0.5), (1, 0.5)):
    print(f"    n = {n}, f^2 = {f2}: {(8 * np.pi ** 2 / (n * f2)) * (4.43e13 / 5e17) ** 2:.2e} x eps")
