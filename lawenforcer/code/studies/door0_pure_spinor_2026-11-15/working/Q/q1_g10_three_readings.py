"""Scoping D0P, Agent Q, check 1: G10's summed charge variance in three readings of the Majorana block.

Rates: gamma_c >= 0 multiplies all 15 su(4) generators, gamma_w >= 0 all 3 su(2)_R generators (a gauge-invariant
environment couples to the Casimir of each simple factor). Generators normalised tr T_a T_b = delta_ab / 2 on the 4
and on the 2. Purity-loss rate of a state under Lindblad operators Q_a with rates gamma_a: -d tr(rho^2)/dt =
2 sum_a gamma_a Var(Q_a). We report V = sum_a gamma_a Var(Q_a).

(a) single line z in C^8 = C^4 (x) C^2: V_a = sum gamma_a (z^dag T_a^2 z - (z^dag T_a z)^2)   (G10's functional).
(b) bosonic scalar field H in Sym^2(C^8) (the record's linear field), T_a acting by H -> T_a H + H T_a^T:
    (b1) Glauber coherent state, amplitude sqrt(N) H, |H| = 1: Var(Q_a) = N |T_a.H|^2 (shot noise, no subtraction);
    (b2) number state, N quanta in mode H: Var(Q_a) = N (|T_a.H|^2 - <H,T_a.H>^2) (Perelomov, the record's CL 3.1).
(c) fermion pair condensate (BCS / Bogoliubov), modes a_I = c_{k,I}, b_I = c_{-k,I}, state N exp(a^dag g b^dag)|0>,
    g = f(H) (same singular vectors), charges Q_a = a^dag T a + b^dag T b; Var from Wick's theorem:
    Var = tr(M^2 Gam^T) - tr(M Gam^T M Gam^T) - tr(M K M^T K*), Gam = <c^dag c>, K = <c c>, M = T (+) T.
    Closed form for rank one (H = z z^T, pair-mode occupation p): V_c = 2p C2_g + (2p - 4p^2) |mu_g(z)|^2.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"
import numpy as np

rng = np.random.default_rng(20261115)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)


def gellmann(n):
    G = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j] = E[j, i] = 0.5; G.append(E)
            E = np.zeros((n, n), complex); E[i, j] = -0.5j; E[j, i] = 0.5j; G.append(E)
    for k in range(1, n):
        D = np.zeros((n, n), complex); D[:k, :k] = np.eye(k); D[k, k] = -k
        G.append(D / np.sqrt(2 * k * (k + 1)))
    return G


Tc = [np.kron(g, np.eye(2)) for g in gellmann(4)]      # 15, on C^8 = C^4 (x) C^2, index (i,a) -> 2i+a
Tw = [np.kron(np.eye(4), g) for g in gellmann(2)]      # 3
for T in Tc[:1] + Tw[:1]:
    pass
assert abs(np.trace(gellmann(4)[0] @ gellmann(4)[0]) - 0.5) < 1e-12


def zfam(t):
    Z = np.zeros((4, 2), complex); Z[0, 0] = np.cos(t); Z[1, 1] = np.sin(t)
    return Z.reshape(8)                                   # x = cos t, y = sin t; t=0 D5, t=pi/4 E


def f6_of(t):
    x, y = np.cos(t), np.sin(t)
    return x * x * y * y                                  # sextet fraction of zz^T for unit z


def sextet_block(rankA=2):
    A = np.zeros((4, 4), complex)
    A[0, 1], A[1, 0] = 1, -1
    if rankA == 4:
        A[2, 3], A[3, 2] = 1, -1
    H = np.kron(A, eps)
    return H / np.linalg.norm(H)


def var_a(z, gc, gw):
    z = z / np.linalg.norm(z)
    v = 0.0
    for g, Ts in ((gc, Tc), (gw, Tw)):
        v += g * sum((np.vdot(z, T @ T @ z) - np.vdot(z, T @ z) ** 2).real for T in Ts)
    return v


def act(T, H):
    return T @ H + H @ T.T


def var_b(H, gc, gw, number_state=False):
    H = H / np.linalg.norm(H)
    v = 0.0
    for g, Ts in ((gc, Tc), (gw, Tw)):
        for T in Ts:
            X = act(T, H)
            s = np.vdot(X, X).real
            if number_state:
                s -= abs(np.vdot(H, X)) ** 2
            v += g * s
    return v


def gaussian_var(Hpair, pfun, gc, gw, fill_unpaired=False):
    """BCS state with pairing g = W diag(s) V^dag sharing H's singular vectors; occupations p_k = pfun(sigma_k).
    fill_unpaired: modes outside the pairing image are filled (p = 1) instead of empty (Fermi-sea check)."""
    W, sig, Vh = np.linalg.svd(Hpair)
    V = Vh.conj().T
    p = np.array([pfun(s) if s > 1e-12 else (1.0 if fill_unpaired else 0.0) for s in sig])
    d = np.sqrt(np.clip(p * (1 - p), 0, None))
    d[sig <= 1e-12] = 0.0
    Ga = W.conj() @ np.diag(p) @ W.T
    Gb = V @ np.diag(p) @ V.conj().T
    Kab = -(W @ np.diag(d) @ V.conj().T)
    n = 8
    Gam = np.zeros((16, 16), complex); Gam[:n, :n] = Ga; Gam[n:, n:] = Gb
    K = np.zeros((16, 16), complex); K[:n, n:] = Kab; K[n:, :n] = -Kab.T
    v = 0.0
    for g, Ts in ((gc, Tc), (gw, Tw)):
        for T in Ts:
            M = np.zeros((16, 16), complex); M[:n, :n] = T; M[n:, n:] = T
            val = (np.trace(M @ M @ Gam.T) - np.trace(M @ Gam.T @ M @ Gam.T) - np.trace(M @ K @ M.T @ K.conj()))
            v += g * val.real
    return v


def closed_form_c(z, p, gc, gw):
    z = z / np.linalg.norm(z)
    C2 = gc * 15 / 8 + gw * 3 / 4
    mu2 = gc * sum(np.vdot(z, T @ z).real ** 2 for T in Tc) + gw * sum(np.vdot(z, T @ z).real ** 2 for T in Tw)
    return 2 * p * C2 + (2 * p - 4 * p * p) * mu2


rates = [(1.0, 1.0), (1.0, 0.2), (1.0, 5.0), (1.0, 0.0), (0.0, 1.0)]
ts = [0, np.pi / 16, np.pi / 8, 3 * np.pi / 16, np.pi / 4]

print("=== (a) single line z: V_a along the Schmidt family (t=0 D5 ... t=pi/4 E) ===")
for gc, gw in rates:
    vals = [var_a(zfam(t), gc, gw) for t in ts]
    pred = [1.5 * gc + 0.5 * gw + (gc + gw) * f6_of(t) for t in ts]
    rnd = min(var_a(rng.normal(size=8) + 1j * rng.normal(size=8), gc, gw) for _ in range(3000))
    print(f" rates(c,w)=({gc},{gw}): " + " ".join(f"{v:.4f}" for v in vals)
          + f" | formula ok={np.allclose(vals, pred)} | min over 3000 random z = {rnd:.4f}")
print("  sextet direction: not representable (no line z has zz^T in (6,1,1); C5).")

print("\n=== Casimir operators on Sym^2(C^8) (36-dim): eigenvalues of sum T_a^2 per factor ===")
basis = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1
        basis.append(E / np.linalg.norm(E))
B = np.array([b.reshape(64) for b in basis]).T          # 64 x 36 orthonormal
for name, Ts in (("su(4)", Tc), ("su(2)_R", Tw)):
    Cop = np.zeros((36, 36), complex)
    for T in Ts:
        R = np.array([act(T, b).reshape(64) for b in basis]).T
        Rm = B.conj().T @ R
        Cop += Rm @ Rm
    ev = np.round(np.linalg.eigvalsh((Cop + Cop.conj().T) / 2), 6)
    vals, cnt = np.unique(ev, return_counts=True)
    print(f"  {name}: " + ", ".join(f"{v} (x{c})" for v, c in zip(vals, cnt)))

print("\n=== (b1) Glauber coherent state of H: V/N along the rank-one Schmidt family, and sextet ===")
for gc, gw in rates:
    vals = [var_b(np.outer(zfam(t), zfam(t)), gc, gw) for t in ts]
    pred = [gc * (4.5 - 2 * f6_of(t)) + gw * (2 - 2 * f6_of(t)) for t in ts]
    s2, s4 = var_b(sextet_block(2), gc, gw), var_b(sextet_block(4), gc, gw)
    print(f" rates=({gc},{gw}): " + " ".join(f"{v:.4f}" for v in vals)
          + f" | formula ok={np.allclose(vals, pred)} | sextet(rank4)={s2:.4f} sextet(rank8)={s4:.4f}")

print("\n=== (b2) number state (N quanta in mode H): V/N = Perelomov Delta on Sym^2 ===")
for gc, gw in rates:
    vals = [var_b(np.outer(zfam(t), zfam(t)), gc, gw, True) for t in ts]
    pa = [2 * var_a(zfam(t), gc, gw) for t in ts]
    s2, s4 = var_b(sextet_block(2), gc, gw, True), var_b(sextet_block(4), gc, gw, True)
    print(f" rates=({gc},{gw}): " + " ".join(f"{v:.4f}" for v in vals)
          + f" | =2*(a) on rank one: {np.allclose(vals, pa)} | sextet hw(rank4)={s2:.4f} sextet(rank8)={s4:.4f}")

print("\n=== (c) BCS pair condensate ===")
print(" validation: Wick formula vs closed form on rank one (random z, random p, random rates):")
err = 0.0
for _ in range(200):
    z = rng.normal(size=8) + 1j * rng.normal(size=8); z /= np.linalg.norm(z)
    p = rng.random(); gc, gw = rng.random(2)
    s = np.sqrt(p / (1 - p))
    v1 = gaussian_var(np.outer(z, z), lambda sig: p, gc, gw)
    v2 = closed_form_c(z, p, gc, gw)
    err = max(err, abs(v1 - v2))
print(f"   max |Wick - closed form| = {err:.2e}")
print(" (c1) rank-one family at fixed pair-mode occupation p (rates (1,1)): V_c(t) for t=0..pi/4")
for p in [0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0]:
    vals = [gaussian_var(np.outer(zfam(t), zfam(t)), lambda s, p=p: p, 1, 1) for t in ts]
    print(f"   p={p:4.2f}: " + " ".join(f"{v:.4f}" for v in vals)
          + f"   argmin: {'D5' if vals[0] < vals[-1] - 1e-12 else ('E' if vals[-1] < vals[0] - 1e-12 else 'flat')}")
print(" (c2) family g = s H at equal |H| = 1 (dilute s<<1 to dense), rates (1,1) and (1,0.2):")
print("      columns: D5, t=pi/8, E, sextet hw (rank 4), sextet rank 8; each divided by the total pair number sum p_k")
for gc, gw in [(1, 1), (1, 0.2)]:
    for s in [0.03, 0.3, 1.0, 3.0, 10.0]:
        row = []
        for H in [np.outer(zfam(0), zfam(0)), np.outer(zfam(np.pi / 8), zfam(np.pi / 8)),
                  np.outer(zfam(np.pi / 4), zfam(np.pi / 4)), sextet_block(2), sextet_block(4)]:
            H = H / np.linalg.norm(H)
            sig = np.linalg.svd(H, compute_uv=False)
            pf = lambda sg, s=s: (s * sg) ** 2 / (1 + (s * sg) ** 2)
            npair = sum(pf(x) for x in sig if x > 1e-12)
            row.append(gaussian_var(H, pf, gc, gw) / npair)
        print(f"   rates=({gc},{gw}) s={s:5.2f}: " + " ".join(f"{v:.4f}" for v in row))
print(" (c3) relativistic Majorana vacuum, mass matrix m H (|H| = 1, m = 1): p_i(k) = (1 - k/sqrt(k^2 + sigma_i^2))/2,")
print("      V = int_0^Lambda k^2 dk V_pair(k); columns D5, pi/8, E, sextet hw, sextet rank 8; rates (1,1) and (1,0.2)")
ks = np.linspace(1e-4, 200, 20001)
for gc, gw in [(1, 1), (1, 0.2)]:
    for Lam in [1.0, 3.0, 10.0, 200.0]:
        sel = ks <= Lam
        row = []
        for H in [np.outer(zfam(0), zfam(0)), np.outer(zfam(np.pi / 8), zfam(np.pi / 8)),
                  np.outer(zfam(np.pi / 4), zfam(np.pi / 4)), sextet_block(2), sextet_block(4)]:
            H = H / np.linalg.norm(H)
            kk = ks[sel][:: max(1, sel.sum() // 400)]
            vals = np.array([gaussian_var(H, lambda sg, k=k: 0.5 * (1 - k / np.sqrt(k * k + sg * sg)), gc, gw)
                             for k in kk])
            row.append(np.trapezoid(kk ** 2 * vals, kk))
        print(f"   rates=({gc},{gw}) Lambda={Lam:6.1f}: " + " ".join(f"{v:.4f}" for v in row))
print(" (c4) Fermi-sea check, rank one, p = 0.8 in the paired mode (rates (1,1)): D5 vs E")
for fill in [False, True]:
    vd = gaussian_var(np.outer(zfam(0), zfam(0)), lambda s: 0.8, 1, 1, fill_unpaired=fill)
    ve = gaussian_var(np.outer(zfam(np.pi / 4), zfam(np.pi / 4)), lambda s: 0.8, 1, 1, fill_unpaired=fill)
    lab = "other 7 modes filled (PS-symmetric Fermi sea)" if fill else "other 7 modes empty (sea polarised along z)"
    print(f"   {lab}: V(D5)={vd:.4f} V(E)={ve:.4f} -> {'D5' if vd < ve else 'E'}")
