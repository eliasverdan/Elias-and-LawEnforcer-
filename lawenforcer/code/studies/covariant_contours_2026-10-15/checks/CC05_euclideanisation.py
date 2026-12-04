"""CC05 - Item (3): does "the Euclideanisations of the quadratic action are exactly the observer polarisations"
(RESULTS_2026-09-18_euclideanisation_uniqueness.md, with Q1 of RESULTS_2026-09-18_qg_tests.md) survive with
gauge-covariant contours?

Conventions of Q1/Q4: V = Sym^2(R^4) with the same real components for both signatures; G_eta (mostly plus) and
G_delta at lam = -1/2; a Euclidean datum (delta', S) with S the G_delta'-reflection in a negative line v;
Q_E = G_delta'(S.,.); R = G_eta^-1 Q_E; "polarisation" means R^2 = 1 (G_eta-self-adjoint involution with
G_eta(R.,.) > 0).  The observer polarisation of n: R_n = +1 on V+ = static (+) R ell, -1 on V- = shifts (+) R eta.

 (a) Q1 control: the trace flip gives R_phys = R_{e_0}, eigenvalues +1 (x6), -1 (x4), stabiliser so(6)+so(4).
 (b) At theta = 0 the per-k plane IS a Q4 datum: Gamma_k(0) = (c_k)^perp (+) i R c_k with c_k = delta + 2 kk/|k|^2,
     the de Donder lift of the k-transverse trace (G_delta(c_k, c_k) < 0).  It differs from the ultralocal GHP plane
     V_0 (+) i R delta only in the 2-plane span(kk, c_k): the trace is delta = c_k - 2 kk/|k|^2, i.e. the
     gauge-invariant conformal mode MINUS the longitudinal gauge direction.
 (c) Under Q1's map the per-k datum is not a polarisation: ||R_k^2 - 1|| = O(1) for every k (and R_k^2 is not a
     multiple of 1).  The Q1 identity "physical Euclideanisation = observer polarisation" holds for the trace flip
     only.
 (d) Under the KSW frame transport, with the conventions beta = 1/2 and xi^mu real, the Lorentzian end plane is
     W+ (+) iW- with tau_k = +1/-1 on W+/W-: an involution, G_eta-self-adjoint, but G_eta(tau_k.,.) has inertia
     (7,3) / (9,1): not a polarisation; commutant so(6,3) (36) or so(6,1)+so(3) (24).  Convention-dependent (CC04.h).
 (e) Theorem (convention-free): no polarisation of the fibre that preserves N_k^R and induces the per-k J_k on V/N_k
     is an observer polarisation, because eta = c_k - (2/c)kk with G_eta(kk,kk) = c^2/2 > 0 and every observer
     polarisation flips eta.  Checked with a uniform lower bound on 1600 random completions.
 (f) The physical-quotient polarisation J_k (the per-k Euclideanisation proper) has the automatic stabiliser of a
     polarisation of a 6-dim space: so(5) for timelike k, so(3)+so(3) for spacelike k.
"""
import math

import numpy as np
from scipy.linalg import expm

from cc_common import (Recorder, banner, g_path, G_form, gram, inertia, per_k_contour, coords, plane_Q,
                       principal_angles, rand_real_k, odot, ETA, st_slices, cfac, lift)

banner("CC05  item (3): the 18 Sep Euclideanisation result with gauge-covariant contours")
rec = Recorder("CC05_euclideanisation")
rng = np.random.default_rng(1505)
PI = math.pi
stc = st_slices()

# real basis of V = Sym^2(R^4) (matrix units, coordinates = upper triangle)
EB = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4))
        m[i, j] = m[j, i] = 1.0
        EB.append(m)
DEL = np.eye(4)
ETAr = ETA.real
G_eta = np.array([[G_form(ETAr, a, b).real for b in EB] for a in EB])
G_del = np.array([[G_form(DEL, a, b).real for b in EB] for a in EB])


def vec(h):
    """coordinates of a real symmetric matrix in the basis EB (upper triangle)."""
    return np.array([h[i, j] for i in range(4) for j in range(i, 4)], dtype=float)


def reflection(G, v):
    """G-orthogonal reflection in the line v (matrix acting on coordinate vectors)."""
    return np.eye(10) - 2 * np.outer(v, G @ v) / (v @ G @ v)


def R_of(v, G_e=G_del):
    S = reflection(G_e, v)
    return np.linalg.solve(G_eta, G_e @ S)


def stab_dim(G, T, tol=1e-9):
    """dim {X in gl(n,R): X^T G + G X = 0, X T = T X}."""
    n = G.shape[0]
    rows = []
    for M_ in (G,):
        L = np.zeros((n * n, n * n))
        L2 = np.zeros((n * n, n * n))
        for p in range(n):
            for q in range(n):
                X = np.zeros((n, n))
                X[p, q] = 1.0
                L[:, p * n + q] = (X.T @ M_ + M_ @ X).ravel()
                L2[:, p * n + q] = (X @ T - T @ X).ravel()
        rows += [L, L2]
    s = np.linalg.svd(np.vstack(rows), compute_uv=False)
    return int(np.sum(s < tol * s[0]))


# ---------------------------------------------------------------- (a) Q1 control
R_phys = R_of(vec(DEL))
ev = np.sort(np.linalg.eigvals(R_phys).real)
ell = np.diag([3.0, 1, 1, 1])
Vp0 = [vec(h.real) for h in stc.static_modes()] + [vec(ell)]
Vm0 = [vec(h.real) for h in stc.shift_modes()] + [vec(ETAr)]
B0 = np.array(Vp0 + Vm0).T
Rn0 = B0 @ np.diag([1.0] * 6 + [-1.0] * 4) @ np.linalg.inv(B0)
okq1 = (np.allclose(R_phys @ R_phys, np.eye(10), atol=1e-12) and np.allclose(ev, [-1] * 4 + [1] * 6, atol=1e-12)
        and np.allclose(R_phys, Rn0, atol=1e-12) and stab_dim(G_eta, R_phys) == 21)
rec.add("CC05.a", "Q1 control: the ultralocal trace flip gives R_phys = R_{e_0} (eigenvalues +1 x6, -1 x4), stabiliser "
        "dim 21 = so(6)+so(4)", "proved", okq1, f"eigenvalues {np.round(ev, 12)}; stabiliser {stab_dim(G_eta, R_phys)}",
        "1e-12")

# ---------------------------------------------------------------- (b) the per-k plane at theta = 0 is a Q4 datum
ok_b, angs = True, []
for _ in range(20):
    k = rng.normal(size=4)
    k2 = k @ k
    ck = DEL + 2 * np.outer(k, k) / k2
    gb, ph, _ = per_k_contour(0.0, k)
    # (c_k)^perp_delta (+) i R c_k
    vck = vec(ck)
    perp = [b for b in np.linalg.svd(np.outer(G_del @ vck, np.ones(1)).T)[2][1:]]       # 9 vectors G_del-orthogonal
    perp_m = []
    for p_ in perp:
        h = np.zeros((4, 4))
        for x_, (i, j) in zip(p_, [(i, j) for i in range(4) for j in range(i, 4)]):
            h[i, j] = h[j, i] = x_
        perp_m.append(h.astype(complex))
    datum = perp_m + [1j * ck.astype(complex)]
    ok_b &= G_form(DEL, ck, ck).real < 0 and principal_angles(gb + ph, datum).max() < 1e-6
    # difference with the ultralocal GHP plane V_0 (+) i R delta: only the (kk, c_k) 2-plane
    ghp = stc.frame_slice(0.0)
    angs.append(np.sort(principal_angles(gb + ph, ghp))[::-1][:3])
    ok_b &= np.allclose(odot(k, k / k2), ck - DEL)
angs = np.array(angs)
ok_b &= np.all(angs[:, 2] < 1e-6) and np.all(angs[:, 1] > 1e-3)
rec.add("CC05.b", "theta = 0: the per-k plane is the Q4 datum (delta, flip of c_k = delta + 2kk/|k|^2), c_k G_delta-negative; "
        "it differs from the ultralocal GHP plane only in the 2-plane span(kk, c_k) (two nonzero principal angles): the "
        "trace delta = c_k - k(.)(k/|k|^2) is the gauge-invariant conformal mode minus the longitudinal gauge direction",
        "proved", ok_b, f"largest three angles to the GHP plane, ranges: {angs[:, 0].min():.3f}-{angs[:, 0].max():.3f}, "
        f"{angs[:, 1].min():.3f}-{angs[:, 1].max():.3f}, max third {angs[:, 2].max():.1e}", "1e-6 rad (arccos round-off)")

# ---------------------------------------------------------------- (c) Q1's map: the per-k datum is not a polarisation
defects, scaled = [], []
for _ in range(200):
    k = rng.normal(size=4)
    ck = DEL + 2 * np.outer(k, k) / (k @ k)
    R = R_of(vec(ck))
    R2 = R @ R
    defects.append(np.linalg.norm(R2 - np.eye(10)))
    scaled.append(np.linalg.norm(R2 / (np.trace(R2) / 10) - np.eye(10)))
k0 = np.array([1.0, 0, 0, 0])
R_t = R_of(vec(DEL + 2 * np.outer(k0, k0)))
d_t = np.linalg.norm(R_t @ R_t - np.eye(10))
rec.add("CC05.c", "under Q1's identification the per-k Euclidean datum never gives a polarisation: ||R_k^2 - 1|| and "
        "||R_k^2/(tr R_k^2/10) - 1|| are O(1) for 200 random Euclidean k (k = e_0 is Q4.2's phi' != 0 case)", "verified",
        min(defects) > 0.3 and min(scaled) > 0.1,
        f"||R^2 - 1|| in [{min(defects):.2f}, {max(defects):.2f}]; scaled in [{min(scaled):.2f}, {max(scaled):.2f}]; "
        f"k = e_0: {d_t:.3f}", "> 0.3 / > 0.1")

# ---------------------------------------------------------------- (d) KSW transport: tau_k at theta = pi


def split_real_imag(basis):
    """W+ = Gamma cap R^10, W- = (Gamma cap iR^10)/i for a real 10-plane Gamma in C^10 (coordinates EB)."""
    Z = np.array([coords(b) for b in basis]).T                       # 10 x 10 complex
    # x in R^10 with Im(Z x) = 0 gives the real vectors of Gamma; Re(Z x) = 0 the imaginary ones
    U, s, Vt = np.linalg.svd(Z.imag)
    kerI = Vt[np.sum(s > 1e-9):].T
    U, s, Vt = np.linalg.svd(Z.real)
    kerR = Vt[np.sum(s > 1e-9):].T
    Wp = (Z @ kerI).real
    Wm = (Z @ kerR).imag
    return Wp, Wm


ok_d, dims, rows = True, {}, []
for kind in ("timelike", "spacelike"):
    for _ in range(4):
        k = rand_real_k(rng, kind)
        gb, ph, _ = per_k_contour(PI, k)
        Wp, Wm = split_real_imag(gb + ph)
        ok_split = Wp.shape[1] + Wm.shape[1] == 10
        T = np.hstack([Wp, Wm])
        tau = T @ np.diag([1.0] * Wp.shape[1] + [-1.0] * Wm.shape[1]) @ np.linalg.inv(T)
        Gt = G_eta @ tau
        sa = np.allclose(Gt, Gt.T, atol=1e-9)
        inr = inertia(0.5 * (Gt + Gt.T))
        sd = stab_dim(G_eta, tau)
        want = ((7, 3, 0), 36) if kind == "timelike" else ((9, 1, 0), 24)
        ok_d &= ok_split and sa and np.allclose(tau @ tau, np.eye(10), atol=1e-9) and (inr, sd) == want
    rows.append(f"{kind}: dim W+/W- = {Wp.shape[1]}/{Wm.shape[1]}, G_eta(tau.,.) inertia {inr}, commutant dim {sd}")
rec.add("CC05.d", "conventions beta = 1/2 and xi^mu real (CC04.h shows that both matter): the Lorentzian end plane is "
        "W+ (+) iW-; tau_k (+1 on W+, -1 on W-) is a G_eta-self-adjoint involution but G_eta(tau_k.,.) is indefinite, so "
        "it is not a polarisation; commutant so(6,3) (36) for timelike k, so(6,1)+so(3) (24) for spacelike k", "proved",
        ok_d,
        " | ".join(rows), "exact")

# ---------------------------------------------------------------- (e) no completion is an observer polarisation
# Theorem.  Let tau' be a polarisation of (V, G_eta) that preserves N_k^R and induces the per-k polarisation J_k on
# V/N_k (being G_eta-self-adjoint it then preserves the G-orthogonal slice N_k^perp, where it is J_k).  Every observer
# polarisation has R_n eta = -eta.  But eta = c_k - (2/c) kk with c_k in N_k^perp, J_k c_k = -c_k, kk in N_k^R and
# G_eta(kk, kk) = c^2/2 > 0.  If tau' eta = -eta then tau' kk = -kk, putting a G-positive vector into the G-negative
# space of tau': impossible.  Quantitatively: tau' eta + eta = 2 (V+ part of the N_k-component of eta), whose G-norm is
# at least G(eta_N, eta_N) = 2, so ||tau' eta + eta|| >= 2 sqrt(2/||G||) for EVERY such completion (coordinate norm,
# ||G|| = spectral norm of G_eta in these coordinates).  No rapidity cap and no choice of completion enter.
R_MAX = 8.0


def observer_Vm(params):
    """V- of the observer n = L e_0, L the boost with rapidity vector params: h -> L^-T h L^-1 applied to V-_{e0}."""
    v = np.asarray(params, dtype=float)
    r0 = np.linalg.norm(v)
    r = R_MAX * math.tanh(r0 / R_MAX)
    v = v * (r / r0) if r0 > 0 else v
    L = np.eye(4)
    if r > 0:
        u = v / r
        L[0, 0] = math.cosh(r)
        L[0, 1:] = L[1:, 0] = math.sinh(r) * u
        L[1:, 1:] = np.eye(3) + (math.cosh(r) - 1) * np.outer(u, u)
    Li = np.linalg.inv(L)
    out = []
    for x in Vm0:
        h = np.zeros((4, 4))
        for x_, (i, j) in zip(x, [(i, j) for i in range(4) for j in range(i, 4)]):
            h[i, j] = h[j, i] = x_
        out.append(vec(Li.T @ h @ Li))
    return np.array(out).T


eta_v = vec(ETAr)
Gnorm = float(np.linalg.norm(G_eta, 2))
bound = 2 * math.sqrt(2 / Gnorm)
# every observer's V- contains eta
ok_obs = True
for _ in range(20):
    Vm_n = observer_Vm(rng.normal(size=3) * rng.uniform(0, 3))
    ok_obs &= np.linalg.matrix_rank(np.column_stack([Vm_n, eta_v]), tol=1e-8) == 4
ok_e, worst, n_pol, rows = ok_obs, np.inf, 0, []
for kind in ("timelike", "spacelike"):
    dev_id, dev_kk = 0.0, 0.0
    for _ in range(4):
        k = rand_real_k(rng, kind)
        g = g_path(PI)
        c = cfac(g, k).real
        gb, ph, d = per_k_contour(PI, k)
        ck = lift(g, k, d["P"], d["gamma"], 0.5).real                  # de Donder lift of the k-transverse trace
        kk = np.outer(k, k)
        dev_id = max(dev_id, float(np.max(np.abs(ETAr - (ck - (2 / c) * kk)))))
        dev_kk = max(dev_kk, abs(G_form(ETA, kk, kk).real - c ** 2 / 2))
        Wp_ph, Wm_ph = split_real_imag(ph)                              # the per-k physical polarisation J_k
        ok_e &= np.linalg.matrix_rank(np.column_stack([Wm_ph, vec(ck)]), tol=1e-8) == Wm_ph.shape[1]
        N = np.array([vec(b.real) for b in gb]).T
        GN = N.T @ G_eta @ N
        w, U = np.linalg.eigh(0.5 * (GN + GN.T))
        B0 = U @ np.diag(np.abs(w) ** -0.5)
        J0 = np.diag(np.sign(w))
        for _ in range(200):
            A = rng.normal(size=(4, 4)) * rng.uniform(0, 1.2)            # boosts kept well-conditioned (cond < ~1e7)
            Bn = B0 @ expm(J0 @ (A - A.T))                            # a random G-orthonormal basis of N_k^R
            T_ = np.hstack([N @ Bn, Wp_ph, Wm_ph])
            sg = list(np.sign(w)) + [1.0] * Wp_ph.shape[1] + [-1.0] * Wm_ph.shape[1]
            tau = T_ @ np.diag(sg) @ np.linalg.inv(T_)
            M = G_eta @ tau
            pol = np.allclose(M, M.T, atol=1e-7 * np.abs(M).max()) and np.linalg.eigvalsh(0.5 * (M + M.T)).min() > 0
            n_pol += int(pol)
            rel = float(np.linalg.norm(tau @ eta_v + eta_v))
            worst = min(worst, rel)
            ok_e &= pol and rel >= bound * (1 - 1e-8)
    ok_e &= dev_id < 1e-10 and dev_kk < 1e-10
    rows.append(f"{kind}: |eta - (c_k - (2/c)kk)| {dev_id:.1e}, |G(kk,kk) - c^2/2| {dev_kk:.1e}")
rec.add("CC05.e", "no completion of the per-k Euclideanisation is an observer polarisation (theorem): eta = c_k - (2/c)kk with "
        "J_k c_k = -c_k and G_eta(kk,kk) = c^2/2 > 0, while every observer polarisation flips eta; so every polarisation "
        "that preserves N_k^R and induces J_k has ||tau' eta + eta|| >= 2 sqrt(2/||G||).  Checked on 8 momenta x 200 "
        "random completions (random boosts of the gauge block) and 20 random observers", "proved", ok_e,
        " | ".join(rows) + f"; every observer's V- contains eta: {ok_obs}; completions that are polarisations: "
        f"{n_pol}/1600; min ||tau' eta + eta|| = {worst:.3f} >= bound {bound:.3f}", "analytic bound")

# ---------------------------------------------------------------- (f) stabiliser of the quotient polarisation J_k
ok_f, rows = True, []
for kind in ("timelike", "spacelike"):
    k = rand_real_k(rng, kind)
    gb, ph, d = per_k_contour(PI, k)
    P = d["P"]
    gam = d["gamma"].real
    gi = np.linalg.inv(gam)
    QB = []
    for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
        m = np.zeros((3, 3))
        m[i, j] = m[j, i] = 1.0
        QB.append(m)
    Rq = np.array([[np.trace(gi @ a @ gi @ b) - np.trace(gi @ a) * np.trace(gi @ b) for b in QB] for a in QB])
    # C_k(pi) = {A sigma A} in P-coordinates: split into real and imaginary parts
    Z = np.array([[s_[i, j] for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]] for s_ in d["sP"]]).T
    U, s, Vt = np.linalg.svd(Z.imag)
    Wp = (Z @ Vt[np.sum(s > 1e-9):].T).real
    U, s, Vt = np.linalg.svd(Z.real)
    Wm = (Z @ Vt[np.sum(s > 1e-9):].T).imag
    T = np.hstack([Wp, Wm])
    J = T @ np.diag([1.0] * Wp.shape[1] + [-1.0] * Wm.shape[1]) @ np.linalg.inv(T)
    maj = Rq @ J                                    # R_k(J.,.) in the coordinates of QB
    pos = np.all(np.linalg.eigvalsh(0.5 * (maj + maj.T)) > 0)
    sd = stab_dim(Rq, J)
    want = 10 if kind == "timelike" else 6
    ok_f &= pos and sd == want and np.allclose(J @ J, np.eye(6), atol=1e-9)
    rows.append(f"{kind}: R_k inertia {inertia(Rq)}, majorant positive {pos}, stabiliser dim {sd}")
rec.add("CC05.f", "the per-k Euclideanisation proper is the polarisation J_k of the 6-dim physical quotient "
        "(R_k(J_k.,.) > 0); its stabiliser is the maximal compact subalgebra of so(R_k), so(5) (dim 10) for timelike k and "
        "so(3)+so(3) (dim 6) for spacelike k, as for any polarisation of a (5,1) or (3,3) space: there is no so(6,4) "
        "object here to compare with Pati-Salam",
        "proved", ok_f, " | ".join(rows), "exact")
rec.finish()
