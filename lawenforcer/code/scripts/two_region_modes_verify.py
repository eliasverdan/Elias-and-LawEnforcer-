"""Two-region (tag modes): engine validation.  C1, C2, C3 of the protocol + validation of the general-matrix exact
engine and of the M -> infinity bag formula against an independent discretisation and the stage-3 referee numbers.

Independent discretisation used here (written for this check): two-element p-version Legendre-Galerkin for the
first-order quadratic form ||D psi||^2 on [-L, 0] u [0, L], psi continuous at 0 (so the sigma_z delta(x) term of D^2
arises from the form, it is not put in by hand), essential outer conditions Pi_- psi = 0 with
chi(-L) = -sigma_z (x) 1, chi(+L) = +sigma_z (x) 1 (parity-symmetric, identical in the step and both references).
    I_B = sum_n B(t mu_n)[step] - 1/2 sum_n B(t mu_n)[D1 uniform] - 1/2 sum_n B(t mu_n)[D2 uniform].
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh, null_space
import two_region_modes_lib as ml

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)

def leg_tables(Np, nq):
    xq, wq = Lg.leggauss(nq)
    V = np.zeros((nq, Np + 1)); Vd = np.zeros((nq, Np + 1))
    for k in range(Np + 1):
        c = np.zeros(Np + 1); c[k] = 1
        V[:, k] = Lg.legval(xq, c); Vd[:, k] = Lg.legval(xq, Lg.legder(c))
    return V, Vd, wq

_TAB = {}
def galerkin_spectrum(DL, DR, L, Np, chiF=None):
    n = DL.shape[0]; nc = 2*n
    if Np not in _TAB:
        _TAB[Np] = leg_tables(Np, Np + 6)
    V, Vd, w = _TAB[Np]
    G_dd = Vd.T @ (w[:, None]*Vd); G_d0 = Vd.T @ (w[:, None]*V); G_00 = V.T @ (w[:, None]*V)
    A = np.kron(-1j*sx, np.eye(n))
    s = 2.0/L
    Ks = []
    for De in (DL, DR):
        B = np.kron(sy, De)
        Ks.append((L/2)*(s*s*np.kron(G_dd, A.conj().T @ A) + s*np.kron(G_d0, A.conj().T @ B)
                         + s*np.kron(G_d0.T, B.conj().T @ A) + np.kron(G_00, B.conj().T @ B)))
    Me = (L/2)*np.kron(G_00, np.eye(nc))
    nd = (Np + 1)*nc
    K = np.zeros((2*nd, 2*nd), complex); Mm = np.zeros((2*nd, 2*nd), complex)
    K[:nd, :nd] = Ks[0]; K[nd:, nd:] = Ks[1]; Mm[:nd, :nd] = Me; Mm[nd:, nd:] = Me
    if chiF is None:
        chiF = np.eye(n, dtype=complex)
    chi0 = -np.kron(sz, chiF); chiL = np.kron(sz, chiF)
    e0, U0 = np.linalg.eigh(chi0); Q0 = U0[:, e0 < 0]
    eL, UL = np.linalg.eigh(chiL); QL = UL[:, eL < 0]
    left = np.array([(-1.0)**k for k in range(Np + 1)]); right = np.ones(Np + 1)
    Z0 = np.zeros((Q0.shape[1], nd)); ZL = np.zeros((QL.shape[1], nd))
    rows = [np.hstack([np.kron(left[None, :], Q0.conj().T), Z0]),
            np.hstack([ZL, np.kron(right[None, :], QL.conj().T)]),
            np.hstack([np.kron(right[None, :], np.eye(nc)), -np.kron(left[None, :], np.eye(nc))])]
    C = np.vstack(rows)
    Z = null_space(C)
    Kr = Z.conj().T @ K @ Z; Mr = Z.conj().T @ Mm @ Z
    Kr = 0.5*(Kr + Kr.conj().T); Mr = 0.5*(Mr + Mr.conj().T)
    return eigh(Kr, Mr, eigvals_only=True)

def galerkin_interface(D1, D2, L, Np, ts, Bfun=None):
    """returns array over ts of the interface moment (heat if Bfun None, else Bfun(t*mu))"""
    mus = galerkin_spectrum(D1, D2, L, Np)
    mu1 = galerkin_spectrum(D1, D1, L, Np)
    mu2 = galerkin_spectrum(D2, D2, L, Np)
    F = (lambda y: np.exp(-y)) if Bfun is None else Bfun
    return np.array([np.sum(F(t*mus)) - 0.5*np.sum(F(t*mu1)) - 0.5*np.sum(F(t*mu2)) for t in ts])

TS = (0.3, 1.0, 3.0)

if __name__ == "__main__":
    t0 = time.time()
    np.set_printoptions(linewidth=200)
    print(ml.provenance(__file__))
    print("NOTE: box (Galerkin) sums converge in L only for smooth cutoffs; the smooth step has width 0.1/t in E, so its")
    print("      box check needs L >> 2k t/(pi*0.1): L = 60 and 100 are used for the step, L = 8 and 12 for the heat kernel.")
    print()
    print("=== 0. finite-space sanity: P_a, P_b, P_c self-adjoint, gamma_F-odd, J_F-real; invertibility ===")
    for nm, P in (('P_a', ml.P_a), ('P_b', ml.P_b), ('P_c', ml.P_c)):
        herm = np.abs(P - P.conj().T).max(); godd = np.abs(ml.bc.GAMMA_F @ P + P @ ml.bc.GAMMA_F).max()
        jr = np.abs(ml.bc.JF_conj(P) - P).max(); ev = np.linalg.eigvalsh(P)
        print(f"  {nm}: |P-P^+|={herm:.1e} |{{gamma_F,P}}|={godd:.1e} |J P J^-1 - P|={jr:.1e}  eig(P) distinct = {np.unique(np.round(ev, 6))}")
    U = np.linalg.qr(np.random.default_rng(1).normal(size=(8, 8)) + 1j*np.random.default_rng(2).normal(size=(8, 8)))[0]
    PU = ml.P_aU(U)
    print(f"  P_a(U): |{{gamma_F,P}}|={np.abs(ml.bc.GAMMA_F @ PU + PU @ ml.bc.GAMMA_F).max():.1e} |JPJ^-1-P|={np.abs(ml.bc.JF_conj(PU) - PU).max():.1e}")

    print("\n=== C2: per-mode exact interface trace vs independent two-element Galerkin (heat kernel and smooth step) ===")
    print("  columns: t | exact closed form (Bessel) | exact spectral measure | Galerkin (L=8,Np=140) | Galerkin (L=12,Np=200) | max rel dev")
    cases = [(0.7, 1.9), (1.0, 3.0), (0.5, -1.2), (-0.8, 0.8), (0.0, 2.0), (1.3, 1.3), (0.6, 10.0), (-0.6, 10.0), (1.0, 1.0 + 3.0)]
    worst = 0.0; worst_step = 0.0
    for (m1, m2) in cases:
        D1 = np.array([[m1]], complex); D2 = np.array([[m2]], complex)
        g8 = galerkin_interface(D1, D2, 8.0, 140, TS); g12 = galerkin_interface(D1, D2, 12.0, 200, TS)
        s8 = galerkin_interface(D1, D2, 60.0, 190, TS, ml.B_step); s12 = galerkin_interface(D1, D2, 100.0, 310, TS, ml.B_step)
        print(f"  (m1,m2)=({m1:+.2f},{m2:+.2f})")
        for i, t in enumerate(TS):
            ex = ml.h_mode(t, m1, m2); ex2 = ml.W_mode(lambda E: ml.B_heat(t*E), m1, m2)
            dev = max(abs(ex - ex2), abs(ex - g8[i]), abs(ex - g12[i]))/max(abs(ex), 1e-3)
            if abs(ex) > 1e-12:
                worst = max(worst, dev)
            es = ml.W_mode(lambda E: float(ml.B_step(t*E)), m1, m2, t)
            devs = abs(es - s12[i])/max(abs(es), 1e-3)
            if abs(es) > 1e-12:
                worst_step = max(worst_step, devs)
            print(f"     t={t:3.1f} heat: {ex:+.9f} {ex2:+.9f} {g8[i]:+.9f} {g12[i]:+.9f}  rel {dev:.1e} |"
                  f" step: exact {es:+.9f} Gal {s8[i]:+.9f} {s12[i]:+.9f} rel {devs:.1e}")
    print(f"  C2 worst relative deviation (heat kernel = the interface trace I(t), nonzero cases, abs floor 1e-3): {worst:.2e}")
    print(f"  smooth-step moment: worst relative deviation exact vs Galerkin L=100 (abs floor 1e-3): {worst_step:.2e}")
    print(f"  C2 (heat, criterion 1e-4): {'PASS' if worst < 1e-4 else 'FAIL'}; target 1e-6: {'met' if worst < 1e-6 else 'NOT met'}")
    print("  per-mode smooth step, exact spectral measure vs exact complex-s resolvent (contour), independent codes:")
    wd = 0.0
    for (m1, m2) in cases:
        for t in TS:
            a_ = ml.W_mode(lambda E: float(ml.B_step(t*E)), m1, m2, t)
            b_ = np.trace(ml.interface_moments(np.array([[m1]], complex), np.array([[m2]], complex), t, 'step')[0]).real
            wd = max(wd, abs(a_ - b_))
    print(f"     max |difference| over all cases and t: {wd:.1e}")

    print("\n=== C3: no step (M = 0 in O1) -> I = 0 ; L-independence (above: L=8 vs 12 agree) ===")
    for (m1,) in ((0.9,), (-1.4,)):
        D1 = np.array([[m1]], complex)
        print(f"  m={m1}: Galerkin I(t) = {galerkin_interface(D1, D1, 8.0, 140, TS)} ; exact h_mode = {[ml.h_mode(t, m1, m1) for t in TS]}")
    Dm = np.diag([0.4, -1.1, 0.0, 2.0]).astype(complex)
    Iop = ml.interface_moments(Dm, Dm.copy(), 1.0, 'heat')[0]
    print(f"  matrix engine, D2 = D1: |Tr Iop| = {abs(np.trace(Iop)):.1e}, max|Iop| = {np.abs(Iop).max():.1e}")

    print("\n=== M -> infinity per mode: h_mode(t, lam, p M) -> 1/2[erfc(p lam sqrt t) - e^{-t lam^2}] ===")
    for lam in (0.8, -0.8, 1.5):
        for t in TS:
            vals = [ml.h_mode(t, lam, Mv) for Mv in (30.0, 300.0, 3000.0, 30000.0)]
            print(f"  lam={lam:+.1f} t={t}: M=30,300,3e3,3e4: {np.round(vals, 8)}  limit {ml.h_inf_mode(t, lam, +1):+.8f};"
                  f"  M*(I_M - I_inf) at 3e4 = {30000*(vals[-1] - ml.h_inf_mode(t, lam, +1)):+.4f}")
    print("  O1 (m2 = lam + M) vs O2 (m2 = M) at M = 3e4:", [round(ml.h_mode(1.0, 0.8, 0.8 + 3e4) - ml.h_mode(1.0, 0.8, 3e4), 9)])

    print("\n=== C1: chiral bag (chi_F = 1, Gamma-even outside) from the M -> infinity bag engine: 1 - e^{-t lam^2} per active pair ===")
    for lam in (0.7, 1.5):
        D1 = np.array([[0, lam], [lam, 0]], complex)
        for cut in ('heat',):
            vals = [np.trace(ml.interface_moments(D1, None, t, cut, bag_P=np.eye(2, dtype=complex))[0]).real for t in TS]
            print(f"  lam={lam}: bag engine {np.round(vals, 9)}  exact {np.round([1 - np.exp(-t*lam*lam) for t in TS], 9)}  referee r1: lam=0.7 [0.136706 0.387374 0.770075], lam=1.5 [0.490844 0.894601 0.998829]")
        # Gamma-odd outside on the same pair: P = sigma_x (= D1/lam sign structure) -> modes (lam,+),(-lam,-): erfc - e
        v_odd = [np.trace(ml.interface_moments(D1, None, t, 'heat', bag_P=np.array([[0, 1], [1, 0]], complex))[0]).real for t in TS]
        print(f"          Gamma-odd P = sigma_x (aligned): bag engine {np.round(v_odd, 9)}  per-mode formula {np.round([2*ml.h_inf_mode(t, lam, +1) for t in TS], 9)}")

    print("\n=== bag engine vs stage-3 referee mixed-chirality numbers (nu block, Majorana M=1, doublet m; c(t) = db/dm^2 at m=0) ===")
    def nu_block(m, Mj):
        return np.array([[0, m, 0, 0], [m, 0, 0, Mj], [0, 0, 0, m], [0, Mj, m, 0]], complex)
    G = {'1': np.diag([1, 1, 1, 1.0]).astype(complex), 'chi_-': np.diag([1, -1, 1, -1.0]).astype(complex),
         'chi_+': np.diag([1, 1, -1, -1.0]).astype(complex)}
    for nm, chi in G.items():
        for blk, Mj in (('up', 1.0), ('down', 0.0)):
            cs = []
            for t in TS:
                b = lambda m: np.trace(ml.interface_moments(nu_block(m, Mj), None, t, 'heat', bag_P=-chi)[0]).real
                e1, e2 = 0.01, 0.02
                b0, b1, b2 = b(0.0), b(e1), b(e2)
                c = ((b1 - b0)*e2**4 - (b2 - b0)*e1**4)/(e1**2*e2**4 - e2**2*e1**4)
                cs.append(c)
            print(f"  chi_F={nm:6s} {blk:4s}: b0 = {np.round([np.trace(ml.interface_moments(nu_block(0, Mj), None, t, 'heat', bag_P=-chi)[0]).real for t in TS], 5)}  c(t) = {np.round(cs, 4)}")
    print("  referee r1 (fit over m<=0.25): chi_F=1 up [0.4445 0.7358 0.3044] (analytic 2te^-t = 0.4445 0.7358 0.2987), down [0.6 1.9993 5.983] (2t);"
          " chi_- up [-0.1137 -0.8668 -3.2128], down 0; chi_+ up [0.4805 0.9772 0.8948], down [0.6 1.9993 5.983]")

    print("\n=== general-matrix exact engine vs Galerkin: non-commuting D1, D2 (random Hermitian, n = 3) ===")
    rng = np.random.default_rng(7)
    worst_m = 0.0
    for trial in range(3):
        A1 = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)); A2 = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
        D1 = 0.5*(A1 + A1.conj().T)*0.6; D2 = 0.5*(A2 + A2.conj().T)*0.9 + (1.5 if trial == 2 else 0.0)*np.diag([1, -1, 1])
        print(f"  trial {trial}: ||[D1,D2]|| = {np.linalg.norm(D1@D2 - D2@D1):.3f}; eig D1 {np.round(np.linalg.eigvalsh(D1), 3)} eig D2 {np.round(np.linalg.eigvalsh(D2), 3)}")
        for cut, Bf in (('heat', None), ('step', ml.B_step)):
            ga = galerkin_interface(D1, D2, 8.0 if Bf is None else 60.0, 120 if Bf is None else 190, TS, Bf); gb = galerkin_interface(D1, D2, 11.0 if Bf is None else 90.0, 170 if Bf is None else 280, TS, Bf)
            ex = [np.trace(ml.interface_moments(D1, D2, t, cut)[0]).real for t in TS]
            dev = np.max(np.abs(np.array(ex) - gb)/np.maximum(np.abs(gb), 1e-3))
            worst_m = max(worst_m, dev)
            print(f"     {cut}: exact engine {np.round(ex, 8)}  Galerkin (L=8/60) {np.round(ga, 8)}  (L=11/90) {np.round(gb, 8)}  rel dev {dev:.1e}")
    print(f"  worst relative deviation, exact matrix engine vs Galerkin: {worst_m:.2e}")

    print("\n=== weighted trace Tr[Q I] (Q = random Hermitian finite weight): exact engine vs Galerkin eigenvector weights ===")
    # Galerkin weighted trace: sum_n <v_n| 1 (x) Q |v_n>_M B(t mu_n) with M-orthonormal eigenvectors
    def galerkin_weighted(D1, D2, L, Np, t, Qw):
        n = D1.shape[0]; nc = 2*n
        out = []
        for (DL, DR) in ((D1, D2), (D1, D1), (D2, D2)):
            # rebuild reduced problem with eigenvectors
            if Np not in _TAB:
                _TAB[Np] = leg_tables(Np, Np + 6)
            V, Vd, w = _TAB[Np]
            G_dd = Vd.T @ (w[:, None]*Vd); G_d0 = Vd.T @ (w[:, None]*V); G_00 = V.T @ (w[:, None]*V)
            A = np.kron(-1j*sx, np.eye(n)); s = 2.0/L
            Ks = []
            for De in (DL, DR):
                B = np.kron(sy, De)
                Ks.append((L/2)*(s*s*np.kron(G_dd, A.conj().T @ A) + s*np.kron(G_d0, A.conj().T @ B)
                                 + s*np.kron(G_d0.T, B.conj().T @ A) + np.kron(G_00, B.conj().T @ B)))
            Me = (L/2)*np.kron(G_00, np.eye(nc)); nd = (Np + 1)*nc
            K = np.zeros((2*nd, 2*nd), complex); Mm = np.zeros((2*nd, 2*nd), complex)
            K[:nd, :nd] = Ks[0]; K[nd:, nd:] = Ks[1]; Mm[:nd, :nd] = Me; Mm[nd:, nd:] = Me
            Qm = (L/2)*np.kron(G_00, np.kron(np.eye(2), Qw)); QQ = np.zeros_like(K); QQ[:nd, :nd] = Qm; QQ[nd:, nd:] = Qm
            chi0 = -np.kron(sz, np.eye(n)); chiL = np.kron(sz, np.eye(n))
            e0, U0 = np.linalg.eigh(chi0); Q0 = U0[:, e0 < 0]; eL, UL = np.linalg.eigh(chiL); QL = UL[:, eL < 0]
            left = np.array([(-1.0)**k for k in range(Np + 1)]); right = np.ones(Np + 1)
            C = np.vstack([np.hstack([np.kron(left[None, :], Q0.conj().T), np.zeros((Q0.shape[1], nd))]),
                           np.hstack([np.zeros((QL.shape[1], nd)), np.kron(right[None, :], QL.conj().T)]),
                           np.hstack([np.kron(right[None, :], np.eye(nc)), -np.kron(left[None, :], np.eye(nc))])])
            Z = null_space(C)
            Kr = Z.conj().T @ K @ Z; Mr = Z.conj().T @ Mm @ Z; Qr = Z.conj().T @ QQ @ Z
            Kr = 0.5*(Kr + Kr.conj().T); Mr = 0.5*(Mr + Mr.conj().T)
            mu, Ev = eigh(Kr, Mr)
            wts = np.real(np.einsum('in,ij,jn->n', Ev.conj(), Qr, Ev))
            out.append(np.sum(wts*np.exp(-t*mu)))
        return out[0] - 0.5*out[1] - 0.5*out[2]
    A1 = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)); A2 = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
    D1 = 0.5*(A1 + A1.conj().T)*0.6; D2 = 0.5*(A2 + A2.conj().T)*0.9
    Aq = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3)); Qw = 0.5*(Aq + Aq.conj().T)
    for t in TS:
        Iop = ml.interface_moments(D1, D2, t, 'heat')[0]
        ex = np.trace(Qw @ Iop).real
        g1 = galerkin_weighted(D1, D2, 8.0, 110, t, Qw); g2 = galerkin_weighted(D1, D2, 11.0, 160, t, Qw)
        print(f"  t={t}: exact Tr[Q I] = {ex:+.9f}   Galerkin {g1:+.9f} {g2:+.9f}   rel {abs(ex - g2)/max(abs(g2), 1e-3):.1e}")
    print(f"\ntotal time {time.time() - t0:.1f} s")
