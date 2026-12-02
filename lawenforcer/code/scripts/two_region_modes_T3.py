"""Two-region (tag modes): T3, the wall-localised tangential gauge kinetic coefficient.

Tangential factorisation (report sec. 4).  For a generator T that commutes with D_F(x) on both sides,
D^2 = D_3(T)^2 + D_1^2 with commuting pieces, so per unit area
    Tr f(D^2/Lambda^2) |_{F^2, wall} = (1/3) (4 pi)^{-3/2} Lambda^{-1} F^A_ab F^B_ab  C_AB,
    C_AB = Tr_{H_F}[ pi(T_A) pi(T_B) Iop_G ],   Iop_G = int rho_op(E) G_f(E/Lambda^2) dE,   G_f = B_f'' >= 0,
where (1/3) q^2 F^2 is the 3D 2-spinor a_2 coefficient (tr(E^2/2 + Omega^2/12)) and rho_op is the operator-valued
interface spectral measure of the 1D problem (heat kernel: Iop_G = I_op(t), the interface heat trace with the finite
weight inserted).  Positive C = healthy (same sign as the bulk Yang-Mills term of the spectral action).
For generators broken by D_in or D_out the same expression is the protocol's prescription (Casimir weighting on the
finite modes; it neglects the [T, D_F] mass-mixing vertex) -- label [I] for those entries.
Commuting cases (P_a, real H): Iop = sum_k I(h_k, h_k + M) (P_{v_k} (+) P_{v_k^*}) exactly (checked below).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time, warnings
import numpy as np
from math import pi
import two_region_modes_lib as ml

warnings.filterwarnings('ignore')
TS = (0.3, 1.0, 3.0)
NORM = 2.0
R = ml.R_IDX32
e8 = np.eye(8)
GENS = ml.ps_generators()

def embed_R(op16):
    out = np.zeros((32, 32), complex); out[np.ix_(R, R)] = op16; return out

def Iop_G(H, P, M, var, t, cut, restrict_R=False):
    D1 = ml.D_in_of(H)
    if np.isinf(M):
        if restrict_R:
            return embed_R(ml.interface_moments(D1[np.ix_(R, R)], None, t, cut, bag_P=P[np.ix_(R, R)])[1])
        return ml.interface_moments(D1, None, t, cut, bag_P=P)[1]
    D2 = D1 + M*P if var == 'O1' else M*P
    return ml.interface_moments(D1, D2, t, cut)[1]

def Iop_G_modes(H, M, var, t, cut):
    """commuting P_a, real H: exact per-mode operator (G-moment)."""
    Gf = ml.CUTOFFS[cut][1]
    h, V = np.linalg.eigh(H.real)
    op = np.zeros((32, 32), complex)
    for k in range(8):
        hk = float(np.round(h[k], 13))
        if np.isinf(M):
            Ik = ml.W_inf_mode(lambda E: float(Gf(t*E)), hk, +1, t) if hk != 0 else 0.0
        else:
            Ik = ml.W_mode(lambda E: float(Gf(t*E)), hk, hk + M if var == 'O1' else M, t)
        v = V[:, k]
        pv = np.zeros(32, complex); pv[R[:8]] = v
        av = np.zeros(32, complex); av[R[8:]] = v.conj()
        op += Ik*(np.outer(pv, pv.conj()) + np.outer(av, av.conj()))
    return op

def kinetic(Iop, D_in):
    """C restricted to the unbroken (stabiliser of D_in) and broken subspaces; eigenvalues; named diagonals."""
    unb, brk, _ = ml.adapted_basis(D_in, GENS)
    def C_of(basis):
        n = len(basis)
        C = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                C[i, j] = C[j, i] = np.trace(0.5*(basis[i] @ basis[j] + basis[j] @ basis[i]) @ Iop).real
        return C
    Cu = C_of(unb); Cb = C_of(brk)
    return np.linalg.eigvalsh(Cu) if len(unb) else np.array([]), np.linalg.eigvalsh(Cb) if len(brk) else np.array([]), len(unb), len(brk)

def named(Iop):
    idx = {nm: T for nm, T in GENS}
    Y = idx['su2R_D1'] + np.sqrt(2.0/3.0)*idx['su4_D3']          # T3R + (B-L)/2 up to normalisation convention
    names = {'gluon su4_S01': idx['su4_S01'], 'W_L su2L_S01': idx['su2L_S01'], 'Y (T3R + sqrt(2/3) D3)': Y,
             'leptoquark su4_S03': idx['su4_S03'], 'W_R su2R_S01': idx['su2R_S01'], 'T3R su2R_D1': idx['su2R_D1'],
             'B-L su4_D3': idx['su4_D3']}
    return {k: np.trace(T @ T @ Iop).real for k, T in names.items()}

if __name__ == "__main__":
    t0 = time.time()
    print(ml.provenance(__file__))
    np.set_printoptions(linewidth=220, suppress=True, precision=5)
    nu = ml.normalise(np.outer(e8[6], e8[6]).astype(complex), NORM)
    print("PS generators: %d; SM vacuum nu_R nu_R (N = 2): unbroken / broken dimensions below\n" % len(GENS))
    D = ml.D_in_of(nu)
    unb, brk, ev = ml.adapted_basis(D, GENS)
    print(f"  stabiliser of D_in(nu_R): {len(unb)} unbroken, {len(brk)} broken (expect 12, 9)")
    # check the Y combination is unbroken
    idx = {nm: T for nm, T in GENS}
    Y = idx['su2R_D1'] + np.sqrt(2.0/3.0)*idx['su4_D3']
    print(f"  |[Y, D_in]| = {np.abs(Y @ D - D @ Y).max():.1e} (Y unbroken),  |[B-L, D_in]| = {np.abs(idx['su4_D3'] @ D - D @ idx['su4_D3']).max():.2f}")

    print("\n=== 1. commuting check: matrix-engine Iop_G vs per-mode operator (P_a, real H) ===")
    Hc = ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(0.5), np.sin(0.5))), NORM)
    for (M, var, cut) in ((10.0, 'O1', 'heat'), (3.0, 'O2', 'step'), (np.inf, '-', 'heat'), (np.inf, '-', 'step')):
        A = Iop_G(Hc, ml.P_a, M, var, 1.0, cut, restrict_R=True); B = Iop_G_modes(Hc, M, var, 1.0, cut)
        print(f"  M={M} {var} {cut}: max|Iop_engine - Iop_modes| = {np.abs(A - B).max():.1e}  (max|Iop| = {np.abs(B).max():.3f})")

    print("\n=== 2. T3 at the SM vacuum and at the commuting-sector W minimiser, per P (eigenvalues of C on unbroken / broken) ===")
    cases = [('nu_R nu_R aligned (+)', nu), ('nu_R nu_R anti-aligned (-)', -nu),
             ('max spread +1_8 (P_a minimiser in the real sector)', ml.normalise(np.eye(8).astype(complex), NORM))]
    for nmP, P, rR in (('P_a', ml.P_a, True), ('P_b', ml.P_b, False), ('P_c', ml.P_c, False)):
        for nmH, H in cases:
            Din = ml.D_in_of(H)
            for cut in ('heat', 'step'):
                for M, var in ((3.0, 'O1'), (10.0, 'O1'), (30.0, 'O1'), (10.0, 'O2'), (np.inf, '-')):
                    row = []
                    for t in TS:
                        Iop = Iop_G(H, P, M, var, t, cut, restrict_R=rR)
                        eu, eb, nu_, nb_ = kinetic(Iop, Din)
                        row.append(f"t={t}: unb[{eu.min() if len(eu) else np.nan:+.4f},{eu.max() if len(eu) else np.nan:+.4f}] brk[{eb.min() if len(eb) else np.nan:+.4f},{eb.max() if len(eb) else np.nan:+.4f}]")
                    print(f"  {nmP} | {nmH:48s} | {cut:4s} M={M:5} {var:2s} | " + "  ".join(row))
            print(f"      (unbroken/broken dims for this D_in: {nu_}/{nb_})")

    print("\n=== 3. named generators at the SM vacuum, Tr[pi(T)^2 Iop_G] (heat, t = 1) ===")
    for nmP, P, rR in (('P_a', ml.P_a, True), ('P_b', ml.P_b, False), ('P_c', ml.P_c, False)):
        for sign in (+1, -1):
            for M, var in ((10.0, 'O1'), (30.0, 'O1'), (np.inf, '-')):
                d = named(Iop_G(sign*nu, P, M, var, 1.0, 'heat', restrict_R=rR))
                print(f"  {nmP} {'+' if sign > 0 else '-'}nu_R M={M:5}: " + "  ".join(f"{k}: {v:+.5f}" for k, v in d.items()))

    print("\n=== 4. analytic check (P_a, aligned SM vacuum, M = inf, heat): broken leptoquark C = (1/2) I_nu, I_nu = 1/2[erfc(h sqrt t) - e^{-t h^2}] ===")
    h = 1.0
    for t in TS:
        Iv = ml.h_inf_mode(t, h, +1)
        d = named(Iop_G(nu, ml.P_a, np.inf, '-', t, 'heat', restrict_R=True))
        print(f"  t={t}: engine leptoquark {d['leptoquark su4_S03']:+.6f}  analytic 2*(1/4)*I_nu = {0.5*Iv:+.6f}")
    print(f"\ntotal time {time.time() - t0:.1f} s")
