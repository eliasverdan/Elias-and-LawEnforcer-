"""Two-region (tag modes): T3 split by the status of the factorisation.

For a PS generator T the tangential factorisation D^2 = D_3(T)^2 + D_1^2 is EXACT iff [pi(T), D_in] = 0 AND
[pi(T), D_out] = 0 (i.e. [pi(T), P] = 0 as well).  For generators broken only by the outside, or by the inside vacuum,
Tr[pi(T)^2 Iop_G] is the protocol's prescription (Casimir weighting; it drops the [T, D_F] mass-mixing vertex).
Here: the three subspaces of the PS algebra at the SM vacuum nu_R nu_R (both phases) for each P,
    E  = stab(D_in) cap stab(P)     (exact),
    Uo = stab(D_in) minus E          (unbroken inside, broken by the outside; prescription),
    B  = complement of stab(D_in)    (broken by the inside vacuum; prescription),
and the eigenvalue range of C_AB = Tr[pi(T_A) pi(T_B) Iop_G] on each.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time, warnings
import numpy as np
import two_region_modes_lib as ml
from two_region_modes_T3 import Iop_G, GENS, NORM, TS

warnings.filterwarnings('ignore')
e8 = np.eye(8)

def comm_space(Ts, Ops):
    """orthonormal coefficient vectors c with [sum c_A T_A, Op] = 0 for all Op."""
    n = len(Ts)
    rows = []
    for Op in Ops:
        rows.append(np.array([(T @ Op - Op @ T).ravel() for T in Ts]).T)
    Cm = np.vstack(rows)
    G = (Cm.conj().T @ Cm); G = 0.5*(G + G.conj().T).real
    ev, U = np.linalg.eigh(G)
    tol = 1e-10*max(1.0, ev.max())
    return U[:, ev < tol], U[:, ev >= tol]

def split_spaces(D_in, P):
    Ts = np.array([g[1] for g in GENS])
    S_in, B_in = comm_space(Ts, [D_in])                    # stab(D_in), complement
    # exact = stab(D_in) cap stab(P): solve inside stab(D_in)
    Tin = np.tensordot(S_in.T, Ts, axes=(1, 0))
    E_c, Uo_c = comm_space(Tin, [P])
    E = S_in @ E_c; Uo = S_in @ Uo_c
    return Ts, E, Uo, B_in

def C_eigs(Ts, coeffs, Iop):
    if coeffs.shape[1] == 0:
        return np.array([])
    basis = np.tensordot(coeffs.T, Ts, axes=(1, 0))
    n = len(basis); C = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            C[i, j] = C[j, i] = np.trace(0.5*(basis[i] @ basis[j] + basis[j] @ basis[i]) @ Iop).real
    return np.linalg.eigvalsh(C)

if __name__ == "__main__":
    t0 = time.time()
    print(ml.provenance(__file__))
    nu = ml.normalise(np.outer(e8[6], e8[6]).astype(complex), NORM)
    fmt = lambda e: f"[{e.min():+.4f},{e.max():+.4f}]" if len(e) else "[ none ]"
    for nmP, P, rR in (('P_a', ml.P_a, True), ('P_b', ml.P_b, False), ('P_c', ml.P_c, False)):
        for sign in (+1, -1):
            H = sign*nu; Din = ml.D_in_of(H)
            Ts, E, Uo, B = split_spaces(Din, P)
            print(f"\n{nmP} {'+' if sign > 0 else '-'}nu_R: dims exact E = {E.shape[1]}, unbroken-inside-but-broken-outside Uo = {Uo.shape[1]}, broken-inside B = {B.shape[1]}")
            for cut in ('heat', 'step'):
                for M, var in ((10.0, 'O1'), (30.0, 'O1'), (10.0, 'O2'), (np.inf, '-')):
                    row = []
                    for t in TS:
                        Iop = Iop_G(H, P, M, var, t, cut, restrict_R=rR)
                        row.append(f"t={t}: E{fmt(C_eigs(Ts, E, Iop))} Uo{fmt(C_eigs(Ts, Uo, Iop))} B{fmt(C_eigs(Ts, B, Iop))}")
                    print(f"  {cut:4s} M={M:5} {var:2s} | " + "  ".join(row))
    print(f"\ntotal time {time.time() - t0:.1f} s")
