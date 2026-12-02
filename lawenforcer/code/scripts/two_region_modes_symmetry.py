"""Two-region (tag modes): the exact symmetry of every physical outside P in the protocol list.

Claim [P]: let U in U(8) act on H_F as  script-U = (U on the L slots) (+) (U on the R slots) on particles and the
complex conjugate on antiparticles (L_{i a} <-> R_{i a} identified through the bidoublet unit).  It commutes with J_F and
gamma_F, maps D_E(0, H) to D_E(0, U H U^T), and is x-independent, so W(H) = W(U H U^T) whenever script-U P script-U^dag = P:
    P_b = D_E(1_2, 0):          all U in U(8)            (needs U_L = U_R only)
    P_a = D_E(0, 1_8), P_c:      U in O(8)                (needs U U^T = 1 in addition)
    P_a(U0) = D_E(0, U0 U0^T):   U in U0 O(8) U0^dag
These groups do not preserve the Segre (product) variety of C^4 (x) C^2 (its stabiliser in U(8) is U(4) x U(2)); O(8) is
transitive on real unit vectors, U(8) on all unit vectors.  Hence product and entangled rank-one lines of equal norm tie
exactly (for P_a, P_c: all real lines; for P_b: all lines), at every M, in O1 and O2, for every cutoff.
This script checks the claim numerically with the exact engine (finite M and the M = infinity bag).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import time, warnings
import numpy as np
import two_region_modes_lib as ml

warnings.filterwarnings('ignore')
NORM = 2.0
R = ml.R_IDX32
e8 = np.eye(8)

def W(H, P, M, var, t, cut):
    D1 = ml.D_in_of(H)
    if np.isinf(M):
        if np.min(np.abs(np.linalg.eigvalsh(P))) < 1e-9:      # P_a: restrict to the R sector
            return np.trace(ml.interface_moments(D1[np.ix_(R, R)], None, t, cut, bag_P=P[np.ix_(R, R)])[0]).real
        return np.trace(ml.interface_moments(D1, None, t, cut, bag_P=P)[0]).real
    D2 = D1 + M*P if var == 'O1' else M*P
    return np.trace(ml.interface_moments(D1, D2, t, cut)[0]).real

def calU(U):
    """script-U on H_F: particle 16 = colour(4) x weak(L1 L2 R1 R2); the 8-index 2i+a labels (colour i, weak a) on L and R."""
    Lidx = [4*i + a for i in range(4) for a in range(2)]
    Ridx = [4*i + 2 + a for i in range(4) for a in range(2)]
    Up = np.zeros((16, 16), complex)
    Up[np.ix_(Lidx, Lidx)] = U; Up[np.ix_(Ridx, Ridx)] = U
    return np.block([[Up, np.zeros((16, 16))], [np.zeros((16, 16)), Up.conj()]])

if __name__ == "__main__":
    t0 = time.time()
    print(ml.provenance(__file__))
    rng = np.random.default_rng(314)
    O = np.linalg.qr(rng.normal(size=(8, 8)))[0]
    U = np.linalg.qr(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))[0]
    print("=== 1. algebra: script-U commutes with J_F and gamma_F, maps D_E(0,H) -> D_E(0, U H U^T), and fixes P ===")
    A = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H = ml.normalise(A + A.T, NORM)
    for nm, V in (('O in O(8)', O), ('U in U(8)', U)):
        cU = calU(V)
        print(f"  {nm}: |cU J - J cU| = {np.abs(ml.bc.JF_conj(cU) - cU).max():.1e}  |[cU, gamma_F]| = {np.abs(cU @ ml.bc.GAMMA_F - ml.bc.GAMMA_F @ cU).max():.1e}"
              f"  |cU D_E(0,H) cU^+ - D_E(0, V H V^T)| = {np.abs(cU @ ml.D_in_of(H) @ cU.conj().T - ml.D_in_of(V @ H @ V.T)).max():.1e}")
        for nP, P in (('P_a', ml.P_a), ('P_b', ml.P_b), ('P_c', ml.P_c)):
            print(f"      |cU {nP} cU^+ - {nP}| = {np.abs(cU @ P @ cU.conj().T - P).max():.1e}")
    print("  (P_b is fixed by all of U(8); P_a and P_c only by O(8))")

    print("\n=== 2. exact engine: W(V H V^T) - W(H) for random complex H, finite M (O1, O2) and M = inf, heat and step ===")
    for nP, P, V, nV in (('P_a', ml.P_a, O, 'O'), ('P_c', ml.P_c, O, 'O'), ('P_b', ml.P_b, U, 'U'), ('P_a', ml.P_a, U, 'U (not a symmetry)'),
                         ('P_c', ml.P_c, U, 'U (not a symmetry)')):
        row = []
        for (M, var) in ((10.0, 'O1'), (30.0, 'O2'), (np.inf, '-')):
            for cut in ('heat', 'step'):
                d = W(V @ H @ V.T, P, M, var, 1.0, cut) - W(H, P, M, var, 1.0, cut)
                row.append(f"M={M} {var} {cut}: {d:+.1e}")
        print(f"  {nP}, {nV}: " + "  ".join(row))

    print("\n=== 3. the SM product line vs entangled lines of equal norm (t = 1, M = 10 O1 and M = inf) ===")
    lines = {'nu_R (product, real)': e8[6], 'real entangled (nu_R + d_R^0)/sqrt2': (e8[6] + e8[1])/np.sqrt(2),
             'real entangled, 4 terms': (e8[6] + e8[1] + e8[2] - e8[5])/2.0,
             'complex product i*nu_R': 1j*e8[6], 'complex entangled (nu_R + i d_R^0)/sqrt2': (e8[6] + 1j*e8[1])/np.sqrt(2)}
    for nP, P in (('P_a', ml.P_a), ('P_b', ml.P_b), ('P_c', ml.P_c)):
        for (M, var) in ((10.0, 'O1'), (np.inf, '-')):
            for cut in ('heat', 'step'):
                vals = [W(ml.normalise(np.outer(w, w).astype(complex), NORM), P, M, var, 1.0, cut) for w in lines.values()]
                print(f"  {nP} M={M:5} {cut:4s}: " + "  ".join(f"{v:+.10f}" for v in vals))
    print("  columns: " + " | ".join(lines.keys()))
    print(f"\ntotal time {time.time() - t0:.1f} s")
