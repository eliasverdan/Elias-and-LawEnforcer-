"""xcheck physics part 2:  D. T3 -- wall-localised tangential gauge kinetic matrix Q_AB for the 21 PS generators;
E. magnitude of the interface term against the bulk potential (Vol/Area needed).

T3 prescription (protocol sec. 2, tangential factorisation):  the wall F^2 term per unit area is
    (1/3) F^A_ab F^B_ab (4 pi)^-3/2 t^(1/2) Q_AB,   Q_AB = interface part of Tr[ (1/2){T_A, T_B} Psi_f(t D^2) ],
with Psi_f = Phi_f'' (heat kernel: Psi = e^-y) and (1/3) F^2 = the positive 3D 2-spinor a_2 coefficient
((1/12) tr Omega^2 + (1/2) tr E^2 = -F^2/6 + F^2/2).  Healthy (no wall ghost) iff Q >= 0.
Unbroken generators: commute with D_in and D_out (exact factorisation); broken: the orthogonal complement.
Run:  python two_region_xcheck_phys2.py [D|E]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import pi
from two_region_xcheck_blocks import *

class FastInterface(Interface):
    """same formulas as Interface.T, weight contraction vectorised."""
    def __init__(self, Din, Dout, weights):
        super().__init__(Din, Dout, weights)
        self.Om_m = np.array(self.Om_m); self.Om_p = np.array(self.Om_p)
    def T(self, z):
        km = np.sqrt(self.wm - z + 0j); kp = np.sqrt(self.wp - z + 0j)
        Km = (self.Um * km) @ dag(self.Um); Kp = (self.Up * kp) @ dag(self.Up)
        inv2m = (self.Um * (0.5/km)) @ dag(self.Um); inv2p = (self.Up * (0.5/kp)) @ dag(self.Up)
        Sm = 1.0/(km[:, None] + km[None, :]); Sp = 1.0/(kp[:, None] + kp[None, :])
        Gm_t = 0; Gp_t = 0
        for s in (+1, -1):
            Winv = np.linalg.inv(Kp + Km + s*self.Delta)
            Gm_t = Gm_t + (dag(self.Um) @ (Winv - inv2m) @ self.Um).T * Sm
            Gp_t = Gp_t + (dag(self.Up) @ (Winv - inv2p) @ self.Up).T * Sp
        return np.einsum('qij,ij->q', self.Om_m, Gm_t) + np.einsum('qij,ij->q', self.Om_p, Gp_t)

class FastInterfaceInf(InterfaceInf):
    def __init__(self, Din, P, weights):
        super().__init__(Din, P, weights)
        self.Om = np.array(self.Om)
    def T(self, z):
        k = np.sqrt(self.w - z + 0j)
        K = (self.V * k) @ dag(self.V)
        inv2 = (self.V * (0.5/k)) @ dag(self.V)
        S = 1.0/(k[:, None] + k[None, :])
        R = -2*inv2
        for s in (+1, -1):
            ii = self.idx[s]
            if len(ii) == 0:
                continue
            Rs = np.zeros_like(K); Rs[np.ix_(ii, ii)] = np.linalg.inv((K + s*self.D)[np.ix_(ii, ii)])
            R = R + Rs
        G = (dag(self.V) @ R @ self.V).T * S
        return np.einsum('qij,ij->q', self.Om, G)

GENS = ps_generators()
NG = len(GENS)
PAIRS = [(a, b) for a in range(NG) for b in range(a, NG)]
WEIGHTS = [np.eye(32, dtype=complex)] + [0.5*(GENS[a][1] @ GENS[b][1] + GENS[b][1] @ GENS[a][1]) for a, b in PAIRS]

def Qmatrix(Din, P, var, M, t, cutoff):
    if np.isinf(M):
        obj = FastInterfaceInf(Din, P, WEIGHTS); Ds = [Din, P]
    else:
        Dout = Din + M*P if var == 'O1' else M*P
        obj = FastInterface(Din, Dout, WEIGHTS); Ds = [Din, Dout]
    if cutoff == 'heat':
        v = heat_parabola(obj, t)[0]
    else:
        v = strip_contour(obj, t, psi_smooth, h=0.15, panel=0.05)[0]
    I = v[0]; Q = np.zeros((NG, NG))
    for q, (a, b) in enumerate(PAIRS):
        Q[a, b] = Q[b, a] = v[q + 1]
    return I, Q, Ds

def analyse(Q, Ds):
    N = unbroken_basis(GENS, Ds)
    k = N.shape[1]
    if k < NG:
        u, s, vh = np.linalg.svd(N.conj().T)
        B = vh[k:].conj().T if k > 0 else np.eye(NG)
    else:
        B = np.zeros((NG, 0))
    eall = np.linalg.eigvalsh(Q)
    eu = np.linalg.eigvalsh((N.conj().T @ Q @ N).real) if k > 0 else np.array([np.nan])
    eb = np.linalg.eigvalsh((B.conj().T @ Q @ B).real) if B.shape[1] > 0 else np.array([np.nan])
    d = np.diag(Q); jd = int(np.argmin(d))
    return k, eall, eu, eb, d, jd

NAMED = {'B-L (su4_D3)': 'su4_D3', 'T3R': 'R3', 'T3L': 'L3', 'leptoquark su4_S03': 'su4_S03', 'colour su4_S01': 'su4_S01', 'R1 (W_R)': 'R1'}

def sec_D():
    print("=" * 130)
    print("D. T3: wall gauge kinetic matrix Q (21 PS generators).  k_unb = dim of generators commuting with D_in and D_out")
    s8 = 1/np.sqrt(8)
    configs = [("rank one nu_R, phase 0", np.outer(e8(6), e8(6))),
               ("rank one nu_R, phase pi/2", 1j*np.outer(e8(6), e8(6))),
               ("rank one nu_R, phase pi", -np.outer(e8(6), e8(6))),
               ("cone delta=0.25", composite(cone_delta(0.25))),
               ("linear spread 1_8/sqrt8", np.eye(8)*s8)]
    names = [g[0] for g in GENS]
    Din0 = DE(np.zeros((2, 2)), np.outer(e8(6), e8(6)))
    Nsm = unbroken_basis(GENS, [Din0])
    print(f"  sanity: generators commuting with D_in(nu_R) = {Nsm.shape[1]} (expect 12 = SU(3) x SU(2)_L x U(1)_Y)")
    runs = []
    for cn, H in configs:
        Din = DE(np.zeros((2, 2)), H)
        for Pn in ('P_a', 'P_b', 'P_c'):
            if 'phase' in cn and 'phase 0' not in cn and Pn != 'P_a':
                continue
            for var, M in (('O1', 10.0), ('O2', 10.0), ('O1', 30.0), ('O2', 30.0), ('--', np.inf)):
                for t in TS if True else ():
                    runs.append((cn, Din, Pn, var, M, t, 'heat'))
                if M in (10.0, np.inf):
                    runs.append((cn, Din, Pn, var, M, 1.0, 'smoothF2'))
    for cn, Din, Pn, var, M, t, cut in runs:
        I, Q, Ds = Qmatrix(Din, P32[Pn], var, M, t, cut)
        k, eall, eu, eb, d, jd = analyse(Q, Ds)
        nm = {kk: d[names.index(v)] for kk, v in NAMED.items()}
        verdict = "Q >= 0" if eall.min() > -1e-10 else "NEGATIVE"
        print(f"  {cn:26s} {Pn} {var} M={M:>5} t={t} {cut:8s}: I={I: .6f} k_unb={k:2d} min eig Q: all {eall.min(): .5f}"
              f" unbroken {eu.min(): .5f} broken {eb.min(): .5f} | min diag {d[jd]: .5f} ({names[jd]}) | "
              + " ".join(f"{kk}={vv: .4f}" for kk, vv in nm.items()) + f"  -> {verdict}")

def sec_E():
    print("=" * 130)
    print("E. magnitude: bulk potential per 4-volume V = (4 pi t)^-2 * 4 * sum_j e^{-t lambda_j^2} (heat) vs interface W per area")
    s8 = 1/np.sqrt(8)
    H1 = np.outer(e8(6), e8(6)); Hs = np.eye(8)*s8; Hc = composite(cone_delta(0.25))
    for t in TS:
        def Vb(H):
            ev = np.linalg.eigvalsh(DE(np.zeros((2, 2)), H)); return (4*pi*t)**-2*4*np.sum(np.exp(-t*ev**2))
        dV_lin = Vb(Hs) - Vb(H1); dV_cone = Vb(Hc) - Vb(H1)
        print(f"  t={t}: bulk V(spread 1/sqrt8) - V(rank one) = {dV_lin: .5e};  V(cone delta .25) - V(rank one) = {dV_cone: .5e}  (units Lambda^4)")
        for Pn in ('P_a', 'P_b', 'P_c'):
            for var, M in (('O1', 10.0), ('O2', 10.0), ('--', np.inf)):
                dW_lin = W_area(interface_value(DE(np.zeros((2, 2)), Hs), P32[Pn], var, M, t) - interface_value(DE(np.zeros((2, 2)), H1), P32[Pn], var, M, t), t)
                dW_cone = W_area(interface_value(DE(np.zeros((2, 2)), Hc), P32[Pn], var, M, t) - interface_value(DE(np.zeros((2, 2)), H1), P32[Pn], var, M, t), t)
                print(f"     {Pn} {var} M={M}: dW_linear = {dW_lin: .4e} (ratio |dW/dV| = {abs(dW_lin/dV_lin):.3f} /Lambda);"
                      f"  dW_cone = {dW_cone: .4e} (ratio {abs(dW_cone/dV_cone):.3f} /Lambda);"
                      f"  wall and bulk agree in sign (linear): {np.sign(dW_lin) == np.sign(dV_lin)}")

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "DE"
    np.set_printoptions(linewidth=170)
    if "D" in which:
        sec_D()
    if "E" in which:
        sec_E()
