"""Two-region boundary calculation -- xcheck engine numbers for control C4 (engine-vs-engine comparison).

All inputs are exact and deterministic (no random numbers):
  D = -i sigma_x d_x (x) 1_32 + sigma_y (x) D_F(x);  D_in = DE(0, H_in);  O1: D_out = D_in + M P;  O2: D_out = M P.
  P_a = DE(0, 1_8), P_b = DE(1_2, 0), P_c = P_a + P_b;  cone point cone_X(x, y): X[3,0] = x, X[0,1] = y, H = composite(X);
  fixed norm tr(H H^dag) = 1  (Tr D_in^2 = 2);  cone_delta(d): x^2 + y^2 = 1, x^2 y^2 = d;  e_k = unit vector of C^8.
Reported: I(t) = 1D interface trace over all 64 components (2 x 32), full line (the L -> infinity limit of
  Tr e^{-tD_step^2} - 1/2 Tr e^{-tD_in^2} - 1/2 Tr e^{-tD_out^2}),  and W = (4 pi t)^{-3/2} * 2 * I (per unit area).
  heat kernel f = e^{-x};  smooth step f = 1/(1 + e^{(x-1)/0.1}) (I_f = interface part of sum Phi_f(t E_n)).
Run:  python two_region_xcheck_c4.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from scipy.linalg import expm
from two_region_xcheck_engine import *

def configs():
    s2 = 1/np.sqrt(2)
    A = np.array([[np.sin(1.0 + j + k) for k in range(8)] for j in range(8)])
    Udet = expm(1j*A)
    L = []
    L.append(("(a) cone rank one x=1,y=0 | P_a | O1", composite(cone_X(1, 0)), P_A, "O1"))
    L.append(("(b) cone max spread x=y=1/sqrt2 | P_a | O1", composite(cone_X(s2, s2)), P_A, "O1"))
    w = (e8(6) + e8(1))*s2
    L.append(("(c) linear entangled w=(e6+e1)/sqrt2 | P_b | O2", np.outer(w, w), P_B, "O2"))
    wc = (e8(6) + 1j*e8(1))*s2
    L.append(("(c') linear entangled w=(e6+i e1)/sqrt2 | P_b | O2", np.outer(wc, wc), P_B, "O2"))
    L.append(("(c'') linear product nu_R nu_R = e6 e6^T | P_b | O2", np.outer(e8(6), e8(6)), P_B, "O2"))
    for d in (0.0, 0.1, 0.2, 0.25):
        L.append((f"(d) cone delta={d} | P_b | O1", composite(cone_delta(d)), P_B, "O1"))
    L.append(("(e) cone x=1/sqrt2, y=e^{i pi/4}/sqrt2 | P_a | O1", composite(cone_X(s2, np.exp(1j*np.pi/4)*s2)), P_A, "O1"))
    L.append(("(f) nu_R nu_R | P_a(U), U = expm(i A), A_jk = sin(1+j+k) | O1", np.outer(e8(6), e8(6)), P_A_of(Udet), "O1"))
    L.append(("(g) linear max spread 1_8/sqrt8 | P_c | O2", np.eye(8)/np.sqrt(8), P_C, "O2"))
    return L

def channel_exact(Din, Dout, t):
    """commuting case only: joint eigenchannels -> sum of exact scalar-step traces."""
    Z = Din + np.pi*Dout
    e, U = np.linalg.eigh(Z)
    a = np.real(np.diag(dag(U) @ Din @ U)); b = np.real(np.diag(dag(U) @ Dout @ U))
    off = max(np.abs(dag(U) @ Din @ U - np.diag(a)).max(), np.abs(dag(U) @ Dout @ U - np.diag(b)).max())
    tot = 0.0
    for m1, m2 in zip(a, b):
        m1 = 0.0 if abs(m1) < 1e-12 else m1; m2 = 0.0 if abs(m2) < 1e-12 else m2
        if abs(m1 - m2) < 1e-14:
            continue
        tot += scalar_exact_heat(m1, m2, t)
    return tot, off

if __name__ == "__main__":
    np.set_printoptions(linewidth=170, precision=6, suppress=True)
    M = 10.0; t = 1.0
    print(f"C4 xcheck numbers: M = {M}, t = {t}.  I = 64-component 1D interface trace; W = (4 pi t)^-3/2 * 2 * I")
    for name, H, P, var in configs():
        Din = DE(np.zeros((2, 2)), H)
        Dout = Din + M*P if var == "O1" else M*P
        comm = np.linalg.norm(Din @ Dout - Dout @ Din)
        print("-" * 150)
        print(name)
        print(f"   Tr D_in^2 = {norm2(Din):.12f};  Takagi values of H_in = {np.round(np.linalg.svd(H, compute_uv=False), 9)};"
              f"  ||[D_in, D_out]||_F = {comm:.6f}   legit(D_out) = {is_legit(Dout)}")
        obj = Interface(Din, Dout)
        h1 = heat_parabola(obj, t, 1.0, 10)[0][0]
        h2 = heat_parabola(obj, t, 0.6, 20)[0][0]
        h3 = strip_contour(obj, t, phi_heat, h=0.15, c=0.5, S=45.0, panel=0.05)[0][0]
        s1 = strip_contour(obj, t, phi_smooth, h=0.15, panel=0.05)[0][0]
        s2_ = strip_contour(obj, t, phi_smooth, h=0.10, panel=0.025, ng=20)[0][0]
        print(f"   heat   I = {h1:.12f}  (parabola b=0.6: {h2:.12f}; strip: {h3:.12f}; max spread {max(h1, h2, h3) - min(h1, h2, h3):.1e})"
              f"   W = {W_area(h1, t):.12e}")
        print(f"   smooth I = {s1:.12f}  (strip h=0.10: {s2_:.12f}; diff {abs(s1 - s2_):.1e})   W = {W_area(s1, t):.12e}")
        if comm < 1e-10:
            ex, off = channel_exact(Din, Dout, t)
            print(f"   commuting case: joint-eigenchannel exact scalar sum I = {ex:.12f}   (rel diff {abs(ex - h1)/abs(h1):.1e};"
                  f" joint-diagonalisation residual {off:.1e})")
        # context: other M and the analytic M = infinity limit
        ctx = [heat_parabola(Interface(Din, (Din + m*P) if var == "O1" else m*P), t)[0][0] for m in (3.0, 30.0, 100.0)]
        try:
            vinf = heat_parabola(InterfaceInf(Din, P), t)[0][0]
        except ValueError as ex_:
            vinf = float('nan')
        print(f"   context (heat): M=3 {ctx[0]:.8f}  M=30 {ctx[1]:.8f}  M=100 {ctx[2]:.8f}  M=inf (bag chi_F = sign P) {vinf:.8f}")
