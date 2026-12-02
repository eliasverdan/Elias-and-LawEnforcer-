"""Ua1/Ua5 (P-6 trace): where the vacuum tests' reference point sits if w is fixed by Test M's W_R mass m_R through
the tests' own H-carrier relation M_WR = w/sqrt8 (N4 of ua1_normalisation.py), instead of w = M_N from Test M's
composite stand-in (M_N = f w', M_WR = gR w'/2, so M_N/M_WR = 2f/gR = 3.34).  Control: w = M_N must reproduce RO's
0.0258 / 0.0167 / 0.0426."""
import numpy as np
PI2 = np.pi**2; P64 = 64*PI2
D5 = [1/8]*8 + [5/8]; EE = [1/16]*8 + [1/8] + [1/4]*3
gs = lambda x, mu2: 0.0 if x <= 0 else x*x*(np.log(x/mu2) - 1.5)/P64
gv = lambda x, mu2: 0.0 if x <= 0 else 3*x*x*(np.log(x/mu2) - 5/6)/P64
def eta_vec(w, mu0=1.0): return 4*(sum(gv(c*w*w, mu0**2) for c in EE) - sum(gv(c*w*w, mu0**2) for c in D5))/w**4
def eta_phi(w, a_over=0.0, mu0=1.0):
    s = w*w/2; a = a_over*s
    return 4*(4*2*gs(a + s/2, mu0**2) - 4*(gs(a + s, mu0**2) + gs(a, mu0**2)))/w**4
LAM, MN, MR = 9.766e14, 1.479e14, 4.431e13
b = 1/(8*0.53513**2)
out = []
for lab, w in (("w = M_N (record reference)", MN/LAM), ("w = sqrt8 m_R (H-carrier, M_WR = m_R)", np.sqrt(8)*MR/LAM), ("w = m_R (record W reading)", MR/LAM)):
    ev, e0, es = eta_vec(w), eta_phi(w), eta_phi(w, 1.0)
    out.append(f"{lab:42s} w/Lambda = {w:.4f}: eta_vec {ev:.4f}, eta_phi(a=0) {e0:.4f}, eta_phi(a=s) {es:.4f}, total {ev+es:.4f}-{ev+e0:.4f} = {(ev+es)/b:.3f}-{(ev+e0)/b:.3f} b")
ctrl = abs(eta_vec(MN/LAM) - 0.0258) < 6e-5 and abs(eta_phi(MN/LAM) - 0.0167) < 6e-5
out.append(("PASS" if ctrl else "FAIL") + " control: w = M_N reproduces RO's 0.0258 and 0.0167")
w8 = np.sqrt(8)*MR/LAM
out.append(("PASS" if abs(eta_vec(w8) - 0.0258) > 1e-3 else "FAIL") + " CONTROL (must differ): the H-carrier point does not give 0.0258")
out.append(f"Test M's own ratio M_N/m_R = {MN/MR:.4f}; 2 f(m_R)/g_R(m_R) = {2*0.903/0.54086:.4f} (composite stand-in, M_WR = gR w/2); "
           f"H-carrier tree ratio sqrt8 = {np.sqrt(8):.4f}")
print("\n".join(out)); open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out) + "\n")
