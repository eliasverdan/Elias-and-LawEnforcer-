"""Two-region (tag modes): the M -> infinity limit.

Derived (report sec. 3): an infinite Gamma-odd J-real outside mass M P (x > 0) imposes on the inside (x < 0) the
local bag condition  psi(0) in {sigma_z (x) P = -1}  on range(P)  (MIT-bag type, chi_F = -sign(P) in the stage-3
orientation convention), and the interface function becomes
    R_inf(s) = d/ds log[ det(Pi_+(K + D_in)Pi_+) det(Pi_-(K - D_in)Pi_-) / det K ],  K = sqrt(D_in^2 + s).
Per commuting mode: I_inf = 1/2[erfc(p lam sqrt t) - e^{-t lam^2}]  and  I_M = I_inf + e^{-t lam^2}/(2 M sqrt(pi t)) + O(M^-2).
Here: (1) O(1/M) law; (2) finite-M exact engine -> bag engine for non-commuting configurations; (3) P_b: exact
orientation blindness at M = inf (W depends only on the Takagi values of H), finite-M splitting; (4) P_c and P_a with
complex phases (Josephson); (5) the Gamma-even (doubled-space) control.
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

def W_finite(H, P, M, var, t, cut):
    D1 = ml.D_in_of(H); D2 = D1 + M*P if var == 'O1' else M*P
    return np.trace(ml.interface_moments(D1, D2, t, cut)[0]).real

def W_bag(H, P, t, cut, restrict_R=False):
    D1 = ml.D_in_of(H)
    if restrict_R:
        D1 = D1[np.ix_(R, R)]; P = P[np.ix_(R, R)]
    return np.trace(ml.interface_moments(D1, None, t, cut, bag_P=P)[0]).real

def takagi_values(H):
    return np.linalg.svd(H, compute_uv=False)

def W_Pb_inf_closed(H, t, cut):
    """closed form: sum_k 2 x per-mode(m_in = 0, m_out = sigma_k)  (heat: e^{-x/2} I0(x/2) - e^{-x}, x = t sigma^2)"""
    out = 0.0
    for sg in takagi_values(H):
        if sg < 1e-14:
            continue
        if cut == 'heat':
            out += 2*ml.h_mode(t, 0.0, sg)
        else:
            out += 2*ml.W_mode(lambda E: float(ml.B_step(t*E)), 0.0, sg, t)
    return out

def rank_one(w):
    w = np.asarray(w, complex); return ml.normalise(np.outer(w, w), NORM)

def configs_rank_one(rng):
    nu = e8[6]
    wr = (e8[6] + e8[1])/np.sqrt(2)                   # real entangled, Schmidt (1/2, 1/2)
    wc = (e8[6] + 1j*e8[1])/np.sqrt(2)                # complex entangled
    wu = np.sqrt(0.8)*e8[6] + np.sqrt(0.2)*e8[1]      # Schmidt (0.8, 0.2)
    U4 = np.linalg.qr(rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)))[0]
    U2 = np.linalg.qr(rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)))[0]
    wps = np.kron(U4, U2) @ nu                       # product line rotated by a complex U(4) x U(2) element
    wrand = rng.normal(size=8) + 1j*rng.normal(size=8)
    return {'nu_R nu_R (product, real)': rank_one(nu), 'i nu_R nu_R (product, phase i -> H x (-1))': rank_one(1j*nu),
            'PS-rotated product (complex)': rank_one(wps), 'entangled real (1/2,1/2)': rank_one(wr),
            'entangled complex (1/2,1/2)': rank_one(wc), 'entangled real (0.8,0.2)': rank_one(wu),
            'random rank-one (complex, generic Schmidt)': rank_one(wrand)}

if __name__ == "__main__":
    t0 = time.time()
    print(ml.provenance(__file__))
    np.set_printoptions(linewidth=220, suppress=True)
    rng = np.random.default_rng(23)

    print("=== 1. per-mode O(1/M) law:  M [I_M - I_inf] -> e^{-t lam^2} / (2 sqrt(pi t)) ===")
    for lam in (0.0, 0.5, -0.5, 1.2, -1.2):
        row = []
        for t in TS:
            M = 3000.0
            num = M*(ml.h_mode(t, lam, M) - (ml.h_inf_mode(t, lam, +1) if lam != 0 else 0.0))
            row.append(f"t={t}: {num:+.5f} vs {np.exp(-t*lam*lam)/(2*np.sqrt(pi*t)):+.5f}")
        print(f"  lam={lam:+.1f}: " + " | ".join(row))
    print("  (O1 and O2 differ only at O(M^-2): the per-mode O1 value uses m_out = lam + M)")
    for lam in (0.5, -1.2):
        for t in (1.0,):
            M = 3000.0
            print(f"  lam={lam}: M^2 [I(lam, lam+M) - I(lam, M)] = {M*M*(ml.h_mode(t, lam, lam + M) - ml.h_mode(t, lam, M)):+.4f}")

    print("\n=== 2. finite-M exact engine converges to the bag engine (non-commuting configurations, heat t=1) ===")
    nu = rank_one(e8[6]); Hc = ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(0.4), np.sin(0.4)*np.exp(0.7j))), NORM)
    Hr = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hr = ml.normalise(Hr + Hr.T, NORM)
    for nmP, P, rR in (('P_b', ml.P_b, False), ('P_c', ml.P_c, False), ('P_a', ml.P_a, True)):
        for nmH, H in (('nu_R nu_R', nu), ('cone (complex phase)', Hc), ('random complex', Hr)):
            vals = [W_finite(H, P, M, 'O1', 1.0, 'heat') for M in (10.0, 30.0, 100.0, 300.0)]
            vals2 = [W_finite(H, P, M, 'O2', 1.0, 'heat') for M in (100.0, 300.0)]
            vinf = W_bag(H, P, 1.0, 'heat', rR)
            print(f"  {nmP} {nmH:22s}: O1 M=10,30,100,300: {np.round(vals, 6)}  O2 M=100,300: {np.round(vals2, 6)}  bag: {vinf:+.6f};  300*(O1(300)-bag) = {300*(vals[-1] - vinf):+.3f}")

    print("\n=== 3. P_b at M = inf: orientation blindness (W depends only on the Takagi values of H) ===")
    cfgs = configs_rank_one(rng)
    for cut in ('heat', 'step'):
        for t in TS:
            vals = {k: W_bag(H, ml.P_b, t, cut) for k, H in cfgs.items()}
            cl = W_Pb_inf_closed(cfgs['nu_R nu_R (product, real)'], t, cut)
            spread = max(vals.values()) - min(vals.values())
            print(f"  {cut:4s} t={t}: rank-one lines: " + "  ".join(f"{v:+.9f}" for v in vals.values()) + f"   closed form {cl:+.9f}   max-min {spread:.1e}")
    print("  columns: " + " | ".join(cfgs.keys()))
    # generic full-rank H: bag engine vs closed form in the Takagi values
    for trial in range(2):
        A = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H = ml.normalise(A + A.T, NORM)
        U = np.linalg.qr(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)))[0]
        print(f"  random full-rank H #{trial}: bag {W_bag(H, ml.P_b, 1.0, 'heat'):+.9f}  U H U^T (U in U(8)): {W_bag(U @ H @ U.T, ml.P_b, 1.0, 'heat'):+.9f}  closed {W_Pb_inf_closed(H, 1.0, 'heat'):+.9f}")

    print("\n  P_b at finite M: product vs entangled at equal spectrum (exact engine; T2 for P_b)")
    for cut in ('heat', 'step'):
        for var in ('O1', 'O2'):
            for t in TS:
                row = []
                for M in (3.0, 10.0, 30.0, 100.0):
                    vp = W_finite(cfgs['nu_R nu_R (product, real)'], ml.P_b, M, var, t, cut)
                    ve = W_finite(cfgs['entangled real (1/2,1/2)'], ml.P_b, M, var, t, cut)
                    vc = W_finite(cfgs['entangled complex (1/2,1/2)'], ml.P_b, M, var, t, cut)
                    row.append(f"M={M:5.0f}: prod {vp:+.7f} ent-r {ve - vp:+.2e} ent-c {vc - vp:+.2e}")
                print(f"  {cut:4s} {var} t={t}: " + " | ".join(row))
    print("  (ent - prod > 0 means product wins; M*(ent-prod) should approach a constant if the splitting is O(1/M))")

    print("\n  P_b cone scan at M = inf: W(theta) = sum_k g(t sigma_k^2), sigma(H0) = r^2 (c^2, s^2, cs, cs, 0^4)")
    thetas = np.linspace(0, pi/4, 9)
    for cut in ('heat', 'step'):
        for t in TS:
            Ws = np.array([W_Pb_inf_closed(ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(th), np.sin(th))), NORM), t, cut) for th in thetas])
            im = int(np.argmin(Ws))
            print(f"  {cut:4s} t={t}: W = {np.round(Ws, 7)}  argmin theta = {thetas[im]:.3f} ({'RANK ONE' if im == 0 else 'not rank one'})")
    print("  P_b cone scan at finite M (exact engine, O1), heat and step:")
    for cut in ('heat', 'step'):
        for M in (10.0, 30.0):
            for t in TS:
                Ws = np.array([W_finite(ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(th), np.sin(th))), NORM), ml.P_b, M, 'O1', t, cut) for th in thetas[::2]])
                im = int(np.argmin(Ws))
                print(f"  {cut:4s} M={M} t={t}: W(theta=0,pi/16,..,pi/4) = {np.round(Ws, 7)}  argmin = {thetas[::2][im]:.3f}")

    print("\n=== 4. P_c and P_a: rank-one lines at M = inf and M = 10, 30 (O1); Josephson phase ===")
    for nmP, P, rR in (('P_c', ml.P_c, False), ('P_a', ml.P_a, True)):
        for cut in ('heat', 'step'):
            for t in TS:
                vals = {k: W_bag(H, P, t, cut, rR) for k, H in cfgs.items()}
                print(f"  {nmP} M=inf {cut:4s} t={t}: " + "  ".join(f"{v:+.7f}" for v in vals.values()))
                for M in (10.0, 30.0):
                    vals = {k: W_finite(H, P, M, 'O1', t, cut) for k, H in cfgs.items()}
                    print(f"  {nmP} M={M:4.0f} {cut:4s} t={t}: " + "  ".join(f"{v:+.7f}" for v in vals.values()))
    print("  columns: " + " | ".join(cfgs.keys()))
    print("\n  Josephson phase W(e^{i alpha} nu_R nu_R), alpha = 0 .. pi (7 points), heat t=1:")
    for nmP, P, rR in (('P_a', ml.P_a, True), ('P_b', ml.P_b, False), ('P_c', ml.P_c, False)):
        rowinf = [W_bag(np.exp(1j*al)*nu, P, 1.0, 'heat', rR) for al in np.linspace(0, pi, 7)]
        row10 = [W_finite(np.exp(1j*al)*nu, P, 10.0, 'O1', 1.0, 'heat') for al in np.linspace(0, pi, 7)]
        print(f"  {nmP}: M=inf {np.round(rowinf, 6)} | M=10 O1 {np.round(row10, 6)}")

    print("\n=== 5. cone at M = inf for P_c (natural phases: overall phase of H relative to the outside) ===")
    for cut in ('heat', 'step'):
        for t in TS:
            for ph in (0.0, pi/4, pi/2):
                Ws = np.array([W_bag(np.exp(2j*ph)*ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(th), np.sin(th))), NORM), ml.P_c, t, cut) for th in thetas])
                im = int(np.argmin(Ws))
                print(f"  P_c {cut:4s} t={t} phase e^(2i*{ph:.3f}): W = {np.round(Ws, 6)}  argmin theta = {thetas[im]:.3f}")

    print("\n=== 6. Gamma-even (doubled-space chiral bag) control, P = 1_32 at M = inf: cone scan (Schur-concave?) ===")
    for cut in ('heat', 'step'):
        for t in TS:
            Ws = np.array([W_bag(ml.normalise(ml.bc.composite(ml.bc.cone_X(np.cos(th), np.sin(th))), NORM), np.eye(32, dtype=complex), t, cut) for th in thetas])
            im = int(np.argmin(Ws))
            print(f"  P=1 {cut:4s} t={t}: W = {np.round(Ws, 6)}  argmin theta = {thetas[im]:.3f} ({'RANK ONE' if im == 0 else 'not rank one'})")
    print(f"\ntotal time {time.time() - t0:.1f} s")
