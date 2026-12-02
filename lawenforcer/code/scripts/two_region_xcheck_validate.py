"""Two-region boundary calculation -- xcheck engine validation (controls C1, C2, C3 in this engine, plus
brute-force finite-difference checks of the non-commuting matrix formula, M -> infinity convergence, contour
resolutions and the smooth-step cutoff).  Run:  python two_region_xcheck_validate.py
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import erfc, exp
from scipy.linalg import eig_banded, eigh
from two_region_xcheck_engine import *

TS = (0.3, 1.0, 3.0)

def rel(a, b):
    return abs(a - b)/max(abs(b), 1e-12)

# ---------------- finite-difference brute force for H_s = -d^2 + V(x) + s Delta delta(x) on [-L, L], Dirichlet
def fd_blocks(Vl, Vr, G, L, h):
    n = Vl.shape[0]; N = int(round(2*L/h)); x = -L + h*np.arange(1, N)
    j0 = int(np.argmin(np.abs(x)))
    diag = []
    for j, xx in enumerate(x):
        V = Vl if xx < -1e-12 else (Vr if xx > 1e-12 else 0.5*(Vl + Vr))
        B = V + (2/h**2)*np.eye(n)
        if j == j0:
            B = B + G/h
        diag.append(B)
    return diag, n, len(x)

def fd_eigs(Vl, Vr, G, L, h, vectors=False):
    diag, n, N = fd_blocks(Vl, Vr, G, L, h)
    if not vectors:
        ab = np.zeros((n + 1, n*N), complex)      # lower banded storage, bandwidth n
        for j in range(N):
            B = diag[j]
            for p in range(n):
                for q in range(p, n):
                    # element (j*n+q, j*n+p) with q >= p  -> ab[q-p, j*n+p]
                    ab[q - p, j*n + p] = B[q, p]
            if j < N - 1:
                for p in range(n):
                    ab[n, j*n + p] = -1/h**2
        return eig_banded(ab, lower=True, eigvals_only=True), None
    Hm = np.zeros((n*N, n*N), complex)
    for j in range(N):
        Hm[j*n:(j+1)*n, j*n:(j+1)*n] = diag[j]
        if j < N - 1:
            Hm[j*n:(j+1)*n, (j+1)*n:(j+2)*n] = -np.eye(n)/h**2
            Hm[(j+1)*n:(j+2)*n, j*n:(j+1)*n] = -np.eye(n)/h**2
    if np.abs(Hm.imag).max() == 0:
        e, v = eigh(Hm.real)
    else:
        e, v = eigh(Hm)
    return e, v

def fd_interface(Din, Dout, L, h, ts, Omega=None, g=None):
    Vm = Din @ Din; Vp = Dout @ Dout; Dl = Dout - Din; n = Din.shape[0]
    vec = Omega is not None
    out = np.zeros(len(ts))
    for s in (+1, -1):
        for (Vl, Vr, G, c) in ((Vm, Vp, s*Dl, 1.0), (Vm, Vm, 0*Dl, -0.5), (Vp, Vp, 0*Dl, -0.5)):
            e, v = fd_eigs(Vl, Vr, G, L, h, vectors=vec)
            if vec:
                N = len(e)//n
                OmF = np.kron(np.eye(N), Omega)
                wts = np.real(np.einsum('in,ij,jn->n', v.conj(), OmF, v))
            else:
                wts = np.ones_like(e)
            for k, t in enumerate(ts):
                gg = np.exp(-t*e) if g is None else g(t, e)
                out[k] += c*np.sum(wts*gg)
    return out

def nu_block(m, Mj):
    return np.array([[0, m, 0, 0], [m, 0, 0, Mj], [0, 0, 0, m], [0, Mj, m, 0]], complex)

if __name__ == "__main__":
    np.set_printoptions(linewidth=160)
    print("=" * 110)
    print("V0. conventions: re-implemented finite space vs stage-3 b_common; legitimacy of P_a, P_b, P_c")
    sys.path.insert(0, str(_REPO / "code/studies/missing_ingredients_2026-09-22/working/stage3"))
    import b_common as bc
    rng = np.random.default_rng(1)
    X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); ph = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
    print("  max|composite - b_common.composite| =", np.abs(bc.composite(X) - composite(X)).max(),
          "  max|DE - b_common.DE| =", np.abs(bc.DE(ph, composite(X)) - DE(ph, composite(X))).max(),
          "  max|GAMMA_F diff| =", np.abs(bc.GAMMA_F - GAMMA_F).max())
    for nm, P in (("P_a", P_A), ("P_b", P_B), ("P_c", P_C)):
        print(f"  {nm}: (self-adjoint, gamma_F-odd, J_F-real) = {is_legit(P)}; rank {np.linalg.matrix_rank(P)}; "
              f"distinct eigenvalues {np.unique(np.round(np.linalg.eigvalsh(P), 6))}")

    print("=" * 110)
    print("V1 (C1 in this engine). Gamma-even bag control: outside D_in + M*chi_F, M -> infinity, and the M = inf bag formula")
    for lam in (0.7, 1.5):
        Din = np.array([[0, lam], [lam, 0]], complex)
        for chi, nm in ((np.eye(2), 'active chi_F=1'), (np.diag([1.0, -1.0]), 'inert chi_F=diag(1,-1)')):
            for t in TS:
                vals = [heat_parabola(Interface(Din, Din + M*chi), t)[0][0] for M in (10, 100, 1000, 10000)]
                vinf = heat_parabola(InterfaceInf(Din, chi), t)[0][0]
                target = (1 - exp(-t*lam*lam)) if 'active' in nm else 0.0
                print(f"  lam={lam} {nm:24s} t={t}: M=10,1e2,1e3,1e4: {np.round(vals, 7)}  M=inf formula {vinf:.12f}"
                      f"  target {target:.12f}  |diff| {abs(vinf - target):.1e}")
    Din = DE(np.zeros((2, 2)), np.outer(e8(6), e8(6)))
    for t in TS:
        vinf = heat_parabola(InterfaceInf(Din, np.eye(32)), t)[0][0]
        v1e4 = heat_parabola(Interface(Din, Din + 1e4*np.eye(32)), t)[0][0]
        print(f"  32x32, H = nu_R nu_R^T, chi_F = 1 (stage-3 bag): M=inf {vinf:.12f}, M=1e4 {v1e4:.8f}, target 1-e^-t = {1 - exp(-t):.12f}")

    print("=" * 110)
    print("V2 (C2). commuting 2x2 steps D = [[0,m],[m,0]]: m1 -> m2.  contour (two resolutions) vs exact bound-state +")
    print("         real-axis scattering evaluation vs finite differences (Richardson h = 0.01, 0.005; L = 12)")
    worst = 0.0
    for (m1, m2) in ((0.5, 1.5), (1.2, 0.3), (1.0, -1.0), (-0.7, 2.0), (0.3, -2.5), (0.0, 1.0)):
        Din = np.array([[0, m1], [m1, 0]], complex); Dout = np.array([[0, m2], [m2, 0]], complex)
        obj = Interface(Din, Dout)
        fd1 = fd_interface(Din, Dout, 12.0, 0.01, TS); fd2 = fd_interface(Din, Dout, 12.0, 0.005, TS)
        fdr = (4*fd2 - fd1)/3
        for k, t in enumerate(TS):
            a = heat_parabola(obj, t, 1.0, 10)[0][0]; b = heat_parabola(obj, t, 0.6, 16)[0][0]
            ex = 2*scalar_exact_heat(m1, m2, t)
            worst = max(worst, rel(a, ex))
            print(f"  m1={m1:5.2f} m2={m2:5.2f} t={t}: contour {a: .12f} | {b: .12f}   exact {ex: .12f}   FD {fdr[k]: .9f}"
                  f"   rel(contour,exact) {rel(a, ex):.1e}  rel(FD,exact) {rel(fdr[k], ex):.1e}"
                  + ("   [Jackiw-Rebbi zero mode]" if m1*m2 < 0 else ("   [half-bound state]" if m1*m2 == 0 else "")))
    print(f"  C2 worst relative deviation contour vs exact: {worst:.2e}  (protocol tolerance 1e-4) -> {'PASS' if worst < 1e-4 else 'FAIL'}")

    print("=" * 110)
    print("V3 (C3). no step (M = 0 in O1) gives I = 0; box-length independence of the brute-force box results")
    mx = 0.0
    for H in (np.outer(e8(6), e8(6)), composite(cone_delta(0.25)), np.eye(8)/np.sqrt(8)):
        Din = DE(np.zeros((2, 2)), H)
        for P in (P_A, P_B, P_C):
            for t in TS:
                mx = max(mx, abs(heat_parabola(Interface(Din, Din + 0*P), t)[0][0]))
    print(f"  max |I(t)| over 9 configurations x 3 t at M = 0: {mx:.1e}  -> {'PASS' if mx < 1e-12 else 'FAIL'}")
    print("  (the engine works on the full line, L = infinity; L-independence of a box discretisation:)")
    for (m1, m2) in ((0.0, 1.0), (1.0, -1.0)):
        Din = np.array([[0, m1], [m1, 0]], complex); Dout = np.array([[0, m2], [m2, 0]], complex)
        rows = []
        for L in (6.0, 9.0, 12.0):
            f1 = fd_interface(Din, Dout, L, 0.01, TS); f2 = fd_interface(Din, Dout, L, 0.005, TS); rows.append((4*f2 - f1)/3)
        print(f"  m1={m1} m2={m2}: FD L=6,9,12: {[np.round(r, 8) for r in rows]}   full-line engine: "
              f"{np.round([heat_parabola(Interface(Din, Dout), t)[0][0] for t in TS], 8)}")

    print("=" * 110)
    print("V4. NON-commuting matrix formula vs brute force (FD, Richardson; L = 8 unweighted, L = 6 weighted)")
    cases = [("nu(0,1) -> nu(3,1)   [O1-type, bidoublet]", nu_block(0, 1.0), nu_block(3.0, 1.0)),
             ("nu(0,1) -> nu(3,0)   [O2-type, bidoublet]", nu_block(0, 1.0), nu_block(3.0, 0.0)),
             ("nu(0.8,0.4) -> nu(-0.5,2.0)", nu_block(0.8, 0.4), nu_block(-0.5, 2.0))]
    rng = np.random.default_rng(7)
    A1 = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)); A2 = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
    cases.append(("random complex Hermitian 4x4 (seed 7)", 0.5*(A1 + dag(A1))*0.6, 0.5*(A2 + dag(A2))*0.9))
    for nm, Din, Dout in cases:
        print(f"  {nm}: ||[D_in, D_out]|| = {np.linalg.norm(Din @ Dout - Dout @ Din):.3f}")
        f1 = fd_interface(Din, Dout, 8.0, 0.01, TS); f2 = fd_interface(Din, Dout, 8.0, 0.005, TS); fr = (4*f2 - f1)/3
        obj = Interface(Din, Dout)
        for k, t in enumerate(TS):
            a = heat_parabola(obj, t)[0][0]; b = heat_parabola(obj, t, 0.6, 16, fun='T1_logdet')
            print(f"     t={t}: contour {a: .10f}  (log-det route {b[0]: .10f})   FD {fr[k]: .9f}   rel {rel(fr[k], a):.1e}")
    Om = np.diag([1.0, 0.5, 0.2, 0.1]).astype(complex); Om[0, 1] = Om[1, 0] = 0.3
    for nm, Din, Dout in cases[:2]:
        f1 = fd_interface(Din, Dout, 6.0, 0.02, (0.3, 1.0), Omega=Om); f2 = fd_interface(Din, Dout, 6.0, 0.01, (0.3, 1.0), Omega=Om)
        fr = (4*f2 - f1)/3
        obj = Interface(Din, Dout, weights=[np.eye(4, dtype=complex), Om])
        for k, t in enumerate((0.3, 1.0)):
            a = heat_parabola(obj, t)[0]
            print(f"  weighted Omega (non-diagonal), {nm}: t={t}: contour {a[1]: .10f}   FD {fr[k]: .9f}   rel {rel(fr[k], a[1]):.1e}")

    print("=" * 110)
    print("V5. M -> infinity convergence of the physical outside (32x32), heat kernel t = 1")
    for nm, H in (("rank one nu_R", np.outer(e8(6), e8(6))), ("cone delta=0.25", composite(cone_delta(0.25))),
                  ("spread 1/sqrt8", np.eye(8)/np.sqrt(8))):
        Din = DE(np.zeros((2, 2)), H)
        for Pn, P in (("P_a", P_A), ("P_b", P_B)):
            for var in ("O1", "O2"):
                vals = []
                for M in (10, 30, 100, 300, 1000, 10000):
                    Dout = Din + M*P if var == "O1" else M*P
                    vals.append(heat_parabola(Interface(Din, Dout), 1.0)[0][0])
                vinf = heat_parabola(InterfaceInf(Din, P), 1.0)[0][0]
                slope = (vals[-2] - vinf)*1000
                print(f"  {nm:16s} {Pn} {var}: M=10,30,1e2,3e2,1e3,1e4: {np.round(vals, 6)}   M=inf {vinf: .8f}   M*(I_1000 - I_inf) = {slope: .4f}")

    print("=" * 110)
    print("V6. contour resolutions on a 32x32 non-commuting case (cone delta=0.2, P_b, O1, M = 10)")
    Din = DE(np.zeros((2, 2)), composite(cone_delta(0.2)))
    obj = Interface(Din, Din + 10*P_B)
    for t in TS:
        a = heat_parabola(obj, t, 1.0, 10)[0][0]; b = heat_parabola(obj, t, 0.6, 20)[0][0]
        c = strip_contour(obj, t, phi_heat, h=0.15, c=0.5, S=45.0, panel=0.05)[0][0]
        print(f"  t={t}: parabola(b=1,nb=10) {a:.13f}  parabola(b=0.6,nb=20) {b:.13f}  strip {c:.13f}  spread {max(a, b, c) - min(a, b, c):.1e}")

    print("=" * 110)
    print("V7. smooth-step cutoff f = 1/(1+e^{(x-1)/0.1}):  Phi_f vs polylog; strip contour vs FD sum of Phi_f(t E_n)")
    import mpmath as mpm
    mpm.mp.dps = 25
    for y in (0.0, 0.5 + 0.15j, -0.5 + 0.1j, 0.9999 + 0.15j, 2.0 - 0.15j):
        ref = complex(-mpm.mpf('0.1')**1.5*mpm.polylog(1.5, -mpm.e**((1 - mpm.mpc(y))/mpm.mpf('0.1'))))
        print(f"  Phi_f({y}) = {phi_smooth(y):.14f}   polylog {ref:.14f}   |diff| {abs(phi_smooth(y) - ref):.1e}")
    phi_real = lambda t, e: np.array([phi_smooth(t*x).real for x in e])
    for nm, Din, Dout in (("scalar m1=1 -> m2=-1", np.array([[0, 1.0], [1.0, 0]], complex), np.array([[0, -1.0], [-1.0, 0]], complex)),
                          ("scalar m1=0 -> m2=2", np.array([[0, 0.0], [0.0, 0]], complex), np.array([[0, 2.0], [2.0, 0]], complex)),
                          cases[0]):
        obj = Interface(Din, Dout)
        f1 = fd_interface(Din, Dout, 8.0, 0.01, TS, g=phi_real); f2 = fd_interface(Din, Dout, 8.0, 0.005, TS, g=phi_real)
        fr = (4*f2 - f1)/3
        for k, t in enumerate(TS):
            a = strip_contour(obj, t, phi_smooth, h=0.15, panel=0.05)[0][0]
            b = strip_contour(obj, t, phi_smooth, h=0.10, panel=0.025, ng=20)[0][0]
            print(f"  {nm:40s} t={t}: strip(h=.15) {a: .11f}  strip(h=.10) {b: .11f}  FD {fr[k]: .9f}  rel {rel(fr[k], a):.1e}")
