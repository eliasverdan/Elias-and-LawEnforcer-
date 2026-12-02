"""xcheck scans with the vectorised engine (two_region_xcheck_fast.py).
Replaces the smooth-step parts of two_region_xcheck_phys1.py sections B and C, and the sections B2, C2-C5 that
phys1 run1 never reached (those runs were stopped: the unvectorised smooth-step contour was ~5 min per line).
Heat-kernel parts of phys1 B and C1 are complete in their run1 logs.
S0 validation of the fast engine against the reference engine;  S1 cone delta-scan (smooth step);  S2 linear arena
k-equal (smooth step);  S3 simplex minimisation;  S4 P_a complex vs aligned;  S5 orientation test P_a(U);
S6 Josephson curves vs the closed form;  S7 P_a on the full cone (phases).
Run:  python two_region_xcheck_smoothscan.py [S0..S7 letters, e.g. 0123]  (no argument = all)
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import erfc, exp, sqrt
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.interpolate import CubicSpline
from two_region_xcheck_fast import *
from two_region_xcheck_blocks import *

TS = (0.3, 1.0, 3.0)
SN = None

def val(Din, P, var, M, t, cut):
    if np.isinf(M):
        Tf = lambda z: T_inf_batch(Din, P, z)
    else:
        Dout = Din + M*P if var == 'O1' else M*P
        Tf = lambda z: T_step_batch(Din, Dout, z)
    return heat_batch(Tf, t) if cut == 'heat' else SN.integrate(Tf, t, 'phi')

_bc = {}
def bval(Pn, mu, var, M, t, cut):
    key = (Pn, round(float(mu), 14), var, M, t, cut)
    if key not in _bc:
        _bc[key] = val(nu(0, mu), PBLK[Pn], var, M, t, cut)
    return _bc[key]

def bsum(Pn, mus, var, M, t, cut):
    mus = list(mus) + [0.0]*(8 - len(mus))
    return sum(bval(Pn, m, var, M, t, cut) for m in mus)

def I32(H, P, var, M, t, cut='heat'):
    return val(DE(np.zeros((2, 2)), H), P, var, M, t, cut)

def haar_unitary(n, seed):
    r = np.random.default_rng(seed)
    Z = (r.normal(size=(n, n)) + 1j*r.normal(size=(n, n)))/np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q @ np.diag(np.diag(R)/np.abs(np.diag(R)))

def s0():
    print("S0. fast engine vs reference engine (two_region_xcheck_engine) on C4 cases and blocks")
    Din = DE(np.zeros((2, 2)), composite(cone_delta(0.1)))
    print(f"  C4 (d) delta=0.1 P_b O1 M=10 t=1: fast heat {val(Din, P_B, 'O1', 10.0, 1.0, 'heat'):.12f} (ref 1.209534793052);"
          f" fast smooth {val(Din, P_B, 'O1', 10.0, 1.0, 'smooth'):.12f} (ref 0.847066796991)")
    for mu in (0.3, 1.0):
        for Pn in ('P_a', 'P_b', 'P_c'):
            for var, M, t in (('O1', np.inf, 1.0), ('O2', 10.0, 0.3), ('O1', 30.0, 3.0)):
                a = bval(Pn, mu, var, M, t, 'smooth'); b = interface_value(nu(0, mu), PBLK[Pn], var, M, t, 'smooth')
                c = bval(Pn, mu, var, M, t, 'heat'); d = interface_value(nu(0, mu), PBLK[Pn], var, M, t, 'heat')
                print(f"  block {Pn} mu={mu} {var} M={M} t={t}: smooth fast {a: .12f} ref {b: .12f} | heat fast {c: .12f} ref {d: .12f}")

def s1():
    print("=" * 120)
    print("S1. smooth step: T1 on the composite cone, W(delta) - W(0) at fixed norm (negative => delta beats rank one)")
    deltas = (0.0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25)
    for Pn in ('P_a', 'P_b', 'P_c'):
        for var in ('O1', 'O2'):
            for M in (3.0, 10.0, 30.0, 100.0, np.inf):
                if np.isinf(M) and var == 'O2':
                    continue
                for t in TS:
                    Is = [bsum(Pn, cone_modes(d, signed=(Pn != 'P_b')), var, M, t, 'smooth') for d in deltas]
                    dW = [W_area(I - Is[0], t) for I in Is]
                    k = int(np.argmin(Is))
                    tag = "rank one" if k == 0 else f"delta={deltas[k]}"
                    print(f"  smooth {Pn} {var if not np.isinf(M) else '--'} M={M:>5} t={t}: W(0) = {W_area(Is[0], t): .6e};  "
                          f"W(d)-W(0) = {' '.join(f'{x: .3e}' for x in dW[1:])}   argmin: {tag}")
    print("  control (Gamma-even stage-3 bag, M = inf, smooth step): per Takagi pair Phi_f(0) - Phi_f(t s^2)")
    for t in TS:
        Is = [sum((phi_smooth(0) - phi_smooth(t*m*m)).real for m in cone_modes(d, signed=False)) for d in deltas]
        print(f"     t={t}: W(d)-W(0) = {' '.join(f'{W_area(I - Is[0], t): .3e}' for I in Is[1:])}")

def s2():
    print("=" * 120)
    print("S2. smooth step: linear arena, k equal values 1/sqrt(k): W_k - W_1")
    for Pn, sgn in (('P_a', +1), ('P_a', -1), ('P_b', +1), ('P_c', +1), ('P_c', -1)):
        for var in ('O1', 'O2'):
            for M in (10.0, 30.0, np.inf):
                if np.isinf(M) and var == 'O2':
                    continue
                for t in TS:
                    E = [bsum(Pn, [sgn/np.sqrt(k)]*k, var, M, t, 'smooth') for k in range(1, 9)]
                    print(f"  smooth {Pn} sign {sgn:+d} {var if not np.isinf(M) else '--'} M={M:>5} t={t}: W_1 = {W_area(E[0], t): .5e};"
                          f" W_k - W_1 (k=2..8) = {' '.join(f'{W_area(e - E[0], t): .2e}' for e in E[1:])}  argmin k = {1 + int(np.argmin(E))}")

def s3():
    print("=" * 120)
    print("S3. continuous minimisation over the 8-mode simplex (aligned sign), spline of the block function, t = 1")
    for cut in ('heat', 'smooth'):
        for Pn in ('P_a', 'P_b', 'P_c'):
            for var, M in (('O1', 10.0), ('O2', 10.0), ('O1', np.inf)):
                mg = np.linspace(0, 1, 41)
                Fg = np.array([bval(Pn, np.sqrt(m), var, M, 1.0, cut) for m in mg])
                Fs = CubicSpline(mg, Fg)
                best = None
                rr = np.random.default_rng(9)
                for trial in range(30):
                    z0 = rr.dirichlet(np.ones(8)*0.5)
                    obj = lambda z: float(np.sum(Fs(np.abs(z)/np.sum(np.abs(z)))))
                    res = minimize(obj, z0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-13})
                    zz = np.abs(res.x)/np.sum(np.abs(res.x))
                    if best is None or res.fun < best[0]:
                        best = (res.fun, np.sort(zz)[::-1])
                d2 = np.diff(Fg, 2)
                print(f"  {cut:6s} {Pn} {var} M={M}: block function F(m = mu^2): second differences min {d2.min(): .2e} max {d2.max(): .2e};"
                      f"  simplex minimum I = {best[0]:.8f} at m = {np.round(best[1], 4)}")

def s4():
    print("=" * 120)
    print("S4. P_a: complex H vs its aligned (real PSD) version with the same Takagi values (32x32, O1, t = 1, heat)")
    for seed in range(20, 26):
        r = np.random.default_rng(seed); Hz = r.normal(size=(8, 8)) + 1j*r.normal(size=(8, 8)); Hz = Hz + Hz.T; Hz /= np.linalg.norm(Hz)
        sig = np.linalg.svd(Hz, compute_uv=False)
        for M in (10.0, np.inf):
            a = I32(Hz, P_A, 'O1', M, 1.0); b = bsum('P_a', sig, 'O1', M, 1.0, 'heat')
            print(f"  seed {seed} M={M}: I(H) = {a: .8f}   I(aligned, same Takagi values) = {b: .8f}   aligned lower: {b < a}")

def s5():
    print("=" * 120)
    print("S5. orientation test P_a(U) = DE(0, U U^T) (O1, t = 1, heat): SM line vs P-aligned configurations")
    A_ = np.array([[np.sin(1.0 + j + k) for k in range(8)] for j in range(8)])
    Us = [("U = expm(i A)", expm(1j*A_))] + [(f"U Haar seed {s}", haar_unitary(8, s)) for s in (11, 12, 13)] + [("U = 1", np.eye(8))]
    for nm, U in Us:
        S = U @ U.T; P = P_A_of(U)
        for M in (10.0, np.inf):
            phis = np.linspace(0, np.pi, 24, endpoint=False)
            sm = [I32(np.exp(1j*p)*np.outer(e8(6), e8(6)), P, 'O1', M, 1.0) for p in phis]
            kb = int(np.argmin(sm))
            al1 = I32(U @ np.outer(e8(6), e8(6)) @ U.T, P, 'O1', M, 1.0)
            al8 = I32(S/np.sqrt(8), P, 'O1', M, 1.0)
            print(f"  {nm:16s} M={M}: SM line nu_R nu_R, best of 24 phases ({phis[kb]:.3f}) I = {sm[kb]: .8f} (phase 0: {sm[0]: .8f});"
                  f"  P-aligned rank one U e6 e6^T U^T: {al1: .8f};  P-aligned spread U U^T/sqrt8: {al8: .8f}")

def s6():
    print("=" * 120)
    print("S6. Josephson reading: H_in = e^{i phi} H_0 (32x32, t = 1, heat); closed form at M = inf for one Majorana mode mu:")
    print("    I(phi) = e^{-t mu^2 sin^2 phi} erfc(sqrt(t) mu cos phi) - e^{-t mu^2}  (sum over modes)")
    phis = np.linspace(0, np.pi, 9)
    for H0n, H0, mus in (("nu_R nu_R", np.outer(e8(6), e8(6)), [1.0]), ("1_8/sqrt8", np.eye(8)/np.sqrt(8), [1/np.sqrt(8)]*8)):
        for Pn in ('P_a', 'P_b', 'P_c'):
            for var, M in (('O1', 10.0), ('O2', 10.0), ('O1', np.inf)):
                v = [I32(np.exp(1j*p)*H0, P32[Pn], var, M, 1.0) for p in phis]
                print(f"  {H0n:10s} {Pn} {var} M={M}: I(phi = 0, pi/8, ..., pi) = {' '.join(f'{x: .6f}' for x in v)}")
            if Pn == 'P_a':
                cf = [sum(exp(-mu*mu*np.sin(p)**2)*erfc(mu*np.cos(p)) - exp(-mu*mu) for mu in mus) for p in phis]
                print(f"  {H0n:10s} P_a closed form M=inf:          {' '.join(f'{x: .6f}' for x in cf)}")
    print("  Andreev-type bound state at M = inf (one mode, P_a): pole of 1/(k + mu cos phi) on the physical sheet exists iff")
    print("  cos phi < 0, at E^2 = mu^2 sin^2 phi, i.e. E_ABS = mu |sin phi| (phi in (pi/2, pi]); E = 0 at phi = pi (Jackiw-Rebbi pair).")

def s7():
    print("=" * 120)
    print("S7. P_a on the full cone (complex X = x e^{i a} E_30 + y e^{i b} E_01), 32x32, t = 1: min over an 8x8 (a, b) grid")
    for cut in ('heat',):
        for M, var in ((np.inf, 'O1'), (10.0, 'O1'), (10.0, 'O2')):
            for t in TS:
                row = []
                for d in (0.0, 0.05, 0.1, 0.25):
                    s = sqrt(max(0.0, 1 - 4*d)); x = sqrt((1 + s)/2); y = sqrt((1 - s)/2)
                    best = None
                    for a in np.linspace(0, np.pi, 8, endpoint=False):
                        for b in np.linspace(0, np.pi, 8, endpoint=False):
                            X = np.zeros((4, 2), complex); X[3, 0] = x*np.exp(1j*a); X[0, 1] = y*np.exp(1j*b)
                            v = I32(composite(X), P_A, var, M, t, cut)
                            if best is None or v < best[0]:
                                best = (v, a, b)
                    row.append(best)
                print(f"  {cut} M={M} {var} t={t}: min over phases I(delta=0, .05, .1, .25) = "
                      + "  ".join(f"{b_[0]: .8f} (a={b_[1]:.2f},b={b_[2]:.2f})" for b_ in row)
                      + f"   argmin delta index {int(np.argmin([b_[0] for b_ in row]))}")

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "01234567"
    np.set_printoptions(linewidth=170)
    SN = StripNodes(h=0.15, c=0.5, S=6.0, panel=0.15, ng=16)
    import two_region_xcheck_smoothscan as _self
    for ch, fn in zip("01234567", (s0, s1, s2, s3, s4, s5, s6, s7)):
        if ch in which:
            fn()
