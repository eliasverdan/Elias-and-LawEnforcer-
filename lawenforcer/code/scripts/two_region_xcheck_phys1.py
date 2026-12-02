"""xcheck physics part 1:  A. exact symmetry ties (T2) and block reductions;  B. T1 on the composite cone;
C. linear arena (T1/T2), orientation test P_a(U), Josephson phase dependence.
Heat kernel f = e^-x and smooth step f = 1/(1+e^{(x-1)/0.1}).  Fixed norm tr(H H^dag) = 1 (Tr D_in^2 = 2).
Sign convention: the vacuum MINIMISES W = (4 pi t)^-3/2 * 2 * I (W = interface part of Tr f(D^2/Lambda^2) per area).
Run:  python two_region_xcheck_phys1.py [A|B|C]   (no argument = all)
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import erfc, exp, sqrt
from scipy.linalg import expm
from scipy.optimize import minimize
from two_region_xcheck_blocks import *

TS = (0.3, 1.0, 3.0)
MS = (3.0, 10.0, 30.0, 100.0, np.inf)

def haar_unitary(n, seed):
    r = np.random.default_rng(seed)
    Z = (r.normal(size=(n, n)) + 1j*r.normal(size=(n, n)))/np.sqrt(2)
    Q, R = np.linalg.qr(Z)
    return Q @ np.diag(np.diag(R)/np.abs(np.diag(R)))

def haar_orth(n, seed):
    r = np.random.default_rng(seed)
    Q, R = np.linalg.qr(r.normal(size=(n, n)))
    return Q @ np.diag(np.sign(np.diag(R)))

def I32(H, P, var, M, t, cutoff='heat'):
    return interface_value(DE(np.zeros((2, 2)), H), P, var, M, t, cutoff)

def sec_A():
    print("=" * 120)
    print("A. exact symmetry ties and block reductions (32x32 engine), t = 1, heat kernel unless stated")
    s2 = 1/np.sqrt(2)
    r = np.random.default_rng(3); wr = r.normal(size=8) + 1j*r.normal(size=8); wr /= np.linalg.norm(wr)
    lines = [("product nu_R: e6", e8(6)), ("entangled real (e6+e1)/sqrt2", (e8(6) + e8(1))*s2),
             ("entangled complex (e6+i e1)/sqrt2", (e8(6) + 1j*e8(1))*s2), ("random complex unit w (seed 3)", wr)]
    for Pn in ('P_a', 'P_b', 'P_c'):
        for var, M in (('O1', 10.0), ('O2', 10.0), ('O1', np.inf)):
            vals = [I32(np.outer(w, w), P32[Pn], var, M, 1.0) for _, w in lines]
            print(f"  {Pn} {var} M={M}: rank-one lines  " + "  ".join(f"{nm}: {v:.12f}" for (nm, _), v in zip(lines, vals)))
    Hc = composite(cone_delta(0.2))
    U = haar_unitary(8, 4); O = haar_orth(8, 5)
    for Pn in ('P_a', 'P_b', 'P_c'):
        a = I32(Hc, P32[Pn], 'O1', 10.0, 1.0); b = I32(U @ Hc @ U.T, P32[Pn], 'O1', 10.0, 1.0); c = I32(O @ Hc @ O.T, P32[Pn], 'O1', 10.0, 1.0)
        print(f"  {Pn} O1 M=10, cone delta=0.2:  I(H) = {a:.12f}   I(U H U^T), U Haar(seed 4) = {b:.12f}   I(O H O^T), O in O(8) (seed 5) = {c:.12f}")
    # the U(8) and O(8) actions commute with P_b and P_a
    Ubig = np.zeros((32, 32), complex)
    for blk, UU in ((0, U), (1, U.conj())):
        for i in range(4):
            for a_ in range(2):
                for j in range(4):
                    for b_ in range(2):
                        for c_ in (0, 2):
                            Ubig[blk*16 + 4*i + c_ + a_, blk*16 + 4*j + c_ + b_] = UU[2*i + a_, 2*j + b_]
    print(f"  ||[U(8) lift, P_b]|| = {np.abs(Ubig @ P_B - P_B @ Ubig).max():.1e};  ||U(8) lift DE(0,H) lift^dag - DE(0, U H U^T)|| = "
          f"{np.abs(Ubig @ DE(np.zeros((2,2)), Hc) @ dag(Ubig) - DE(np.zeros((2,2)), U @ Hc @ U.T)).max():.1e};  ||[U(8) lift, P_a]|| = "
          f"{np.abs(Ubig @ P_A - P_A @ Ubig).max():.2f} (generic U: not a symmetry of P_a)")
    # block reductions
    r = np.random.default_rng(6); Hr = r.normal(size=(8, 8)); Hr = Hr + Hr.T; Hr /= np.linalg.norm(Hr)
    mu = np.linalg.eigvalsh(Hr)
    r = np.random.default_rng(7); Hz = r.normal(size=(8, 8)) + 1j*r.normal(size=(8, 8)); Hz = Hz + Hz.T; Hz /= np.linalg.norm(Hz)
    sig = np.linalg.svd(Hz, compute_uv=False)
    for (Pn, H, modes) in (('P_a', Hr, mu), ('P_c', Hr, mu), ('P_b', Hz, sig)):
        for var, M, cut in (('O1', 10.0, 'heat'), ('O2', 10.0, 'heat'), ('O1', np.inf, 'heat'), ('O1', 10.0, 'smooth')):
            full = I32(H, P32[Pn], var, M, 1.0, cut); blk = block_sum(Pn, modes, var, M, 1.0, cut)
            print(f"  block reduction {Pn} {var} M={M} {cut:6s}: 32x32 {full:.12f}   sum of 8 blocks {blk:.12f}   diff {abs(full - blk):.1e}")

def sec_B():
    print("=" * 120)
    print("B. T1 on the composite cone: W(delta) - W(0) at fixed norm (x^2+y^2 = 1); negative => delta beats rank one")
    print("   P_a, P_c: real X (eigenvalues x^2, y^2, xy, -xy);  P_b: Takagi values (x^2, y^2, xy, xy), exact for every X.")
    deltas = (0.0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25)
    for cut in ('heat', 'smooth'):
        for Pn in ('P_a', 'P_b', 'P_c'):
            for var in ('O1', 'O2'):
                for M in MS:
                    if np.isinf(M) and var == 'O2':
                        continue
                    for t in TS:
                        Is = [block_sum(Pn, cone_modes(d, signed=(Pn != 'P_b')), var, M, t, cut) for d in deltas]
                        dW = [W_area(I - Is[0], t) for I in Is]
                        k = int(np.argmin(Is))
                        tag = "rank one" if k == 0 else f"delta={deltas[k]}"
                        print(f"  {cut:6s} {Pn} {var if not np.isinf(M) else '--'} M={M:>5} t={t}: W(0) = {W_area(Is[0], t): .6e};  "
                              f"W(d)-W(0) = {' '.join(f'{x: .3e}' for x in dW[1:])}   argmin: {tag}")
    print("  control (Gamma-even stage-3 bag chi_F = 1, M = inf): per Takagi pair 1 - e^{-t s^2}")
    for t in TS:
        Is = [sum(1 - exp(-t*m*m) for m in cone_modes(d, signed=False)) for d in deltas]
        print(f"     t={t}: W(d)-W(0) = {' '.join(f'{W_area(I - Is[0], t): .3e}' for I in Is[1:])}  (positive = rank one preferred: the Li sign)")
    print("\nB2. P_a on the full cone (complex X = x e^{i a} E_30 + y e^{i b} E_01), 32x32, t = 1, heat: min over (a, b) grid 8x8")
    for M, var in ((np.inf, 'O1'), (10.0, 'O1'), (10.0, 'O2')):
        for d in (0.0, 0.05, 0.1, 0.25):
            s = sqrt(max(0.0, 1 - 4*d)); x = sqrt((1 + s)/2); y = sqrt((1 - s)/2)
            best = None
            for a in np.linspace(0, np.pi, 8, endpoint=False):
                for b in np.linspace(0, np.pi, 8, endpoint=False):
                    X = np.zeros((4, 2), complex); X[3, 0] = x*np.exp(1j*a); X[0, 1] = y*np.exp(1j*b)
                    v = I32(composite(X), P_A, var, M, 1.0)
                    if best is None or v < best[0]:
                        best = (v, a, b)
            print(f"  M={M} {var} delta={d}: min_(a,b) I = {best[0]:.10f} at (a, b) = ({best[1]:.3f}, {best[2]:.3f});  W = {W_area(best[0], 1.0):.6e}")

def sec_C():
    print("=" * 120)
    print("C1. linear arena, k equal Takagi/eigenvalues 1/sqrt(k) (k = 1 rank one ... k = 8 maximally spread): W_k - W_1")
    ks = range(1, 9)
    for cut in ('heat', 'smooth'):
        for Pn, sgn in (('P_a', +1), ('P_a', -1), ('P_b', +1), ('P_c', +1), ('P_c', -1)):
            for var in ('O1', 'O2'):
                for M in (10.0, 30.0, np.inf):
                    if np.isinf(M) and var == 'O2':
                        continue
                    for t in TS:
                        E = [block_sum(Pn, [sgn/np.sqrt(k)]*k, var, M, t, cut) for k in ks]
                        kmin = 1 + int(np.argmin(E))
                        print(f"  {cut:6s} {Pn} sign {sgn:+d} {var if not np.isinf(M) else '--'} M={M:>5} t={t}: W_1 = {W_area(E[0], t): .5e};"
                              f" W_k - W_1 (k=2..8) = {' '.join(f'{W_area(e - E[0], t): .2e}' for e in E[1:])}  argmin k = {kmin}")
    print("\nC2. continuous minimisation over the 8-mode simplex (heat, t = 1), aligned sign; spline of the block function")
    from scipy.interpolate import CubicSpline
    for Pn in ('P_a', 'P_b', 'P_c'):
        for var, M in (('O1', 10.0), ('O2', 10.0), ('O1', np.inf)):
            mg = np.linspace(0, 1, 41)
            Fg = np.array([block_value(Pn, np.sqrt(m), var, M, 1.0) for m in mg])
            Fs = CubicSpline(mg, Fg)
            best = None
            rr = np.random.default_rng(9)
            for trial in range(40):
                z0 = rr.dirichlet(np.ones(8)*0.5)
                obj = lambda z: float(np.sum(Fs(np.abs(z)/np.sum(np.abs(z)))))
                res = minimize(obj, z0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-13})
                zz = np.abs(res.x)/np.sum(np.abs(res.x))
                if best is None or res.fun < best[0]:
                    best = (res.fun, np.sort(zz)[::-1])
            d2 = np.diff(Fg, 2)
            print(f"  {Pn} {var} M={M}: F(m) second differences on [0,1]: min {d2.min(): .2e} max {d2.max(): .2e};  simplex minimum "
                  f"I = {best[0]:.8f} at m = {np.round(best[1], 4)}")
    print("\nC3. P_a: complex H vs its aligned (real, PSD) version with the same Takagi values (32x32, O1, t = 1, heat)")
    for seed in range(20, 26):
        r = np.random.default_rng(seed); Hz = r.normal(size=(8, 8)) + 1j*r.normal(size=(8, 8)); Hz = Hz + Hz.T; Hz /= np.linalg.norm(Hz)
        sig = np.linalg.svd(Hz, compute_uv=False)
        for M in (10.0, np.inf):
            a = I32(Hz, P_A, 'O1', M, 1.0); b = block_sum('P_a', sig, 'O1', M, 1.0)
            print(f"  seed {seed} M={M}: I(H) = {a: .8f}   I(aligned, same Takagi values) = {b: .8f}   aligned lower: {b < a}")
    print("\nC4. orientation test P_a(U) = DE(0, U U^T): candidates at fixed norm (O1, t = 1, heat)")
    A_ = np.array([[np.sin(1.0 + j + k) for k in range(8)] for j in range(8)])
    Us = [("U = expm(i A)", expm(1j*A_))] + [(f"U Haar seed {s}", haar_unitary(8, s)) for s in (11, 12, 13)] + [("U = 1", np.eye(8))]
    for nm, U in Us:
        S = U @ U.T; P = P_A_of(U)
        for M in (10.0, np.inf):
            phis = np.linspace(0, np.pi, 24, endpoint=False)
            sm = [I32(np.exp(1j*p)*np.outer(e8(6), e8(6)), P, 'O1', M, 1.0) for p in phis]
            kbest = int(np.argmin(sm))
            al1 = I32(U @ np.outer(e8(6), e8(6)) @ U.T, P, 'O1', M, 1.0)
            al8 = I32(S/np.sqrt(8), P, 'O1', M, 1.0)
            print(f"  {nm:16s} M={M}: SM line nu_R nu_R (best phase {phis[kbest]:.3f}) I = {sm[kbest]: .8f} (phase 0: {sm[0]: .8f});"
                  f"  aligned rank one U e6 e6^T U^T: {al1: .8f};  aligned spread U U^T/sqrt8: {al8: .8f}")
    print("\nC5. Josephson reading: H_in = e^{i phi} H_0 (32x32, t = 1, heat)")
    phis = np.linspace(0, np.pi, 9)
    for H0n, H0 in (("nu_R nu_R", np.outer(e8(6), e8(6))), ("1_8/sqrt8", np.eye(8)/np.sqrt(8))):
        for Pn in ('P_a', 'P_b', 'P_c'):
            for var, M in (('O1', 10.0), ('O2', 10.0), ('O1', np.inf)):
                v = [I32(np.exp(1j*p)*H0, P32[Pn], var, M, 1.0) for p in phis]
                print(f"  {H0n:10s} {Pn} {var} M={M}: I(phi = 0..pi) = {' '.join(f'{x: .5f}' for x in v)}")
    print("  analytic M = inf, P_a, per aligned (phi=0) / anti-aligned (phi=pi) mode mu:  erfc(+-mu sqrt t) - e^{-t mu^2}")
    for mu in (1.0, 1/np.sqrt(8)):
        print(f"     mu = {mu:.4f}: aligned {erfc(mu) - exp(-mu*mu): .8f}   anti-aligned {erfc(-mu) - exp(-mu*mu): .8f}")

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "ABC"
    np.set_printoptions(linewidth=170)
    if "A" in which:
        sec_A()
    if "B" in which:
        sec_B()
    if "C" in which:
        sec_C()
