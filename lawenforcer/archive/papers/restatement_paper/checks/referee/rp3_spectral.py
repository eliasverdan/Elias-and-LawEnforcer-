"""rp3: referee checks for Section 6 (Lemma 6.1, Props 6.2, 6.3, Lemma 6.4, Thm 6.5, Props 6.7, 6.8)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy import integrate
from scipy.linalg import eigh

rng = np.random.default_rng(2026)
def rc(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)

# ---------------- finite geometry in the paper's conventions
def Tmat():
    T = np.zeros((16, 8))
    for I in range(4):
        for r in range(2):
            T[I*4 + 2 + r, I*2 + r] = 1
    return T
T = Tmat()
def D_E(phi, H):
    A = np.kron(np.eye(4), np.block([[np.zeros((2, 2)), phi], [phi.conj().T, np.zeros((2, 2))]]))
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, A.conj()]])
gF = np.diag(np.concatenate([np.tile([1, 1, -1, -1], 4), np.tile([-1, -1, 1, 1], 4)])).astype(float)

print("=== Lemma 6.1 ===")
H = rc(8, 8); H = H + H.T
D = D_E(np.zeros((2, 2)), H)
print("D_E Hermitian:", np.allclose(D, D.conj().T), "; odd under gamma_F:", np.allclose(gF @ D + D @ gF, 0))
ev = np.sort(np.linalg.eigvalsh(D @ D))
sig = np.linalg.svd(H, compute_uv=False)
pred = np.sort(np.concatenate([sig**2, sig**2, np.zeros(16)]))
print("spec(D_F^2) = {sigma_k^2 twice} + 16 zeros:", np.allclose(ev, pred, atol=1e-10))
# momentum-space normalisation: int d^4p/(2pi)^4 g(p^2) = (1/16 pi^2) int u g(u) du, test g = exp(-u)
lhs = 2*np.pi**2*integrate.quad(lambda p: p**3*np.exp(-p*p), 0, np.inf)[0]/(2*np.pi)**4
print("int d^4p/(2pi)^4 e^{-p^2} =", lhs, " vs 1/(16 pi^2) =", 1/(16*np.pi**2))

print("\n=== composite cone: Takagi values of H(X) (Props 6.3, 6.7, Thm 7.1) ===")
def Hcone(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[I*2 + a, J*2 + b] = X[J, a]*X[I, b]
    return H
X = rc(4, 2)
Hx = Hcone(X)
x, y = np.linalg.svd(X, compute_uv=False)
tk = np.sort(np.linalg.svd(Hx, compute_uv=False))[::-1]
print("H(X) symmetric:", np.allclose(Hx, Hx.T))
print("Takagi values:", np.round(tk[:5], 8), " predicted x^2,xy,xy,y^2:", np.round(sorted([x*x, y*y, x*y, x*y], reverse=True), 8))
X1 = np.outer(rc(4), rc(2))
print("rank-one X gives rank-one H(X):", np.linalg.matrix_rank(Hcone(X1), tol=1e-9))

print("\n=== Prop 6.2: F' = -int_m^inf f, F'' = f ===")
f = lambda u: np.exp(-u)*(1 + u*u)
F = lambda m: integrate.quad(lambda v: (v - m)*f(v), m, np.inf)[0]
m0, h = 0.7, 1e-4
Fp = (F(m0+h) - F(m0-h))/(2*h); Fpp = (F(m0+h) - 2*F(m0) + F(m0-h))/h**2
print(f"F'({m0}) = {Fp:.8f} vs -int f = {-integrate.quad(f, m0, np.inf)[0]:.8f};  F''={Fpp:.6f} vs f={f(m0):.6f}")
# compact cutoff: ray monotone, strictly decreasing below support end
fc = lambda u: np.where(u < 2, (2 - u)**2, 0.0)
Fc = lambda m: integrate.quad(lambda v: (v - m)*fc(v), m, max(m, 2))[0] if m < 2 else 0.0
cs = np.linspace(0.1, 2.0, 12)
vals = [sum(Fc(c*c*mk) for mk in (0.5, 0.2, 0.0)) for c in cs]
print("density along a ray (compact f): strictly decreasing:", all(np.diff(vals) < 0))

print("\n=== Prop 6.3: Schur convexity at fixed norm (f >= 0) ===")
fpos = [lambda u: np.exp(-u), lambda u: 1/(1+u)**3, lambda u: np.exp(-u*u)]
def Fgen(fn, m): return integrate.quad(lambda v: (v - m)*fn(v), m, np.inf, limit=200)[0]
worst = np.inf
for fn in fpos:
    for _ in range(40):
        Mtot = rng.uniform(0.05, 5)
        mp = rng.dirichlet(np.ones(8)*rng.uniform(0.2, 3))*Mtot
        d = (Fgen(fn, Mtot) + 7*Fgen(fn, 0)) - sum(Fgen(fn, mk) for mk in mp)
        worst = min(worst, d)
print("min over 120 samples of V(rank one) - V(m'):", worst, "(>=0 expected)")

print("\n=== Lemma 6.4: gauge form factor ===")
fBV = lambda x: integrate.quad(lambda a: np.exp(-x*a*(1-a)), 0, 1)[0]
K = lambda x: 4*integrate.quad(lambda a: a*(1-a)*np.exp(-x*a*(1-a)), 0, 1)[0]
for xx in (0.01, 0.5, 3.0, 20.0):
    print(f"x={xx:6.2f}: f + 2(f-1)/x = {fBV(xx) + 2*(fBV(xx)-1)/xx:.12f}   4 int xi(1-xi)e^(-x xi(1-xi)) = {K(xx):.12f}")
print("pi_f(0) = 4 int xi(1-xi) = ", 4*integrate.quad(lambda a: a*(1-a), 0, 1)[0], "(2/3)")

# independent brute-force check: 2D Dirac, U(1) plane wave A_2 = eps cos(q x1).  Heat trace per unit area
# from exact diagonalisation in a truncated Fourier basis; quadratic coefficient vs (t/8pi) q^2 K(t q^2).
def heat_trace_2d(eps, q, t, N=24, nk1=24, nk2=161):
    ns = np.arange(-N, N+1)
    k2max = 9/np.sqrt(t)
    k2s = np.linspace(-k2max, k2max, nk2)
    k1s = (np.arange(nk1) + 0.5)/nk1*q - q/2
    tot = 0.0
    for k1 in k1s:
        for k2 in k2s:
            for sgn in (+1, -1):
                Hm = np.diag((k1 + ns*q)**2 + k2*k2 + eps*eps/2).astype(complex)
                # -2 k2 A2 : A2 = eps (e^{iqx}+e^{-iqx})/2 ; A2^2 extra part eps^2/4 (e^{2iqx}+c.c.)
                for n in range(len(ns)-1):
                    Hm[n+1, n] += -2*k2*eps/2; Hm[n, n+1] += -2*k2*eps/2
                for n in range(len(ns)-2):
                    Hm[n+2, n] += eps*eps/4; Hm[n, n+2] += eps*eps/4
                # sigma_3 F12, F12 = d1 A2 = -eps q sin(qx) = (i eps q/2) e^{iqx} - (i eps q/2) e^{-iqx}
                for n in range(len(ns)-1):
                    Hm[n+1, n] += sgn*1j*eps*q/2; Hm[n, n+1] += -sgn*1j*eps*q/2
                E = np.linalg.eigvalsh(Hm)
                tot += np.exp(-t*E).sum()
    dk1 = q/nk1; dk2 = k2s[1] - k2s[0]
    return tot*dk1*dk2/(2*np.pi)**2
t = 1.0
for q in (0.8, 2.0):
    e = 2e-3
    T0, Tp = heat_trace_2d(0.0, q, t), heat_trace_2d(e, q, t)
    coef = (Tp - T0)/e**2
    print(f"2D Dirac check q={q}: free trace {T0:.6f} (exact 2/(4 pi t)={2/(4*np.pi*t):.6f});"
          f" eps^2 coefficient {coef:.6f} vs (t/8pi) q^2 K(t q^2) = {t/(8*np.pi)*q*q*K(t*q*q):.6f}")

print("\n=== Theorem 6.5: lock identity ===")
def pi_f(fn, q):
    return 4*integrate.quad(lambda a: a*(1-a)*fn(a*(1-a)*q), 0, 1, limit=200)[0]
def kq(v, q): return (8*v/q**2)/np.sqrt(1 - 4*v/q)
fn = lambda u: np.exp(-2*u)*(1 - 5*u + 3*u*u) + 0.3*np.exp(-u/2)*np.cos(3*u)
for q in (0.3, 2.0, 7.0):
    alt = integrate.quad(lambda v: fn(v)*kq(v, q), 0, q/4, limit=200)[0]
    print(f"kernel substitution q={q}: xi-form {pi_f(fn, q):.10f}  k_q form {alt:.10f}")
def lock_check(fn, Mtot, mp):
    Ff = lambda m: integrate.quad(lambda v: (v - m)*fn(v), m, np.inf, limit=400)[0]
    lhs = (Ff(Mtot) + 7*Ff(0)) - sum(Ff(mk) for mk in mp)
    Kf = lambda u: (Mtot - u) - sum(max(mk - u, 0) for mk in mp)
    # kernel identity
    kid = integrate.quad(lambda u: fn(u)*Kf(u), 0, Mtot, points=sorted(set(mp)), limit=400)[0]
    # Abel data
    def A(u): return Mtot - sum(mk for mk in mp if mk > u)
    def n(u): return sum(1 for mk in mp if mk > u)
    def Rp(u): return -2*A(u)/u**2 if u > 0 else 0.0
    brk = sorted(set([mk for mk in mp if 0 < mk < Mtot]))
    def g(s):
        pts = [p for p in brk if p > s]
        # substitution u = s + w^2 removes the (u-s)^-1/2 singularity
        val = integrate.quad(lambda w: Rp(s + w*w)*2, 0, np.sqrt(Mtot - s), points=[np.sqrt(p - s) for p in pts], limit=400)[0]
        return -val/np.pi
    mu = lambda s: s**1.5*g(s)
    rhs = integrate.quad(lambda s: mu(s)*pi_f(fn, 4*s), 0, Mtot, points=brk, limit=200)[0]
    # K >= 0 and R properties
    us = np.linspace(1e-6, Mtot, 2001)
    Kv = np.array([Kf(u) for u in us]); Rv = 2*Kv/us
    # Abel equation check at a few points: R(u) = int_u^M g(s)(s-u)^-1/2 ds
    abel = []
    for u0 in np.linspace(0.05*Mtot, 0.95*Mtot, 4):
        val = integrate.quad(lambda w: g(u0 + w*w)*2, 0, np.sqrt(Mtot - u0), limit=200)[0]
        abel.append((2*Kf(u0)/u0, val))
    gmin = min(g(s) for s in np.linspace(1e-3, Mtot*0.999, 40))
    return lhs, kid, rhs, Kv.min(), np.max(np.diff(Rv)), Rv[-1], abel, gmin
for Mtot, mp in ((0.9, [0.4, 0.3, 0.2, 0, 0, 0, 0, 0]),
                 (3.0, list(rng.dirichlet(np.ones(8))*3.0)),
                 (0.02, [0.01, 0.005, 0.005, 0, 0, 0, 0, 0])):
    for name, ff in (("signed f", fn), ("heat kernel", lambda u: np.exp(-u))):
        lhs, kid, rhs, Kmin, dRmax, RM, abel, gmin = lock_check(ff, Mtot, mp)
        print(f"M={Mtot:5.2f} {name:11s}: V(M,0..)-V(m') = {lhs:.10e} | int f K = {kid:.10e} | int mu pi_f(4s) = {rhs:.10e}")
        print(f"      min K = {Kmin:.3e}, max dR = {dRmax:.2e} (<=0), R(M) = {RM:.1e}, min g = {gmin:.3e}, Abel R(u) vs int g: "
              + ", ".join(f"({a:.6f},{b:.6f})" for a, b in abel))

print("\n=== Prop 6.7: cone shapes, including partial traces ===")
def shapes(X):
    Hx = Hcone(X); P = Hx.conj().T @ Hx
    z = np.linalg.norm(X)**2
    x, y = np.linalg.svd(X, compute_uv=False); d = (x*y)**2
    P4 = P.reshape(4, 2, 4, 2)
    rho_w = np.einsum('iaib->ab', P4); rho_c = np.einsum('iaja->ij', P4)
    return z, d, np.trace(P).real, np.trace(P @ P).real, np.trace(rho_w @ rho_w).real, np.trace(rho_c @ rho_c).real
rows, tgt = [], {k: [] for k in ("trHH", "single", "pw", "pc")}
for _ in range(12):
    z, d, tr1, tr2, pw, pc = shapes(rc(4, 2))
    rows.append([z**4, z*z*d, d*d]); tgt["single"].append(tr2); tgt["pw"].append(pw); tgt["pc"].append(pc)
    tgt["trHH"].append(tr1 - z*z)
A = np.array(rows)
print("tr(H^dag H) - z^2 max residual:", np.abs(tgt["trHH"]).max())
for key in ("single", "pw", "pc"):
    coef, res, *_ = np.linalg.lstsq(A, np.array(tgt[key]), rcond=None)
    print(f"{key:7s}: (alpha, eta, kappa) = {np.round(coef, 8)}")
# d range and the if-and-only-if criterion by brute force
def quartic_min_at_rank1(al, et, ka):
    z = 1.0
    ds = np.unique(np.concatenate([np.linspace(0, 0.25, 2001), np.geomspace(1e-12, 0.25, 4001)]))
    v = al*z**4 + et*z*z*ds + ka*ds*ds
    return v.min() >= v[0] - 1e-300
bad = 0
for _ in range(4000):
    al, et, ka = rng.normal(size=3)
    if quartic_min_at_rank1(al, et, ka) != (et >= 0 and et + ka/4 >= 0):
        bad += 1
print("criterion 'eta>=0 and eta+kappa/4>=0' mismatches in 4000 random quartics:", bad)
c1, c2 = 0.7, 1.3
print("Li combination (c2-c1, 4c1, -4c1) =", (c2 - c1, 4*c1, -4*c1), "; eta+kappa/4 =", 4*c1 - c1)
# lower bound tr[(H^dag H)^2] <= (tr H^dag H)^2 on the linear field
Hs = [(lambda M: M + M.T)(rc(8, 8)) for _ in range(200)]
print("max tr[(HH)^2]/(tr HH)^2 on random linear H:", max(np.trace((h.conj().T @ h) @ (h.conj().T @ h)).real/np.trace(h.conj().T @ h).real**2 for h in Hs))

print("\n=== Prop 6.8: doublet splitting (full 32x32 matrices, Lambda = 1) ===")
w = 0.9
e_nu = np.zeros(8); e_nu[3*2 + 0] = 1       # lepton colour I=3 (e_4), right slot 0 (up)
Hv = w*np.outer(e_nu, e_nu).astype(complex)
lep = np.array([[0, 0.01, 0, 0], [0.01, 0, w, 0], [0, w, 0, 0.01], [0, 0, 0.01, 0]])
m_ = 0.01
pred = sorted([s*0.5*(w + r*np.sqrt(w*w + 4*m_*m_)) for s in (1, -1) for r in (1, -1)])
print("lepton block eigenvalues vs +-(w +- sqrt(w^2+4m^2))/2:", np.allclose(np.sort(np.linalg.eigvalsh(lep)), pred))
cases = {"heat kernel f=e^-u": (lambda m: np.exp(-m), lambda W: 1 - np.exp(-W)),
         "f=(1+u)e^-u":        (lambda m: np.exp(-m)*(3 + m), lambda W: 2 - (2 + W)*np.exp(-W))}
def density(phi, H, Ff):
    ev = np.linalg.eigvalsh(D_E(phi, H))
    return sum(Ff(e*e) for e in ev)/(4*np.pi**2)
def phi_of(p):   # 8 real params -> 2x2 complex
    return (p[:4] + 1j*p[4:]).reshape(2, 2)
for name, (Ff, intf) in cases.items():
    hstep = 1e-3
    Hes = np.zeros((8, 8))
    base = density(np.zeros((2, 2)), Hv, Ff)
    for i in range(8):
        for j in range(8):
            def val(si, sj):
                p = np.zeros(8); p[i] += si*hstep; p[j] += sj*hstep
                return density(phi_of(p), Hv, Ff)
            Hes[i, j] = (val(1, 1) - val(1, -1) - val(-1, 1) + val(-1, -1))/(4*hstep*hstep)
    # parameter order: Re phi00, Re phi01, Re phi10, Re phi11, Im ...  ; column 0 = up (R slot 0)
    up = [0, 2, 4, 6]; dn = [1, 3, 5, 7]
    cu = np.diag(Hes)[up]/2; cd = np.diag(Hes)[dn]/2
    off = Hes - np.diag(np.diag(Hes))
    print(f"{name}: c_up = {np.round(cu, 7)}, c_down = {np.round(cd, 7)}, max offdiag Hessian = {np.abs(off).max():.2e}")
    print(f"      c_up - c_down = {cu.mean() - cd.mean():.8f}  vs (1/pi^2) int_0^w^2 f = {intf(w*w)/np.pi**2:.8f}")
# Peccei-Quinn phase: spectrum invariant for arbitrary H and phi
phi = rc(2, 2); Hr = rc(8, 8); Hr = Hr + Hr.T
e1 = np.linalg.eigvalsh(D_E(phi, Hr)); e2 = np.linalg.eigvalsh(D_E(np.exp(0.7j)*phi, Hr))
print("PQ: spectrum of D_E(e^{ia} phi, H) = spectrum of D_E(phi, H) for generic H:", np.allclose(e1, e2))
