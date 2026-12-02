"""rp5: referee checks for Section 8 (Lemma 8.1, Props 8.2, 8.3, Cor 8.4, Props 8.5, 8.6, Thm 8.7).

Independent method: exact resolvent of D_1^2 = (-i s_x d_x + s_y D(x))^2 on the line / half-line, with
D piecewise constant.  The Laplace transform of a boundary (interface) heat-trace term b(t) is
  int_0^inf e^{-st} b(t) dt = Tr[(D_1^2 + s)^{-1} - bulk]   (computed in closed form below).
Half line x<0 with B_S: (s_z (x) S) psi(0) = -psi(0); the D_1^2 domain adds Pi(psi' - s_z D psi)(0) = 0.
Two regions: psi continuous, psi'_+ - psi'_- = (s_z (x) (D_out - D_in)) psi(0).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy import integrate, special
from scipy.optimize import brentq

rng = np.random.default_rng(314)
def rc(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)

def Kmat(D, s):
    ev, V = np.linalg.eigh(D @ D)
    return V @ np.diag(np.sqrt(np.clip(ev, 0, None) + s)) @ V.conj().T
def halfline(D, S, s):
    """Laplace transform of the boundary term of Tr e^{-t D1^2} on x<0 with B_S."""
    n = D.shape[0]
    Kc = np.kron(I2, Kmat(D, s)); Ki = np.linalg.inv(Kc)
    Pi = (np.eye(2*n) - np.kron(sz, S))/2
    szD = np.kron(sz, D)
    B = (np.eye(2*n) - Pi) + Pi @ (Kc - szD)
    R = -(np.eye(2*n) - Pi) @ Ki/2 + Pi @ (np.eye(2*n)/2 + szD @ Ki/2)
    Z = np.linalg.solve(B, R)
    return np.trace(Z @ Ki/2).real
def tworegion(Din, Dout, s):
    n = Din.shape[0]
    Ki_, Ko_ = np.kron(I2, Kmat(Din, s)), np.kron(I2, Kmat(Dout, s))
    Kii, Koi = np.linalg.inv(Ki_), np.linalg.inv(Ko_)
    szd = np.kron(sz, Dout - Din)
    C = Ko_ + Ki_ + szd
    Z1 = -np.linalg.solve(C, (szd + Ko_) @ Kii/2 - np.eye(2*n)/2)
    W2 = -np.linalg.solve(C, (szd + Ki_) @ Koi/2 - np.eye(2*n)/2)
    return (np.trace(Z1 @ Kii/2) + np.trace(W2 @ Koi/2)).real

print("=== Lemma 8.1 ===")
# (a) Robin half-line formula of the paper (Kirsten): L[-1/4 + (1/2) e^{k^2 t} erfc(k sqrt t)] = (sqrt s - k)/(4 s (sqrt s + k))
for kap, s in ((0.7, 1.3), (-0.7, 1.3), (2.0, 0.5)):
    num = integrate.quad(lambda t: np.exp(-s*t)*(-0.25 + 0.5*special.erfcx(kap*np.sqrt(t))), 0, np.inf, limit=400)[0]
    print(f"Robin kappa={kap:+.1f}, s={s}: numerical Laplace {num:.10f}  vs (sqrt s-k)/(4s(sqrt s+k)) = {(np.sqrt(s)-kap)/(4*s*(np.sqrt(s)+kap)):.10f}")
# (b) one mode with B_S vs (1/2)[erfc(p mu sqrt t) - e^{-t mu^2}] whose transform is -p mu/(2 q^2 (q + p mu))
for mu in (0.6, -1.1):
    for p in (1, -1):
        for s in (0.4, 2.0):
            q = np.sqrt(s + mu*mu)
            lhs = halfline(np.array([[mu]], complex), np.array([[p]], complex), s)
            num = integrate.quad(lambda t: np.exp(-s*t)*0.5*(special.erfc(p*mu*np.sqrt(t)) - np.exp(-t*mu*mu)), 0, np.inf, limit=400)[0]
            print(f"one mode mu={mu:+.1f} p={p:+d} s={s}: resolvent {lhs:.10f} | Laplace of paper formula {num:.10f} | closed form {-p*mu/(2*q*q*(q + p*mu)):.10f}")

print("\n=== Prop 8.2: chiral bag B_1 ===")
D = rc(6, 6); D = D + D.conj().T
for s in (0.3, 1.7):
    mus = np.linalg.eigvalsh(D)
    pred = sum(1/s - 1/(s + m*m) for m in mus if True)/2      # sum over pairs (1 - e^{-t mu^2}) -> per eigenvalue 1/2
    print(f"s={s}: B_1 half-line transform {halfline(D, np.eye(6), s):.10f}  vs  sum_pairs L[1-e^(-t mu^2)] = {pred:.10f}")
# B_f formula for a Laplace-class cutoff f(u)=1/(1+u)^2 = int tau e^-tau e^{-tau u} dtau
fL = lambda u: 1/(1+u)**2
for m in (0.2, 1.5):
    Bdirect = integrate.quad(lambda u: np.sqrt(u)*(fL(u) - fL(u+m)), 0, np.inf, limit=400)[0]/special.gamma(1.5)
    Bsuper = integrate.quad(lambda tau: tau*np.exp(-tau)*tau**-1.5*(1 - np.exp(-tau*m)), 0, np.inf, limit=400)[0]
    h = 1e-3
    Bf = lambda mm: integrate.quad(lambda u: np.sqrt(u)*(fL(u) - fL(u+mm)), 0, np.inf, limit=400)[0]/special.gamma(1.5)
    B2 = (Bf(m+h) - 2*Bf(m) + Bf(m-h))/h**2
    fp = lambda u: -2/(1+u)**3
    B2f = integrate.quad(lambda u: u**-0.5*fp(u+m), 0, np.inf, limit=400)[0]/(2*special.gamma(1.5))
    print(f"m={m}: B_f direct {Bdirect:.8f} vs superposition {Bsuper:.8f};  B_f'' numeric {B2:.6f} vs formula {B2f:.6f}")

print("\n=== Prop 8.3: infinite-mass limit -> B_{sign P} (random odd D_in, odd invertible P) ===")
n = 4
gam = np.diag([1, 1, -1, -1]).astype(complex)
def rand_odd(n):
    X = rc(n//2, n//2)
    return np.block([[np.zeros((n//2, n//2)), X], [X.conj().T, np.zeros((n//2, n//2))]])
Din = rand_odd(n); P = rand_odd(n)
ev, V = np.linalg.eigh(P); sgnP = V @ np.diag(np.sign(ev)) @ V.conj().T
s = 0.9
ref = halfline(Din, sgnP, s) - halfline(0*Din, sgnP, s)
for Mv in (10, 30, 100, 300, 1000):
    o1 = tworegion(Din, Din + Mv*P, s) - tworegion(0*Din, Mv*P, s)
    o2 = tworegion(Din, Mv*P, s) - tworegion(0*Din, Mv*P, s)
    print(f"M={Mv:5d}: O1 D_in-dependence {o1:.10f} (M*err {Mv*(o1-ref):+.4f}) | O2 {o2:.10f} (M*err {Mv*(o2-ref):+.4f}) | half-line B_signP {ref:.10f}")

print("\n=== Cor 8.4 ===")
# (i) average of aligned / anti-aligned = chiral bag: per pair L[erfc(x)+erfc(-x)]/2 = L[1]; trivially erfc(x)+erfc(-x)=2
print("(i) erfc(x)+erfc(-x) = 2:", np.allclose(special.erfc(0.37) + special.erfc(-0.37), 2))
# (ii) first-order Josephson term without commutation: linear coefficient -Tr(S D)/(2 s^{3/2})
for s in (0.5, 2.0):
    e = 1e-5
    lin = (halfline(e*Din, sgnP, s) - halfline(-e*Din, sgnP, s))/(2*e)
    print(f"(ii) s={s}: linear coefficient {lin:.8f} vs -Tr(signP D)/(2 s^1.5) = {-np.trace(sgnP @ Din).real/(2*s**1.5):.8f}"
          f"   [D_in, signP] norm = {np.linalg.norm(Din @ sgnP - sgnP @ Din):.2f}")
# evenness in D_o
Dc = (Din + sgnP @ Din @ sgnP)/2; Do = (Din - sgnP @ Din @ sgnP)/2
print("(ii) interface term even in D_o:", np.isclose(halfline(Dc + Do, sgnP, 0.8), halfline(Dc - Do, sgnP, 0.8)))

# ---- finite geometry for the physical outsides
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
Pb = D_E(np.eye(2), np.zeros((8, 8)))
Pa = D_E(np.zeros((2, 2)), np.eye(8))
Rsl = np.concatenate([np.arange(16).reshape(4, 4)[:, 2:].ravel(), 16 + np.arange(16).reshape(4, 4)[:, 2:].ravel()])  # right slots
print("P_b^2 = 1:", np.allclose(Pb @ Pb, np.eye(32)), "; P_a^2 = projector on right slots:", np.allclose((Pa @ Pa)[np.ix_(Rsl, Rsl)], np.eye(16)))
Hs = rc(8, 8); Hs = Hs + Hs.T; Hs *= 0.3
S = rc(8, 8); S = S + S.T
u_, sv_, vh_ = np.linalg.svd(S)
Su = u_ @ u_.T.conj().T if False else None
# unitary symmetric S: Takagi S = W diag W^T -> W W^T
Wt = np.linalg.svd(Hs)[0]
Suni = Wt @ Wt.T   # unitary and symmetric
PS = D_E(np.zeros((2, 2)), Suni)
DinH = D_E(np.zeros((2, 2)), Hs)
sub = np.ix_(Rsl, Rsl)
for s in (0.6, 1.5):
    e = 1e-5
    lin = (halfline(e*DinH[sub], PS[sub], s) - halfline(-e*DinH[sub], PS[sub], s))/(2*e)
    pred = -np.real(np.trace(Suni.conj() @ Hs))/s**1.5
    print(f"(ii) P=D_E(0,S), S unitary symmetric, s={s}: linear coeff {lin:.8f} vs -Re Tr(Sbar H)/s^1.5 = {pred:.8f};"
          f" Tr(PD) = {np.trace(PS @ DinH).real:.6f} vs 2 Re Tr(Sbar H) = {2*np.real(np.trace(Suni.conj() @ Hs)):.6f}")
    linb = (halfline(e*DinH, Pb, s) - halfline(-e*DinH, Pb, s))/(2*e)
    print(f"(ii) bidoublet P_b: linear coefficient {linb:.2e} (paper: vanishes)")
# (iii) zero modes: anti-aligned pair -> 2 zero modes (large-t limit of erfc(-|x|) - e^{-t mu^2} -> 2)
print("(iii) erfc(-|mu| sqrt t) - e^{-t mu^2} at t=400, mu=1:", special.erfc(-20.0) - np.exp(-400.0))

# phase formula: one Majorana mode against unit Majorana outside at relative phase phi
print("\n=== Josephson phase formula (text after Cor 8.4) ===")
for mu, ph, s in ((0.8, 0.0, 1.0), (0.8, 1.1, 1.0), (1.3, 2.5, 0.7), (0.5, np.pi/2, 2.0)):
    Dm = mu*np.array([[0, np.exp(1j*ph)], [np.exp(-1j*ph), 0]])
    Sm = np.array([[0, 1], [1, 0]], complex)
    val = halfline(Dm, Sm, s) - halfline(0*Dm, Sm, s)
    q = np.sqrt(s + mu*mu)
    a = mu*mu*np.sin(ph)**2; b = mu*np.cos(ph)
    pred = (1 - b/q)/(s + a) - 1/q**2
    num = integrate.quad(lambda t: np.exp(-s*t)*(np.exp(-t*a)*special.erfc(np.sqrt(t)*b) - np.exp(-t*mu*mu)), 0, np.inf, limit=400)[0]
    print(f"mu={mu}, phi={ph:.3f}: resolvent {val:.10f} | Laplace of e^(-t mu^2 sin^2)erfc(sqrt t mu cos)-e^(-t mu^2): {num:.10f} / closed {pred:.10f}")
# minimal at phi = 0: h(c) = e^{-b^2(1-c^2)} erfc(b c) decreasing in c
tt, mu = 0.8, 1.2
cs = np.linspace(-1, 1, 401)
g = np.exp(-tt*mu*mu*(1 - cs*cs))*special.erfc(np.sqrt(tt)*mu*cs) - np.exp(-tt*mu*mu)
print("phase functional monotone decreasing in cos(phi):", np.all(np.diff(g) < 0))

print("\n=== Prop 8.5: flavour-blind unit outsides ===")
def Utot(U):
    Up = np.zeros((16, 16), complex)
    Lsl = np.arange(16).reshape(4, 4)[:, :2].ravel(); Rs = np.arange(16).reshape(4, 4)[:, 2:].ravel()
    Up[np.ix_(Lsl, Lsl)] = U; Up[np.ix_(Rs, Rs)] = U
    return np.block([[Up, np.zeros((16, 16))], [np.zeros((16, 16)), Up.conj()]])
Q, _ = np.linalg.qr(rc(8, 8)); U = Q
Ut = Utot(U)
Hr = rc(8, 8); Hr = Hr + Hr.T
print("U D_E(0,H) U^dag = D_E(0,U H U^T):", np.allclose(Ut @ D_E(np.zeros((2, 2)), Hr) @ Ut.conj().T, D_E(np.zeros((2, 2)), U @ Hr @ U.T)))
print("fixes P_b:", np.allclose(Ut @ Pb @ Ut.conj().T, Pb), "; maps P_a to D_E(0,UU^T):", np.allclose(Ut @ Pa @ Ut.conj().T, D_E(np.zeros((2, 2)), U @ U.T)))
Oq, _ = np.linalg.qr(rng.normal(size=(8, 8)))
print("O(8) fixes P_a:", np.allclose(Utot(Oq) @ Pa @ Utot(Oq).conj().T, Pa))
gF = np.diag(np.concatenate([np.tile([1, 1, -1, -1], 4), np.tile([-1, -1, 1, 1], 4)])).astype(complex)
print("commutes with gamma_F:", np.allclose(Ut @ gF, gF @ Ut))
def Jc(X):
    return np.block([[X[16:, 16:].conj(), X[16:, :16].conj()], [X[:16, 16:].conj(), X[:16, :16].conj()]])
print("commutes with J_F:", np.allclose(Jc(Ut), Ut))
for Mv in (5.0, 50.0):
    wa = tworegion(D_E(np.zeros((2, 2)), 0.4*Hr), D_E(np.zeros((2, 2)), 0.4*Hr) + Mv*Pb, 0.8)
    wb = tworegion(D_E(np.zeros((2, 2)), 0.4*U @ Hr @ U.T), D_E(np.zeros((2, 2)), 0.4*U @ Hr @ U.T) + Mv*Pb, 0.8)
    print(f"W_Pb(H) = W_Pb(UHU^T) at M={Mv}:", np.isclose(wa, wb))

print("\n=== Prop 8.6: bidoublet outside ===")
for s in (0.5, 1.7):
    Hh = 0.6*(rc(8, 8)); Hh = Hh + Hh.T
    sig = np.linalg.svd(Hh, compute_uv=False)
    lhs = halfline(D_E(np.zeros((2, 2)), Hh), Pb, s) - halfline(0*Pb, Pb, s)
    pred = sum(1/(np.sqrt(s)*np.sqrt(sg*sg + s)) - 1/(sg*sg + s) for sg in sig)
    print(f"s={s}: half-line B_Pb transform (generic non-diagonal H) {lhs:.10f}  vs sum_k [1/(sqrt s q_k) - 1/q_k^2] = {pred:.10f}")
    for Mv in (10, 100, 1000):
        o1 = tworegion(D_E(np.zeros((2, 2)), Hh), D_E(np.zeros((2, 2)), Hh) + Mv*Pb, s) - tworegion(0*Pb, Mv*Pb, s)
        o2 = tworegion(D_E(np.zeros((2, 2)), Hh), Mv*Pb, s) - tworegion(0*Pb, Mv*Pb, s)
        print(f"     M={Mv:5d}: O1 {o1:.10f} (M*err {Mv*(o1-pred):+.4f})   O2 {o2:.10f} (err {o2-pred:+.2e})")
# compressed determinants for one block
sgm, s = 0.9, 1.3
Db = np.zeros((4, 4)); Db[1, 3] = Db[3, 1] = sgm            # (pL, pR, aL, aR)
Pbb = np.zeros((4, 4)); Pbb[0, 1] = Pbb[1, 0] = Pbb[2, 3] = Pbb[3, 2] = 1
ev, V = np.linalg.eigh(Pbb); Vp = V[:, ev > 0]; Vm = V[:, ev < 0]
Kb = Kmat(Db.astype(complex), s)
q = np.sqrt(sgm*sgm + s)
print("det Pi+(K+D)Pi+ =", np.round(np.linalg.det(Vp.T @ (Kb + Db) @ Vp).real, 10), "; det Pi-(K-D)Pi- =", np.round(np.linalg.det(Vm.T @ (Kb - Db) @ Vm).real, 10),
      "; 1/2 sqrt s (sqrt s + q) =", np.round(0.5*np.sqrt(s)*(np.sqrt(s) + q), 10), "; det K =", np.round(np.linalg.det(Kb).real, 10), "vs s q^2 =", np.round(s*q*q, 10))
# the log-derivative formula vs the block resolvent
def logdet_formula(Dm, Pm_, s):
    ev, V = np.linalg.eigh(Pm_); Vp = V[:, ev > 0]; Vm = V[:, ev < 0]
    def L(ss):
        Kx = Kmat(Dm, ss)
        return np.log(np.linalg.det(Vp.conj().T @ (Kx + Dm) @ Vp).real) + np.log(np.linalg.det(Vm.conj().T @ (Kx - Dm) @ Vm).real) - np.log(np.linalg.det(Kx).real)
    h = 1e-5
    return (L(s + h) - L(s - h))/(2*h)
print("TwoRegion log-det formula vs resolvent (block):", logdet_formula(Db.astype(complex), Pbb.astype(complex), s),
      halfline(Db.astype(complex), Pbb.astype(complex), s) - halfline(0*Db.astype(complex), Pbb.astype(complex), s),
      " closed:", 1/(np.sqrt(s)*q) - 1/q**2)
print("   log-det formula at sigma=0 (its D-independent part):", logdet_formula(0*Db.astype(complex), Pbb.astype(complex), s))
# inverse Laplace: L[e^{-a t/2} I0(a t/2)] = 1/sqrt(s(s+a))
a, s = 0.9, 1.3
num = integrate.quad(lambda t: np.exp(-s*t)*special.ive(0, a*t/2), 0, np.inf, limit=400)[0]
print("L[e^{-at/2} I0(at/2)] numeric", num, " vs 1/sqrt(s(s+a))", 1/np.sqrt(s*(s + a)))

phi = lambda x: special.ive(0, x/2) - np.exp(-x)
def d2(x, h=1e-3): return (phi(x+h) - 2*phi(x) + phi(x-h))/h**2
xs = np.linspace(1e-3, 60, 60001)
d2v = np.array([d2(x) for x in xs])
sc = np.nonzero(np.diff(np.sign(d2v)))[0]
xstar = brentq(d2, 3.0, 4.5)
print(f"phi(0) = {phi(0.0)}, phi''(0+) ~ {d2(1e-3):.5f} (series -5/8), sign changes of phi'' on (0,60]: {[round(xs[i], 3) for i in sc]}, x* = {xstar:.6f}")
# subadditivity phi(a+b) <= phi(a)+phi(b) on a large grid
A_ = np.linspace(0, 80, 401)
worst = max(phi(a_ + b_) - phi(a_) - phi(b_) for a_ in A_ for b_ in A_)
print(f"max over grid of phi(a+b)-phi(a)-phi(b): {worst:.3e} (<=0 means subadditive)")
# Schur-concavity example inside the region
for tot in (0.5, 3.0, 3.8):
    samples = [rng.dirichlet(np.ones(8))*tot for _ in range(200)]
    print(f"total {tot}: min_k sum phi(x_k) - phi(total) over random spectra = {min(sum(phi(x) for x in smp) - phi(tot) for smp in samples):.3e} (>=0)")
