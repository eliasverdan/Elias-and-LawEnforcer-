# vacuum_referee_checks.py -- adversarial referee of vacuum_report.txt (exploratory, 27 Sep 2026)
# Independent re-derivations; written from scratch (does not import the proposer's scripts).
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import sympy as sp
from scipy.optimize import fsolve, brentq
from scipy.linalg import expm, null_space

def say(*a):
    print(*a, flush=True)

say("=" * 100)
say("A. F8 + Lambda Minkowski: symbolic, independent")
s5, s3, L, N8 = sp.symbols('s5 s3 Lam N8', real=True)
U = -20*sp.exp(-7*s5-3*s3) - 6*sp.exp(-5*s5-5*s3) + 2*L*sp.exp(-5*s5-3*s3) + N8*sp.exp(-15*s5-9*s3)
# vacuum at a = 1: s5 = 0; unknowns s3, Lam, N8
eqs = [sp.diff(U, s5), sp.diff(U, s3), U]
sub = {s5: 0}
sol = sp.nsolve([e.subs(sub) for e in eqs], [s3, L, N8], [-0.35, 7, 1])
s3v, Lv, N8v = [float(x) for x in sol]
say("  a/b = %.10f (sqrt2 = %.10f), Lam a^2 = %.6f, N8 = %.6f" % (math.exp(-s3v), math.sqrt(2), Lv, N8v))
H = sp.hessian(U, (s5, s3)).subs({s5: 0, s3: s3v, L: Lv, N8: N8v})
H = np.array(H, dtype=float) * math.exp(3*s3v)   # U_ref = e^{5s5+3s3} U
nv = np.array([5., 3.]); K = np.diag(nv) + 0.5*np.outer(nv, nv)
ev = np.sort(np.linalg.eigvals(np.linalg.solve(K, H)).real) / 2
say("  m^2 a^2 = %s  (proposer: -8.0, +11.2)" % np.round(ev, 5))
# concavity lemma along 5 ds5 + 3 ds3 = 0
t = sp.symbols('t', real=True)
f = (-20*sp.exp(-2*s5) - 6*sp.exp(-2*s3)).subs({s5: 3*t, s3: -5*t})
say("  d^2/dt^2 of curvature factor at t=0: %s (<0 => relative-mode tachyon for volume-only sources)" % sp.diff(f, t, 2).subs(t, 0))

say("=" * 100)
say("B. curvature-squared Minkowski points (independent sympy)")
A, B, al, Lm = sp.symbols('A B alpha Lam', real=True)
def sph(n, X):  # unit-radius sphere scaled by X = 1/r^2: R, Ric^2, Riem^2
    return n*(n-1)*X, n*(n-1)**2*X**2, 2*n*(n-1)*X**2
R5, Ric5, Rm5 = sph(5, A); R3, Ric3, Rm3 = sph(3, B)
R = R5 + R3; Ric2 = Ric5 + Ric3; Riem2 = Rm5 + Rm3
GB = sp.expand(R**2 - 4*Ric2 + Riem2)
a4 = sp.expand(sp.Rational(5, 4)*R**2 - 2*Ric2 - sp.Rational(7, 4)*Riem2)
say("  E4 = %s ; a4 shape = %s" % (GB, a4))
# 4D check of the Dirac a4 shape: on 4D, 5/4R^2-2Ric^2-7/4Riem^2 in terms of C^2 and E4
Rs, Rc, Rr = sp.symbols('R Ric2 Riem2')
C2_4 = Rr - 2*Rc + Rs**2/3; E4_4 = Rs**2 - 4*Rc + Rr
x, y, z = sp.symbols('x y z')
solc = sp.solve(sp.Poly(sp.expand(x*C2_4 + y*E4_4 + z*Rs**2 - (sp.Rational(5,4)*Rs**2 - 2*Rc - sp.Rational(7,4)*Rr)), Rs, Rc, Rr).coeffs(), [x, y, z])
say("  4D: a4 shape = %s C^2 + %s E4 + %s R^2  (times 1/360 per 4 comps -> -18C^2+11E4 up to normalisation)" % (solc[x], solc[y], solc[z]))
for name, I, cross in (('Ric2', Ric2, 0), ('Riem2', Riem2, 0), ('GB', GB, 2), ('a4', a4, sp.Rational(5, 2))):
    P = -R + 2*Lm - al*I
    so = sp.solve([sp.diff(P, A), sp.diff(P, B)], [A, B], dict=True)[0]
    Av, Bv = so[A].subs(al, -1), so[B].subs(al, -1)
    Hs = np.array(sp.hessian(P, (A, B)).subs(so).subs(al, -1), dtype=float)
    planck = 1 + cross*(-1)*float(R.subs({A: Av, B: Bv}))
    say("  %-5s alpha<0: A|al| = %s, B|al| = %s, a/b = sqrt(B/A) = %.6f, Hess eig %s, Planck %.3f"
        % (name, Av, Bv, math.sqrt(float(Bv/Av)), np.round(np.linalg.eigvalsh(Hs), 2), planck))
    # also try alpha > 0
    Ap, Bp = so[A].subs(al, 1), so[B].subs(al, 1)
    say("        alpha>0: A = %s, B = %s -> %s" % (Ap, Bp, 'vacuum' if (Ap > 0 and Bp > 0) else 'no vacuum (negative radius^2)'))

say("=" * 100)
say("C. Casimir: zeta(-2) of the scalar Laplacian on S^5(1) x S^3(1/rho), rho = 1.3, from the exact heat trace")
rho = 1.3; c = 4 + rho**2; Cn = math.pi/(96*rho**3)
c2 = Cn*(0.75*c**6/720 - 0.5*c**5/120)
say("  zeta(-2) = 2 c_2 = %.4f (proposer 0.3128); nonzero => ln(mu) dependence" % (2*c2))
# brute check of the heat trace formula at t = 0.05
tt = 0.05
s5sum = sum((l+1)*(l+2)**2*(l+3)/12*math.exp(-tt*l*(l+4)) for l in range(0, 400))
s3sum = sum((k+1)**2*math.exp(-tt*rho**2*k*(k+2)) for k in range(0, 400))
approx = Cn*math.exp(c*tt)*(0.75*tt**-4 - 0.5*tt**-3)
say("  heat trace at t=0.05: exact sum %.8e vs closed form %.8e" % (s5sum*s3sum, approx))

say("=" * 100)
say("D. alpha_s band from d ln r")
a3Z = 1/0.1180
for d in (0.01, 0.05, 0.10):
    lo, hi = a3Z - 56.4*d, a3Z + 56.4*d
    say("  %3.0f %%: alpha_s in [%.4f, %.4f]" % (d*100, 1/hi, 1/lo))
for Ma in (0.85, 2.83):
    say("  M12 a = %.2f -> g4^2 = 6 rho^3/(pi^5 (M12 a)^10) = %.3e (rho = 1.327)" % (Ma, 6*1.327**3/(math.pi**5*Ma**10)))
for k in (1, 3, 5, 7):
    Ma = 0.85*k**0.1
    say("  Hopf Z_%d: M12 a = %.3f, Hopf loop M12 2 pi a/k = %.3f, injectivity M12 pi a/k = %.3f" % (k, Ma, 2*math.pi*Ma/k, math.pi*Ma/k))

say("=" * 100)
say("E. One-loop G3221 self-consistency (independent fsolve formulation)")
MZ = 91.1876; aem, s2, asz = 127.951, 0.23122, 0.1180; Mb = 2.435e18
a1Z, a2Z, a3Z = 0.6*aem*(1-s2), aem*s2, 1/asz
lnMZ = math.log(MZ)
def solve(bL, bR, bBL, e1=0., e2=0., b3=-7., guess=(40.7, 40.9, 17.)):
    def F(v):
        xa, xb, xr = v
        a3a = a3Z + 7/(2*math.pi)*(xa-lnMZ)  # b3 = -7 below and above (no coloured light scalars)
        if b3 != -7.:
            a3a = a3Z + 7/(2*math.pi)*(xr-lnMZ) - b3/(2*math.pi)*(xa-xr)
        aLb = a2Z + (19/6)/(2*math.pi)*(xr-lnMZ) - bL/(2*math.pi)*(xb-xr)
        f1 = a3a - (2*math.pi/3)*(Mb*math.exp(-xa))**2
        f2 = aLb - math.pi*(Mb*math.exp(-xb))**2
        aRm = aLb*(1+e2) + bR/(2*math.pi)*(xb-xr)
        aBLm = a3a*(1+e1) + bBL/(2*math.pi)*(xa-xr)
        f3 = a1Z - 4.1/(2*math.pi)*(xr-lnMZ) - (0.6*aRm + 0.4*aBLm)
        return [f1, f2, f3]
    v, info, ier, msg = fsolve(F, guess, full_output=True)
    return v, ier, max(abs(np.array(F(v))))
for name, b in (('minimal LR  (Phi + Delta_R)', (-3, -7/3, 11/2)), ('parity LR (+Delta_L)', (-7/3, -7/3, 7))):
    v, ier, res = solve(*b)
    say("  %-28s 1/a = %.3e, 1/b = %.3e, m_R = %.3e GeV, a/b = %.4f (ier %d, res %.1e)"
        % (name, math.exp(v[0]), math.exp(v[1]), math.exp(v[2]), math.exp(v[1]-v[0]), ier, res))
say("  sensitivity of m_R (minimal LR) to e1, e2:")
for e1, e2 in ((0.1, 0.1), (-0.1, -0.1), (0.01, 0), (0, 0.01), (-0.01, 0), (0, -0.01)):
    v, ier, res = solve(-3, -7/3, 11/2, e1, e2)
    say("    e1 %+.2f e2 %+.2f: m_R = %.2e (ier %d)" % (e1, e2, math.exp(v[2]), ier))
# consistency: alphaR vs alphaL at m_R for minimal LR (is g_R != g_L at m_R?)
v, _, _ = solve(-3, -7/3, 11/2)
xa, xb, xr = v
aLb = a2Z + (19/6)/(2*math.pi)*(xr-lnMZ) - (-3)/(2*math.pi)*(xb-xr)
aRm = aLb + (-7/3)/(2*math.pi)*(xb-xr); aLm = a2Z + (19/6)/(2*math.pi)*(xr-lnMZ)
say("  minimal LR at m_R: alphaL^-1 = %.3f, alphaR^-1 = %.3f (differ: matching alphaL=alphaR at m_R would be wrong here)" % (aLm, aRm))
# seesaw
for MN in (2.2e7, 5.1e6, 1.6e11):
    say("  type I, y = 0.5 (m_D = 87 GeV): m_nu = %.2e eV at M_N = %.1e; y needed for 0.05 eV: %.1e"
        % (87.**2/MN*1e9, MN, math.sqrt(0.05e-9*MN)/174.))

say("=" * 100)
say("F. Spin lift of the Hopf Z3 (z -> w z on C^3 = R^6) on Spin(6) spinors = Killing spinors of S^5")
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex); I2 = np.eye(2)
def kron(*m):
    out = np.eye(1)
    for x in m: out = np.kron(out, x)
    return out
G = [kron(sx, I2, I2), kron(sy, I2, I2), kron(sz, sx, I2), kron(sz, sy, I2), kron(sz, sz, sx), kron(sz, sz, sy)]
for i in range(6):
    for j in range(6):
        assert np.allclose(G[i]@G[j] + G[j]@G[i], 2*(i == j)*np.eye(8))
chi = (-1j)**3 * G[0]@G[1]@G[2]@G[3]@G[4]@G[5]
th = 2*math.pi/3
Lift = expm(th/2*(G[0]@G[1] + G[2]@G[3] + G[4]@G[5]))
for sign, name in ((1, 'L'), (-1, '-L')):
    M = sign*Lift
    order = next(k for k in range(1, 13) if np.allclose(np.linalg.matrix_power(M, k), np.eye(8)))
    for ch in (1, -1):
        P = (np.eye(8) + ch*chi)/2
        Q = null_space(np.eye(8) - P)  # basis of chirality subspace
        Q = np.linalg.svd(P)[0][:, :4]
        evs = np.linalg.eigvals(Q.conj().T @ M @ Q)
        ang = np.sort(np.round(np.angle(evs)/(2*math.pi/3), 6) % 3)
        inv = sum(abs(e-1) < 1e-9 for e in evs)
        say("  lift %-2s (order %d), chirality %+d: eigen-phases (units of 2pi/3) %s ; invariant Killing spinors: %d of 4"
            % (name, order, ch, ang, inv))
say("  => on S^5/Z3 only 1 of the 4 SU(4) Killing spinors descends: the lepton line. Quarks (3 of 4) do not.")
say("     With a flat-line-bundle twist chi = w^c: exactly the 3 quark components of one chirality descend (6 of 16 max).")
# family 16 = (4,2,1)+(4bar,1,2), untwisted and twisted
for c_ in (0, 1, 2):
    tw = np.exp(2j*math.pi*c_/3)
    cnt = 0
    for ch, mult in ((1, 2), (-1, 2)):
        P = (np.eye(8) + ch*chi)/2; Q = np.linalg.svd(P)[0][:, :4]
        evs = np.linalg.eigvals(Q.conj().T @ (-Lift) @ Q)*tw
        cnt += mult*sum(abs(e-1) < 1e-9 for e in evs)
    say("  16 = (4,2,1)+(4bar,1,2) in a flat bundle with character w^%d: %d of 16 states descend" % (c_, cnt))

say("=" * 100)
say("G. Normaliser check: SU(3) x SU(2)_L-invariant metrics on S^5 x S^3 are U(1)_{B-L} (Hopf) invariant")
# su(3) Gell-Mann basis
lam = np.zeros((8, 3, 3), complex)
lam[0][0, 1] = lam[0][1, 0] = 1
lam[1][0, 1] = -1j; lam[1][1, 0] = 1j
lam[2][0, 0] = 1; lam[2][1, 1] = -1
lam[3][0, 2] = lam[3][2, 0] = 1
lam[4][0, 2] = -1j; lam[4][2, 0] = 1j
lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2] = -1j; lam[6][2, 1] = 1j
lam[7] = np.diag([1, 1, -2])/math.sqrt(3)
Tg = [1j*l/2 for l in lam]  # anti-Hermitian generators
def coords(X):
    return np.array([np.real(np.trace(X @ (1j*l).conj().T))/2 for l in lam])  # X = sum x_a (i lam_a)/... use projection
# isotropy of e3 = (0,0,1): su(2) on the first two coordinates -> generators lam1, lam2, lam3 (indices 0,1,2)
h = [0, 1, 2]; m = [3, 4, 5, 6, 7]
def ad(X, idx):  # matrix of ad_X on span{i lam_a, a in idx}
    Mt = np.zeros((len(idx), len(idx)))
    for j, b in enumerate(idx):
        Yb = 1j*lam[b]
        Z = X @ Yb - Yb @ X
        cz = np.array([np.real(np.trace(Z @ (1j*lam[a]).conj().T))/2 for a in range(8)])
        for i, a in enumerate(idx):
            Mt[i, j] = cz[a]
    return Mt
# tangent space: m (5) + su(2)_L directions of S^3 (3, trivial under H)
dimT = 8
def adT(X):
    Mt = np.zeros((dimT, dimT)); Mt[:5, :5] = ad(X, m); return Mt
# invariant symmetric bilinear forms: g symmetric with ad^T g + g ad = 0 for all H generators
basis = []
for i in range(dimT):
    for j in range(i, dimT):
        E = np.zeros((dimT, dimT)); E[i, j] = E[j, i] = 1; basis.append(E)
rows = []
for a in h:
    Xa = 1j*lam[a]; Ma = adT(Xa)
    rows.append(np.array([(Ma.T @ E + E @ Ma).ravel() for E in basis]).T)
Amat = np.vstack(rows)
ns = null_space(Amat)
say("  dimension of H-invariant symmetric forms on T = m + R^3: %d (proposer: 11)" % ns.shape[1])
# U(1) normaliser: diag(e^{i phi}, e^{i phi}, e^{-2 i phi}) generator = i*sqrt3*lam8 direction
Xu = 1j*lam[7]; Mu = adT(Xu)
viol = 0.
for k in range(ns.shape[1]):
    g = sum(ns[i, k]*basis[i] for i in range(len(basis)))
    viol = max(viol, np.max(np.abs(Mu.T @ g + g @ Mu)))
say("  max violation of U(1)-invariance over the invariant family: %.2e (0 => every such metric is U(1)-invariant)" % viol)
say("  [check U(1) is the Hopf/B-L circle: lam8 commutes with su(2) block: %s]" %
    all(np.allclose(lam[7]@lam[a]-lam[a]@lam[7], 0) for a in h))

say("=" * 100)
say("H. Triality projections of SU(4) irreps by diag(w,w,w,1) (weights)")
w = np.exp(2j*math.pi/3)
W = np.diag([w, w, w, 1])
def rep_count(dimlist_eigs):
    return sum(abs(e-1) < 1e-9 for e in dimlist_eigs)
e4 = np.diag(W)
e6 = [e4[i]*e4[j] for i in range(4) for j in range(i+1, 4)]
e10 = [e4[i]*e4[j] for i in range(4) for j in range(i, 4)]
e15 = [e4[i]*np.conj(e4[j]) for i in range(4) for j in range(4)]  # 16 = 15 + 1
say("  invariant components: 4: %d, 6: %d, 10: %d, 15: %d" % (rep_count(e4), rep_count(e6), rep_count(e10), rep_count(e15)-1))
say("done")
