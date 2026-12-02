"""K3: input-dependency checks.
 (iii) gauge-Casimir ordering of the two 'colour-partner' signs;
 (iv)  family Krein signature theorem (random general P = K K^dag, non-commuting with W), family window, double trace,
       Higgs-mechanism lock in the family-graded window (vector masses), Newton-constant weight;
 (i)   EW pattern (PQ / k_d) under the three structures (numbers from k1).
"""
import sys, os, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from k_common import *
rng = np.random.default_rng(5)

print("(iii) quadratic Casimirs (normalised tr_fund T_a T_b = delta_ab/2), computed from explicit representations")
def gens_su(n):
    g = sun(n)   # anti-Hermitian, tr(g g) = -2 for off-diagonal ones; normalise to tr(T T) = 1/2 with T = i g / norm
    out = []
    for a in g:
        Tm = 1j*a
        Tm = Tm/np.sqrt(2*np.trace(Tm@Tm).real)
        out.append(Tm)
    return out
def casimir(rep_gens):
    C = sum(t@t for t in rep_gens)
    ev = np.linalg.eigvals(C).real
    return ev.mean(), ev.std()
T4 = gens_su(4); T2 = gens_su(2)
I4 = np.eye(4)
adj = lambda Ts: [np.array([[ 2*np.trace(Ts[c] @ (Ta@Ts[b] - Ts[b]@Ta)) for b in range(len(Ts))] for c in range(len(Ts))]) for Ta in Ts]
# Sym^2 and Lambda^2 of the 4 via projectors on 4x4
def sym_asym(Ts, n):
    Pm = np.zeros((n*n, n*n))
    for i in range(n):
        for j in range(n):
            Pm[i*n+j, j*n+i] = 1
    S = (np.eye(n*n) + Pm)/2; Aa = (np.eye(n*n) - Pm)/2
    def restrict(P):
        w, U = np.linalg.eigh(P); U = U[:, w > 0.5]
        return [U.conj().T @ (np.kron(t, np.eye(n)) + np.kron(np.eye(n), t)) @ U for t in Ts]
    return restrict(S), restrict(Aa)
S10, A6 = sym_asym(T4, 4)
C = {'1': 0.0, '4': casimir(T4)[0], '6': casimir(A6)[0], '10': casimir(S10)[0], '15': casimir(adj(T4))[0],
     '2': casimir(T2)[0], '3': casimir(adj(T2))[0]}
print("   SU(4): C(4) = %.4f  C(6) = %.4f  C(10) = %.4f  C(15) = %.4f ;  SU(2): C(2) = %.4f  C(3) = %.4f" % (C['4'], C['6'], C['10'], C['15'], C['2'], C['3']))
tot = {'(15,2,2)': C['15']+2*C['2'], '(1,2,2)': 2*C['2'], '(10,1,3)': C['10']+C['3'], '(6,1,1)': C['6']}
print("   total Casimirs:", {k: round(v, 4) for k, v in tot.items()})
print("   required: m^2(15,2,2) > m^2(1,2,2)  -> the HIGHER-Casimir multiplet heavier")
print("             m^2(6,1,1)  > m^2(10,1,3) -> the LOWER-Casimir multiplet heavier   => opposite Casimir orderings")
print("   any mechanism monotone in C2 with a common boundary mass (cutoff gauge loop +C2 g^2 Lambda^2; MS-bar gauge running")
print("   m^2 -> m^2 (1 + 6 g^2 C2 |t| / 16 pi^2)) gets exactly one of the two signs right.")
for sgn in (+1, -1):
    m15, m1 = sgn*(1 + 0.1*tot['(15,2,2)']), sgn*(1 + 0.1*tot['(1,2,2)'])
    m10, m6 = sgn*(1 + 0.1*tot['(10,1,3)']), sgn*(1 + 0.1*tot['(6,1,1)'])
    print(f"   common boundary m^2 sign {sgn:+d}: 15-vs-1 sign {'OK' if m15 > m1 else 'WRONG'}; sextet sign {'OK' if m6 > m10 else 'WRONG'}")

print("\n(iv) family Krein signature theorem: W = diag(1_{n+}, -1_{n-}); P = K K^dag >= 0 arbitrary (not commuting with W)")
print("     need tr(W P) > 0 (Majorana kinetic, Majorana a2 sign, PS-vector masses healthy) AND tr(W P^2) < 0 (Li sign)")
for (npos, nneg) in [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1), (3, 2)]:
    n = npos + nneg; W = np.diag([1.0]*npos + [-1.0]*nneg); hits = 0; N = 20000
    for _ in range(N):
        K = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        K = K * np.exp(rng.normal(size=(n, 1)))       # spread the scales
        P = K @ dag(K)
        if np.trace(W@P).real > 0 and np.trace(W@P@P).real < 0:
            hits += 1
    print(f"     (n+,n-) = ({npos},{nneg}), N_gen = {n}: fraction satisfying both = {hits/N:.4f}   (gauge kinetic tr W = {npos-nneg})")
print("     proof sketch: tr(WP^2) = tr(P_++^2) - tr(P_--^2) (cross blocks cancel); n+ = 1 => p > tr P_-- >= 0 => p^2 > tr(P_--)^2 >= tr(P_--^2).")
# window with hierarchical positive families
print("     window (P diagonal, positive eigenvalues a1 <= a2, negative b): sqrt(a1^2 + a2^2) < b < a1 + a2")
for (r1, r2) in [(1, 1), (0.5, 1), (0.1, 1), (0.01, 1)]:
    a1, a2 = r1**2, r2**2
    lo, hi = np.sqrt(a1*a1 + a2*a2), a1 + a2
    print(f"       r1 = {r1}, r2 = {r2}: r3 in ({np.sqrt(lo):.5f}, {np.sqrt(hi):.5f})  ->  M3/M2 in ({np.sqrt(lo)/r2:.5f}, {np.sqrt(hi)/r2:.5f})")

print("\n     double trace c (Tr D^2)^2 (unweighted) on the rank-one ray: quartic = 2 tr(WP^2) u^2 + 4 c (tr P)^2 u^2 -> bounded iff c > -tr(WP^2)/(2 (trP)^2)")
P = np.diag([1, 1, 1.3**2]); W = np.diag([1, 1, -1.0])
print(f"       P1 point r = (1,1,1.3): tr(WP) = {np.trace(W@P):.4f}, tr(WP^2) = {np.trace(W@P@P):.4f}, c_min = {-np.trace(W@P@P)/(2*np.trace(P)**2):.4f}")

print("\n     Higgs-mechanism lock in the family-graded window (P1 family DE, W = (+,+,-), K = diag(1,1,1.3)):")
sys.path.insert(0, os.path.join(HERE, '..', 'stage2'))
with contextlib.redirect_stdout(io.StringIO()):
    import p1_graded as pg
nf = 3
Gf = [pg.finitegen(a, pg.Z2, pg.Z2, nf) for a in pg.sun(4)] + [pg.finitegen(pg.Z4, a, pg.Z2, nf) for a in pg.sun(2)] + [pg.finitegen(pg.Z4, pg.Z2, a, nf) for a in pg.sun(2)]
def fam_vec(Wf, Kf, K0=0.0):
    eps = np.kron(np.eye(32), Wf)
    D = pg.DE(np.zeros((2, 2), complex), pg.composite(pg.cone_X(1.0, 0)), Kf, np.zeros((nf, nf), complex))
    Cm = [g@D - D@g for g in Gf]
    M = np.array([[np.trace(eps@Cm[a]@Cm[b]).real for b in range(len(Gf))] for a in range(len(Gf))])
    Kk = np.array([[-np.trace(eps@Gf[a]@Gf[b]).real for b in range(len(Gf))] for a in range(len(Gf))]) + K0*np.eye(len(Gf))
    mu = np.linalg.eigvals(np.linalg.solve((Kk+Kk.T)/2, (M+M.T)/2)).real
    return np.sort(mu[np.abs(mu) > 1e-9])
for lab, Wf, Kf in [("eps=1, K=1", np.eye(3), np.eye(3)), ("W=(+,+,-), K=(1,1,1.3) [window]", np.diag([1, 1, -1.0]), np.diag([1, 1, 1.3])),
                    ("W=(+,+,-), K=(1,1,1.5) [outside: Sigma ghost]", np.diag([1, 1, -1.0]), np.diag([1, 1, 1.5]))]:
    mu = fam_vec(Wf.astype(complex), Kf.astype(complex))
    print(f"       {lab}: {len(mu)} massive vectors, M^2 = {np.round(mu, 4)}")

print("\n     Newton-constant / cosmological weight: a2 curvature term prop. f2 Lambda^2 Tr(eps) (CCM eq. 3.46 with Tr 1 -> Tr eps)")
for s in [1, -0.5, -1]:
    print(f"       LIN (1,{s},1,{s}): Tr eps = {np.trace(grading((1, s, 1, s))).real:+.1f}  (= 2 x su(4) kinetic weight 8(1+s) = {8*(1+s):+.1f})")

print("\n(i) EW pattern at the Majorana stationary point (A = B = 1, m*^2 = 1/2; from k1):")
print("     spectral/induced : m_u^2 = -16 + 8/2 = -12, m_d^2 = -16  -> both tachyonic, DOWN lighter; quartic diagonal -> k_u,k_d != 0, PQ phase flat (axion)")
print("     LIN (1,s,1,s)    : m_u^2 = -(7+5s), m_d^2 = -8(1+s) -> up lighter iff s < -1/3; both tachyonic for -1 < s; tan^2 beta = (7+5s)/(8(1+s))")
for tb in [10, 50]:
    eps_ = None
    # solve (7+5s)/(8(1+s)) = tb^2 for s
    s = (7 - 8*tb**2)/(8*tb**2 - 5)
    print(f"        tan beta = {tb}: s = {s:.6f}, Higgs kinetic weight 8(1+s) = {8*(1+s):.2e}, canonical quartic ~ 8(1+s)/(8(1+s))^2 = {1/(8*(1+s)):.1f} (x spectral)")
print("     Krein-square     : m_u^2 = +16 - 8/2 = +12, m_d^2 = +16 -> both non-tachyonic, UP lighter; tuning the up doublet light gives k_d = 0 (PQ unbroken, m_b = 0)")
