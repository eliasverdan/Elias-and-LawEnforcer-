"""K1: what one R-sector sign flips, under the three ways reading A's Krein structure can enter a bosonic functional.

Structures (all on P1's one-family 32-dim H_F, Euclidean D_E Hermitian, J-real, odd):
  LIN(w)   : linear sector weight  Tr(eps F(D_E^2)), eps = sum w_s P_s   (P1's graded trace; R-flip = w = (1,s,1,s))
  BIL(beta): bilinear Krein trace form <A,B> = Re Tr(beta A^dag beta B) on fluctuations (CLE-type; reading A beta_eff = chi_+)
             + Krein-square potential Tr((D^x D)^k) = Tr(D_L^{2k}),  D_L = chi_- D_E  (the formal Lorentzian spectral action)
  IND      : fermion-induced, Feynman-i-eps / Wick-rotated: majorant  Tr(dD_L^dag dD_L) = Tr(dD_E^2),  Tr F(D_L^dag D_L) = Tr F(D_E^2)
For each: Majorana a2 (cone, prop. z^2), Majorana a4 cone shape (alpha,eta,kappa) in (z^4, z^2 d, d^2), bidoublet a2, Higgs quartic,
up/down portal at the nu_R slot, gauge kinetic su(4)/su(2)_L/su(2)_R, Majorana (Sigma) kinetic, bidoublet kinetic,
and the SIGN of the massive-vector M^2 at the nu_R vacuum (vector mass term = scalar kinetic form on gauge directions).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from k_common import *
rng = np.random.default_rng(11)
from fractions import Fraction
def fr(v, den=64): return str(Fraction(float(v)).limit_denominator(den))

# ---------------- consistency checks against P1 / corpus ----------------
phi0 = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); X0 = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))
D0 = DE(phi0, composite(X0))
print("CHECK D_E Hermitian:", np.allclose(D0, dag(D0)), "| odd (gamma_F D = -D gamma_F):", np.allclose(GAMMA_F @ D0, -D0 @ GAMMA_F),
      "| J-real (J D J^-1 = D):", np.allclose(J_conj(D0), D0))
DL0 = DL_from_DE(D0)
print("CHECK D_L = chi_- D_E Krein-selfadjoint wrt chi_- (chi_- D_L^dag chi_- = D_L):", np.allclose(CHI_M @ dag(DL0) @ CHI_M, DL0),
      "| wrt chi_+:", np.allclose(CHI_P @ dag(DL0) @ CHI_P, DL0), "| J-real:", np.allclose(J_conj(DL0), DL0))
Dd = DE(phi0, 0*composite(X0)); Dm = DE(0*phi0, composite(X0))
print("CHECK D_L Dirac block anti-Hermitian:", np.allclose(dag(CHI_M @ Dd), -(CHI_M @ Dd)), "| Majorana block Hermitian:", np.allclose(dag(CHI_M @ Dm), CHI_M @ Dm))
print("CHECK majorant identity D_L^dag D_L = D_E^2:", np.allclose(dag(DL0) @ DL0, D0 @ D0))
print("CHECK beta_eff = gamma_F chi_- = chi_+ :", np.allclose(GAMMA_F @ CHI_M, CHI_P))
print("CHECK J chi_- J^-1 = chi_-:", np.allclose(J_conj(CHI_M), CHI_M), "| J chi_+ J^-1 = -chi_+:", np.allclose(J_conj(CHI_P), -CHI_P))
# Tr D_L^4 expansion identity with the Majorana only on R slots
lhs = np.trace(np.linalg.matrix_power(DL0, 4)).real
rhs = (np.trace(np.linalg.matrix_power(Dm, 4)) + np.trace(np.linalg.matrix_power(Dd, 4)) - 4*np.trace(Dm@Dm@Dd@Dd) + 2*np.trace(Dm@Dd@Dm@Dd)).real
print("CHECK Tr D_L^4 = Tr Dm^4 + Tr Dd^4 - 4Tr(Dm^2Dd^2) + 2Tr(DmDdDmDd): %.10f vs %.10f ; Tr(DmDdDmDd) = %.2e" % (lhs, rhs, abs(np.trace(Dm@Dd@Dm@Dd))))
print("CHECK Tr D_L^2 = Tr Dm^2 - Tr Dd^2:", np.isclose(np.trace(DL0@DL0).real, (np.trace(Dm@Dm) - np.trace(Dd@Dd)).real))

# ---------------- generic evaluators ----------------
def tr(A): return np.trace(A).real
def pot_lin(W):
    return (lambda D: tr(W @ D @ D)), (lambda D: tr(W @ np.linalg.matrix_power(D, 4)))
def pot_KS():
    return (lambda D: tr(np.linalg.matrix_power(CHI_M @ D, 2))), (lambda D: tr(np.linalg.matrix_power(CHI_M @ D, 4)))
def kin_lin(W): return lambda A, B: tr(W @ A @ B)
def kin_bil(beta): return lambda A, B: np.real(np.trace(beta @ dag(A) @ beta @ B))
def gkin_lin(W): return lambda Ta, Tb: -tr(W @ Ta @ Tb)
def gkin_bil(beta): return lambda Ta, Tb: np.real(np.trace(beta @ dag(Ta) @ beta @ Tb))

Hdir = np.zeros((8, 8), complex); Hdir[NU_R, NU_R] = 1
Hoff = np.zeros((8, 8), complex); Hoff[1, NU_R] = Hoff[NU_R, 1] = 1
phid = np.zeros((2, 2), complex); phid[0, 0] = 1
phidn = np.zeros((2, 2), complex); phidn[1, 1] = 1
Z22 = np.zeros((2, 2), complex)

def portal(V4):
    """O(phi^2) coefficient of the mixed quartic at the nu_R slot (w=1): up-type (phi[:,0]) and down-type (phi[:,1]) diagonal"""
    H = Hnu(1.0); t = 1e-3
    def f(p): return V4(DE(p, H)) - V4(DE(p, 0*H)) - V4(DE(0*p, H))
    out = []
    for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        m = np.zeros((2, 2), complex); m[i, j] = 1
        out.append(f(t*m)/(t*t))
    return out  # [phi00 (nu/u, up col), phi10 (up col), phi01 (down col), phi11 (down col)]

def vector_masses(kin, gkin, D, K0=0.0):
    """generalised eigenvalues of M v = mu (K + K0 1) v, M_ab = kin([T_a,D],[T_b,D]), K_ab = gkin(T_a,T_b)"""
    n = len(GALL)
    M = np.array([[kin(GALL[a] @ D - D @ GALL[a], GALL[b] @ D - D @ GALL[b]) for b in range(n)] for a in range(n)])
    K = np.array([[gkin(GALL[a], GALL[b]) for b in range(n)] for a in range(n)]) + K0*np.eye(n)
    M = (M + M.T)/2; K = (K + K.T)/2
    mu = np.linalg.eigvals(np.linalg.solve(K, M)) if abs(np.linalg.det(K)) > 1e-12 else None
    return M, K, mu

def report(name, V2, V4, kin, gkin, K0=0.0, verbose=True):
    a2M, r1 = fit_quad_shape(lambda x, y: V2(DE(Z22, composite(cone_X(x, y)))), rng)
    shp, r2 = fit_shape(lambda x, y: V4(DE(Z22, composite(cone_X(x, y)))), rng)
    a2H = V2(DE(phid, 0*Hdir)); hq = V4(DE(phid, 0*Hdir))
    pu = portal(V4)
    gk = [np.mean([gkin(t, t) for t in G]) for G in (G4, GL, GR)]
    kS = [kin(DE(Z22, Hdir), DE(Z22, Hdir)), kin(DE(Z22, Hoff), DE(Z22, Hoff))]
    kB = kin(DE(phid, 0*Hdir), DE(phid, 0*Hdir))
    M, K, mu = vector_masses(kin, gkin, DE(Z22, Hnu(1.0)), K0)
    Md, Kd, mud = vector_masses(kin, gkin, DE(phid*0.3, 0*Hdir), K0)
    res = dict(a2M=a2M, shape=shp, a2H=a2H, hq=hq, portal=pu, gk=gk, kS=kS, kB=kB, mu=mu, mud=mud)
    if verbose:
        print(f"\n== {name} ==")
        print(f"  Majorana a2 Tr(.D^2) on cone = {a2M:+.4f} z^2 (resid {r1:.0e}); Majorana a4 shape (alpha,eta,kappa) = ({fr(shp[0])},{fr(shp[1])},{fr(shp[2])}) (resid {r2:.0e})")
        print(f"  bidoublet a2 (phi_11) = {a2H:+.3f}; Higgs quartic = {hq:+.3f}; portal up-col ({pu[0]:+.3f},{pu[1]:+.3f}) down-col ({pu[2]:+.3f},{pu[3]:+.3f})")
        print(f"  gauge kinetic su4/L/R = {gk[0]:+.3f} {gk[1]:+.3f} {gk[2]:+.3f} ; Sigma kinetic (diag, offdiag) = {kS[0]:+.3f},{kS[1]:+.3f} ; bidoublet kinetic = {kB:+.3f}")
        if mu is not None:
            mr = np.sort_complex(np.round(mu, 6))
            nz = mr[np.abs(mr) > 1e-8]
            print(f"  vector M^2 at nu_R vacuum (gen. eig, nonzero): {len(nz)} modes: {np.round(nz, 4)}")
            nzd = np.sort_complex(np.round(mud, 6)); nzd = nzd[np.abs(nzd) > 1e-8]
            print(f"  vector M^2 at bidoublet vev (phi_11 = 0.3):   {len(nzd)} modes: {np.round(nzd, 4)}")
        else:
            print("  vector kinetic matrix singular (some gauge kinetic term vanishes): M^2 undefined without a fundamental YM term")
    return res

# ---------------- (A) per-sector linear coefficients (reproduce P1) ----------------
print("\n(A) per-sector LINEAR coefficients (reproduction of P1 table + a2 terms + vector masses)")
per = {}
for s in NAMES:
    per[s] = report(f"LIN sector {s}", *pot_lin(SP[s]), kin_lin(SP[s]), gkin_lin(SP[s]), verbose=False)
    r = per[s]
    print(f"  {s}: a2M {r['a2M']:+.3f} z^2 | shape ({fr(r['shape'][0])},{fr(r['shape'][1])},{fr(r['shape'][2])}) | a2H {r['a2H']:+.1f} | Hq {r['hq']:+.1f} |"
          f" portal up {r['portal'][0]:+.2f} dn {r['portal'][2]:+.2f} | gk {np.round(r['gk'],2)} | Sigma kin {r['kS'][0]:+.1f} | bidoublet kin {r['kB']:+.1f}")

# ---------------- (B) the one-datum R flip, LIN(1,s,1,s) ----------------
print("\n(B) LIN R-flip w = (1, s, 1, s): all coefficients are linear in s (from (A)):")
print("   s     a2M(z^2)  alpha   eta    a2H   Hquart  portal_up portal_dn  su4    su2L   su2R   SigmaKin  bidKin   m_u^2    m_d^2   tan^2beta")
for sv in [1.0, 0.5, 0.0, -1/3, -0.5, -0.8, -0.9, -0.99, -1.0]:
    w = dict(pL=1, pR=sv, aL=1, aR=sv)
    comb = lambda key, idx=None: sum(w[s]*(per[s][key] if idx is None else per[s][key][idx]) for s in NAMES)
    a2M = comb('a2M'); al = comb('shape', 0); et = comb('shape', 1); a2H = comb('a2H'); hq = comb('hq')
    pu = comb('portal', 0); pd = comb('portal', 2); g4 = comb('gk', 0); gL = comb('gk', 1); gR = comb('gk', 2); kS = comb('kS', 0); kB = comb('kB')
    # tree EW masses at the Majorana stationary point, V = -A V2 + B V4 with A = B = 1, Majorana amplitude m = w^2:
    # Majorana: V_M = -a2M_m m^2 + a4 m^4 where (at nu_R slot) Tr(eps Dm^2) = c2 m^2, Tr(eps Dm^4) = c4 m^4
    c2 = sum(w[s]*tr(SP[s] @ DE(Z22, Hdir) @ DE(Z22, Hdir)) for s in NAMES)
    c4 = sum(w[s]*tr(SP[s] @ np.linalg.matrix_power(DE(Z22, Hdir), 4)) for s in NAMES)
    if abs(c4) > 1e-12:
        m2 = c2/(2*c4)          # stationary point (same for either overall sign)
        mu2 = -a2H + pu*m2; md2 = -a2H + pd*m2
        tb = (mu2/md2) if (md2 < 0 and mu2 < 0) else float('nan')
    else:
        m2 = mu2 = md2 = tb = float('nan')
    print(f"  {sv:+.3f}  {a2M:+7.3f}  {al:+6.2f} {et:+6.2f}  {a2H:+6.2f} {hq:+6.2f}   {pu:+6.2f}    {pd:+6.2f}   {g4:+6.2f} {gL:+6.2f} {gR:+6.2f}   {kS:+6.2f}   {kB:+6.2f}  {mu2:+7.3f}  {md2:+7.3f}  {tb:8.3f}")
print("  (m_u^2, m_d^2 = tree doublet mass^2 at the Majorana stationary point m*^2 = c2/2c4, units A = B = 1;"
      " tan^2 beta = m_u^2/m_d^2 when both tachyonic, the bidoublet quartic being diagonal in (k_u,k_d))")
# check: the bidoublet quartic for phi = diag(ku, kd) has no ku^2 kd^2 cross term (decoupled doublets => PQ phase flat)
def hq_uv(ku, kd, W=ONE):
    return tr(W @ np.linalg.matrix_power(DE(np.diag([ku, kd]).astype(complex), 0*Hdir), 4))
cross = hq_uv(1, 1) - hq_uv(1, 0) - hq_uv(0, 1)
ph = hq_uv(1, np.exp(0.7j)) - hq_uv(1, 1)
print(f"  CHECK bidoublet quartic cross term ku^2 kd^2 (spectral): {cross:.2e}; dependence on relative phase: {ph:.2e}")
print("  identity check su4 = (su2L + su2R)/2 for every sector:", all(np.isclose(per[s]['gk'][0], (per[s]['gk'][1] + per[s]['gk'][2])/2) for s in NAMES))

# ---------------- (C) the named structures ----------------
report("LIN eps = 1 (spectral action)", *pot_lin(ONE), kin_lin(ONE), gkin_lin(ONE))
report("LIN eps = chi_- (+,-,+,-) = reading A eta_F used as a linear weight (P1's Krein-weighted trace)", *pot_lin(CHI_M), kin_lin(CHI_M), gkin_lin(CHI_M))
report("LIN eps = chi_-, with a fundamental Yang-Mills term K0 = 32 added to every gauge kinetic entry", *pot_lin(CHI_M), kin_lin(CHI_M), gkin_lin(CHI_M), K0=32.0)
report("LIN w = (1,-1/2,1,-1/2) + fundamental YM K0 = 32", *pot_lin(grading((1, -.5, 1, -.5))), kin_lin(grading((1, -.5, 1, -.5))), gkin_lin(grading((1, -.5, 1, -.5))), K0=32.0)
report("BIL beta = chi_+ (reading A beta_eff, CLE) kinetic + Krein-square potential Tr D_L^{2k}", *pot_KS(), kin_bil(CHI_P), gkin_bil(CHI_P))
report("BIL beta = 1 (Besnard-Brouder beta_eff) kinetic + spectral potential", *pot_lin(ONE), kin_bil(ONE), gkin_bil(ONE))
report("BIL beta = chi_- kinetic + Krein-square potential", *pot_KS(), kin_bil(CHI_M), gkin_bil(CHI_M))
report("IND fermion-induced (majorant kinetic Tr dD_L^dag dD_L, potential Tr F(D_L^dag D_L))",
       (lambda D: tr(dag(CHI_M @ D) @ (CHI_M @ D))), (lambda D: tr(np.linalg.matrix_power(dag(CHI_M @ D) @ (CHI_M @ D), 2))),
       (lambda A, B: np.real(np.trace(dag(CHI_M @ A) @ (CHI_M @ B)))), gkin_bil(ONE))
