"""loopholes_checks.py -- quick checks for loopholes.txt (declared-input predictions, adversarial pass).

Agent "loopholes", 28 Sep 2026.  Exploratory, NOT a frozen test.  Every number printed here is either computed
from repo-stated conventions or uses inputs flagged in the output as (repo file) or (from memory; to be checked).

Sections
  A. parameter counts of the declared-input model (pure arithmetic)
  B. the J-real finite Dirac menu with n families: dimension and the family-antisymmetric (120-type) channels;
     order-one w.r.t. A_PS forces a colour-universal Dirac block
  C. SM two-loop running with the repo engine: instability scale, parity scale m_R, heavy-vector ratios
  D. seesaw: Casas-Ibarra (heavy spectrum not fixed by light data); Test-A 'lower bound' is texture-dependent;
     the Y_nu = Y_u texture (the only one with heavy-mass relations)
  E. light-neutrino data map (Sigma_min, m_bb) from the orchestrator data sheet
  F. order-of-magnitude estimates: (6,1,1) proton decay, string tension, monopole mass
Runtime: well under a minute.
"""
import sys, math, pathlib, itertools
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parent.parent / 'scripts'
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(SCRIPTS / '_deps'))
import numpy as np

PI = math.pi
rng = np.random.default_rng(20260928)


def hdr(s):
    print('\n' + '=' * 100 + '\n' + s + '\n' + '=' * 100, flush=True)


# ------------------------------------------------------------------------------------------------------------------
# A. parameter counts
# ------------------------------------------------------------------------------------------------------------------
hdr('A. Parameter counts (three families)')
nf = 3
cplx = 2 * nf * nf            # real parameters of a general complex n x n matrix
herm = nf * nf                # Hermitian n x n
csym = nf * (nf + 1)          # complex symmetric n x n
print('general complex 3x3 = %d real; Hermitian = %d; complex symmetric = %d' % (cplx, herm, csym))
# Reading A eq. (eft-yukawa): Y1, Y2 (phi, phi~), Z1, Z2 (X_c phi, X_c phi~), f_Delta, f_S (Majorana, symmetric)
yuk_noP = 4 * cplx + 2 * csym
# with left-right parity: Dirac matrices Hermitian (generalised parity P), L-Majorana = R-Majorana coupling
yuk_P = 4 * herm + 2 * csym
flav_noP = 2 * nf * nf        # U(3)_L x U(3)_R acting on F_L, F_R
flav_P = nf * nf              # parity ties the two rotations
print('declared Yukawa parameters, no parity  : %d real (4 complex Dirac + 2 symmetric Majorana)' % yuk_noP)
print('  minus flavour rotations U(3)_L x U(3)_R (%d)  -> %d physical (no unbroken U(1) with Majorana terms)'
      % (flav_noP, yuk_noP - flav_noP))
print('declared Yukawa parameters, with parity: %d real (4 Hermitian Dirac + 2 symmetric Majorana)' % yuk_P)
print('  minus diagonal U(3) (%d)                     -> %d physical' % (flav_P, yuk_P - flav_P))
obs_charged = 9 + 4
obs_nu = 9
obs_nu_measured = 5          # Dm21, Dm31, three angles (delta_CP only weakly)
print('low-energy fermion observables: charged masses 9 + CKM 4 = %d; neutrino 9 (measured now: %d, +delta weakly)'
      % (obs_charged, obs_nu_measured))
print('  -> surplus parameters (no parity)  = %d - %d = %d' % (yuk_noP - flav_noP, obs_charged + obs_nu,
                                                              yuk_noP - flav_noP - obs_charged - obs_nu))
print('  -> surplus parameters (parity)     = %d - %d = %d' % (yuk_P - flav_P, obs_charged + obs_nu,
                                                              yuk_P - flav_P - obs_charged - obs_nu))
print('  SM + 3 N_R reference: quark sector 10, lepton sector 21 (3 m_l + 3 M_N + 15 in Y_nu) = 31 physical;')
print('    the declared-input PS Yukawa sector has at least as many (the Z_i restore full quark-lepton freedom).')
print('renormalisable limit Z_i = 0 (Reading A): Y_nu = Y_u, Y_e = Y_d at m_R: 2*18 + 2*12 = %d real, minus %d = %d'
      % (2 * cplx + 2 * csym, flav_noP, 2 * cplx + 2 * csym - flav_noP))
print('  -> this is the only declared Yukawa sector with quark-lepton relations, and m_e = m_d, m_mu = m_s at m_R')
print('     contradict the data (Georgi-Jarlskog factor 3; from memory; to be checked), so it is not available.')
# gauge sector
print('\ngauge sector:')
print('  parity (g_L = g_R at m_R) + tree matching: unknowns g4(m_R), g(m_R), m_R = 3; data alpha_1,2,3 = 3 -> surplus 0')
print('  + spectral unification g4 = g at Lambda: unknowns +Lambda, +condition -> surplus 0 (Lambda is an output)')
print('  without parity: g_R(m_R) free -> m_R undetermined (surplus -1)')
print('  f2 Lambda^2 is tuned twice (m_R/Lambda, v/Lambda) and also sets Newton\'s constant: no check (input v)')
# scalar sector
print('\nscalar sector (minimal LR-symmetric content, Phi(1,2,2) + Delta_R(10,1,3) + Delta_L(10,3,1)):')
print('  ~ 17-20 real potential parameters in the SU(2)xSU(2)xU(1) reduction (Deshpande-Gunion-Kayser-Olness 1991;')
print('  from memory; to be checked), more with the PS contractions of the 10; low-energy scalar data: v, M_h = 2.')
print('  With the quartics declared, M_h is an input, so the top-Higgs relation of Tests A/C/M does not exist.')

# ------------------------------------------------------------------------------------------------------------------
# B. the menu with n families; order one
# ------------------------------------------------------------------------------------------------------------------
hdr('B. J-real odd Hermitian finite Dirac operators with n families (restatement Sec. 6.1 conventions)')


def build(nfam):
    """H_F = (C^16 particles + C^16 antiparticles) x C^n.  Particle C^16 = colour C^4 x weak (L1,L2,R1,R2).
    gamma_F = +1 on particle L and antiparticle R, -1 on particle R and antiparticle L.
    J(psi, chi) = (conj chi, conj psi), i.e. J = S o K with S the particle/antiparticle swap (family index conjugated)."""
    d = 16 * nfam
    N = 2 * d
    weak_sign = np.array([1, 1, -1, -1])
    g_part = np.kron(np.kron(np.ones(4), weak_sign), np.ones(nfam))
    gamma = np.concatenate([g_part, -g_part])
    S = np.zeros((N, N))
    S[:d, d:] = np.eye(d)
    S[d:, :d] = np.eye(d)
    return N, d, gamma, S


def menu_dimension(nfam):
    """Real dimension of {D odd, Hermitian, J D = D J}.  Parametrise odd Hermitian D by the block
    B: (gamma=-1) <- (gamma=+1), D = [[0, B^dag],[B, 0]] in the gamma-sorted basis; J-commutation JD = DJ means
    S conj(D) = D S."""
    N, d, gamma, S = build(nfam)
    plus = np.where(gamma > 0)[0]
    minus = np.where(gamma < 0)[0]
    npl, nmi = len(plus), len(minus)
    cols = []
    for k in range(nmi * npl):
        for part in (1.0, 1.0j):
            Bm = np.zeros((nmi, npl), complex)
            Bm.flat[k] = part
            D = np.zeros((N, N), complex)
            D[np.ix_(minus, plus)] = Bm
            D[np.ix_(plus, minus)] = Bm.conj().T
            R = S @ D.conj() - D @ S
            cols.append(np.concatenate([R.real.ravel(), R.imag.ravel()]))
    A = np.array(cols).T
    rank = np.linalg.matrix_rank(A)
    return 2 * nmi * npl - rank, 2 * nmi * npl


for nfam in (1, 2):
    dim, tot = menu_dimension(nfam)
    exp_sym = 16 * nfam * (16 * nfam + 1)
    print('n = %d: odd Hermitian (real dim %d); J-real kernel real dim = %d; symmetric bilinears on 16 x C^n: %d'
          % (nfam, tot, dim, exp_sym))
for nfam in (1, 2, 3):
    s = 136 * nfam * (nfam + 1) // 2
    a = 120 * nfam * (nfam - 1) // 2
    print('n = %d: Sym^2(16) x Sym^2(C^n) = %d complex, Lambda^2(16) x Lambda^2(C^n) = %d complex (120-type channels)'
          % (nfam, s, a))
print('Right-handed Majorana block with n families: Sym^2(C^8 x C^n) = Sym^2(8)xSym^2(n) + Lambda^2(8)xLambda^2(n);')
print('  Lambda^2(8) = (6,1,3) + (10bar,1,1) (28 complex): for n = 3 these carry 3 antisymmetric family matrices;')
print('  so "no 120" (KO-6) is a ONE-family statement (Reading A sec6_dirac.tex says exclusion needs a further')
print('  Yukawa-sector restriction).')

# explicit n = 2 example: RR block = S (x) A with S antisymmetric in the 8 right-handed slots, A antisymmetric in family
N, d, gamma, S = build(2)
idx = lambda part, colour, weak, fam: (0 if part == 'p' else d) + (colour * 4 + weak) * 2 + fam
D = np.zeros((N, N), complex)
Aff = np.array([[0, 1], [-1, 0]])
# S_{(I a),(J b)} = e_{nu_R}(I a) e_{e_R}(J b) - e_{e_R}(I a) e_{nu_R}(J b): colour I=J=3 (lepton), weak R1, R2
for (wa, wb, sgn) in ((2, 3, 1.0), (3, 2, -1.0)):
    for fi in range(2):
        for fj in range(2):
            val = sgn * Aff[fi, fj]
            if val == 0:
                continue
            # particle R slot <- antiparticle R slot (Majorana block, M = T H T^T) and its Hermitian conjugate
            i, j = idx('p', 3, wa, fi), idx('a', 3, wb, fj)
            D[i, j] += val
            D[j, i] += val
herm_res = np.abs(D - D.conj().T).max()
odd_res = np.abs(np.diag(gamma) @ D + D @ np.diag(gamma)).max()
J_res = np.abs(S @ D.conj() - D @ S).max()
print('explicit (10bar,1,1)-type nu_R e_R - e_R nu_R term with antisymmetric family matrix, n = 2:')
print('  Hermitian residual %.1e, odd residual %.1e, J-commutation residual %.1e -> admissible'
      % (herm_res, odd_res, J_res))

# order one w.r.t. A_PS for a colour-dependent Dirac block
hdr('B2. First-order condition w.r.t. A_PS: forces a colour-universal Dirac block (quark-lepton equality)')


def pi_a(m, qL, qR):
    """restatement Sec. 6.1: pi(m,qL,qR) = diag(1_4 x diag(qL,qR), m x 1_4) on particles + antiparticles."""
    part = np.kron(np.eye(4), np.block([[qL, np.zeros((2, 2))], [np.zeros((2, 2)), qR]]))
    anti = np.kron(m, np.eye(4))
    return np.block([[part, np.zeros((16, 16))], [np.zeros((16, 16)), anti]])


def quat():
    a, b = rng.normal(size=2) + 1j * rng.normal(size=2)
    return np.array([[a, -b.conjugate()], [b, a.conjugate()]])


def dirac_block(K, phi):
    W = np.block([[np.zeros((2, 2)), phi], [phi.conj().T, np.zeros((2, 2))]])
    A = np.kron(K, W)
    return np.block([[A, np.zeros((16, 16))], [np.zeros((16, 16)), A.conj()]])


N1, d1, g1_, S1 = build(1)
Jop = lambda X: S1 @ X.conj() @ S1          # J X J^{-1} for a linear X (J = S K, J^{-1} = K S)
phi = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
for label, K in (('colour-universal K = 1', np.eye(4)), ('K = diag(1,1,1,3) (y_nu != y_u)', np.diag([1, 1, 1, 3.0]))):
    Dd = dirac_block(K, phi)
    worst = 0.0
    for _ in range(20):
        a = pi_a(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)), quat(), quat())
        b = pi_a(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)), quat(), quat())
        bo = Jop(b.conj().T)
        c = Dd @ a - a @ Dd
        worst = max(worst, np.abs(c @ bo - bo @ c).max())
    print('  %-34s max |[[D,a],b^o]| = %.2e' % (label, worst))
print('  -> order one w.r.t. A_PS would force Y_nu = Y_u, Y_e = Y_d; the construction does not impose it (the nu_R')
print('     Majorana line already violates it: equalizer 24 < 40), so no Yukawa relation follows.')

# ------------------------------------------------------------------------------------------------------------------
# C. SM running with the repo engine
# ------------------------------------------------------------------------------------------------------------------
hdr('C. SM two-loop running (repo engine pt_engine.py): instability scale, parity scale, heavy-vector ratios')
import pt_engine as pe
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

c0 = pe.buttazzo_couplings(pe.INPUTS['Mt'], pe.INPUTS['Mh'], pe.INPUTS['alphas'], pe.INPUTS['MW'])
y0 = [c0['g1'], c0['g2'], c0['g3'], c0['yt'], c0['lam']]
t0 = math.log(pe.INPUTS['Mt'])
sol = solve_ivp(pe.sm_rhs, (t0, math.log(1.22e19)), y0, method='DOP853', rtol=1e-10, atol=1e-12,
                dense_output=True, args=(2,))
lam = lambda t: sol.sol(t)[4]
ts = np.linspace(t0, math.log(1.22e19), 4000)
lv = np.array([lam(t) for t in ts])
k = np.where(np.sign(lv[:-1]) != np.sign(lv[1:]))[0]
if len(k):
    tinst = brentq(lam, ts[k[0]], ts[k[0] + 1])
    print('SM quartic (2 loops, M_t = 172.57, M_h = 125.20; repo inputs) crosses zero at mu_inst = %.2e GeV' % math.exp(tinst))
else:
    print('SM quartic never crosses zero below 1.22e19 GeV')


def parity_cond(t):
    g1, g2, g3 = sol.sol(t)[:3]
    return 1.0 / g1 ** 2 - (0.6 / g2 ** 2 + 0.4 / g3 ** 2)


mR = math.exp(brentq(parity_cond, math.log(1e10), math.log(1e17)))
g1m, g2m, g3m, ytm, lamm = sol.sol(math.log(mR))
print('parity scale (g_R = g_L = g2, g4 = g3, 1/g1^2 = 0.6/gR^2 + 0.4/g4^2), SM 2-loop: m_R = %.3e GeV' % mR)
print('  (Test LR recorded m_R = 4.518e13 GeV, g_L = g_R = 0.540744 at m_R; here g2(m_R) = %.6f, g3(m_R) = %.6f)'
      % (g2m, g3m))
print('  SM quartic at m_R: lambda(m_R) = %.4f  -> EW vacuum metastable for ANY declared quartics (threshold at m_R only)'
      % lamm)
# one-loop analytic, SM vs 2HDM below m_R (alpha^-1(M_Z) from notes/step2_result.md: 59.02, 29.58, 8.475)
a1, a2, a3 = 59.02, 29.58, 8.475
MZ = 91.1876
for lab, (b1, b2, b3) in (('SM below m_R', (41 / 10, -19 / 6, -7.0)), ('2HDM below m_R', (21 / 5, -3.0, -7.0))):
    # a1 - b1 L/2pi = 0.6 (a2 - b2 L/2pi) + 0.4 (a3 - b3 L/2pi)
    L = (a1 - 0.6 * a2 - 0.4 * a3) / ((b1 - 0.6 * b2 - 0.4 * b3) / (2 * PI))
    print('  one loop, %-15s: m_R = %.2e GeV' % (lab, MZ * math.exp(L)))
r_X = g3m / g2m
r_Z_412 = math.sqrt(1 + 1.5 * g3m ** 2 / g2m ** 2)
r_Z_1013 = math.sqrt(2.0) * r_Z_412
print('heavy vectors at m_R (pt_engine.heavy_spectrum formulas, tree level):')
print('  M_X/M_WR = g4/gR = %.4f for both carriers' % r_X)
print('  M_Zp/M_WR = %.4f for the (4,1,2) carrier, %.4f for the (10,1,3) carrier (ratio sqrt 2)' % (r_Z_412, r_Z_1013))
w412 = 2 * mR / g2m
w1013 = math.sqrt(2) * mR / g2m
print('  vacuum value w = %.3e GeV (4,1,2), %.3e GeV (10,1,3)' % (w412, w1013))

# ------------------------------------------------------------------------------------------------------------------
# D. seesaw
# ------------------------------------------------------------------------------------------------------------------
hdr('D. Seesaw: what light data fix, and what they do not')
# NuFIT 6.0 IC24 NO central values, from data_sheet_orchestrator.txt
s12, s13, s23 = map(math.sqrt, (0.308, 0.02215, 0.470))
dcp = math.radians(212)
dm21, dm31 = 7.49e-5, 2.513e-3
c12, c13, c23 = (math.sqrt(1 - x * x) for x in (s12, s13, s23))


def pmns(alpha21=0.0, alpha31=0.0):
    e = np.exp(-1j * dcp)
    U = np.array([[c12 * c13, s12 * c13, s13 * e],
                  [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                  [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])
    return U @ np.diag([1, np.exp(1j * alpha21 / 2), np.exp(1j * alpha31 / 2)])


def masses_NO(m1):
    return np.array([m1, math.sqrt(m1 ** 2 + dm21), math.sqrt(m1 ** 2 + dm31)])


v = 246.22
etaW = 0.728                       # Test A's Weinberg running factor (RESULTS_2026-09-24_predictive_tests.md)
U = pmns()
mlow = masses_NO(0.001)            # eV
mhigh = mlow / etaW * 1e-9         # GeV, at the heavy scale


def casas_ibarra(Ms, R, m=mhigh, UU=U):
    mD = UU.conj() @ np.diag(np.sqrt(m)) @ R @ np.diag(np.sqrt(Ms))
    return math.sqrt(2) / v * mD


def light_from(Y, Ms):
    mD = v / math.sqrt(2) * Y
    mnu = mD @ np.diag(1 / np.asarray(Ms)) @ mD.T
    return np.sort(np.linalg.svd(mnu, compute_uv=False)) * etaW * 1e9


print('(i) Casas-Ibarra, NO, m1 = 1 meV, R = 1: every heavy spectrum reproduces the same light data')
for Ms in ([1e9, 1e11, 1e13], [1e12, 1e13, 1e14], [1.4845e14] * 3, [1e10, 1e14, 1e15]):
    Y = casas_ibarra(np.array(Ms, float), np.eye(3))
    sv = np.linalg.svd(Y, compute_uv=False)
    ml = light_from(Y, Ms)
    print('    M = %-32s  max sing(Y_nu) = %.3f   light masses back (eV) = %s'
          % (str(['%.1e' % x for x in Ms]), sv.max(), np.array2string(ml, precision=4)))
print('(ii) Test A lower bound m_nu3 >= y_nu3^2 v^2 eta_W/(2 M_N): holds for the aligned texture only')
Ms = np.array([1e10, 1e12, 1.4845e14])
target = 0.68958                   # y_nu(M_N) at Test A's central point (RESULTS_2026-09-24_adjoint_parity_tests.md LR.4)


def Rz(z):
    c, s = np.cos(z), np.sin(z)
    return np.array([[1, 0, 0], [0, c, s], [0, -s, c]], complex)


def smax(y):
    return np.linalg.svd(casas_ibarra(Ms, Rz(0.4 + 1j * y)), compute_uv=False).max()


ysol = brentq(lambda y: smax(y) - target, 0.0, 20.0)
Y = casas_ibarra(Ms, Rz(0.4 + 1j * ysol))
aligned = target ** 2 * v ** 2 / (2 * Ms.max()) * etaW * 1e9
print('    complex R (angle 0.4 + %.3f i): max sing(Y_nu) = %.5f, M_max = %.4e GeV' % (ysol, target, Ms.max()))
print('    aligned "lower bound" = %.4f eV; actual heaviest light mass = %.4f eV  (bound violated)'
      % (aligned, light_from(Y, Ms).max()))
print('    general bound: sigma_max(m_nu) >= sigma_max(m_D) sigma_min(m_D) / M_max only')
print('(iii) Y_nu = Y_u texture (pure (1,2,2)): M_R = m_D^T m_nu^-1 m_D is FIXED by light data')
mD_u = np.array([0.5e-3, 0.25, 80.0])   # up-quark running masses near 1e13 GeV (from memory; to be checked)
print('    m_D = diag(m_u, m_c, m_t) = %s GeV (from memory; to be checked), charged leptons diagonal, CKM ignored'
      % mD_u)
for m1 in (1e-4, 1e-3, 1e-2):
    for (a21, a31) in ((0.0, 0.0), (PI, 0.0), (0.0, PI)):
        UU = pmns(a21, a31)
        mh = masses_NO(m1) / etaW * 1e-9
        mnu = UU.conj() @ np.diag(mh) @ UU.conj().T
        MR = np.diag(mD_u) @ np.linalg.inv(mnu) @ np.diag(mD_u)
        sv = np.sort(np.linalg.svd(MR, compute_uv=False))
        print('    m1 = %.0e eV, (a21, a31) = (%.2f, %.2f): M_1,2,3 = %.1e, %.1e, %.1e GeV'
              % (m1, a21, a31, sv[0], sv[1], sv[2]))
print('    -> the textbook SO(10) hierarchy (M_1 far below the Davidson-Ibarra ~1e9 GeV bound); requires Y_nu = Y_u,')
print('       which Test A already violates (n = y_nu^2/y_t^2 = 1.98 fitted) and which the construction does not force.')

# ------------------------------------------------------------------------------------------------------------------
# E. light-neutrino data map
# ------------------------------------------------------------------------------------------------------------------
hdr('E. Light-neutrino data map (NuFIT 6.0 IC24 central values, data_sheet_orchestrator.txt)')
sNO = masses_NO(0.0).sum()
dm32_IO = 2.484e-3
m3 = 0.0
m2 = math.sqrt(dm32_IO)
m1 = math.sqrt(m2 ** 2 - dm21)
sIO = m1 + m2 + m3
print('Sigma_min: NO %.4f eV, IO %.4f eV' % (sNO, sIO))
s12i2, s13i2 = 0.308, 0.02231
mbb_IO_min = math.sqrt(dm32_IO) * (1 - s13i2) * abs((1 - s12i2) - s12i2)
mbb_IO_max = math.sqrt(dm32_IO) * (1 - s13i2)
print('IO m_bb band at m3 = 0: %.4f - %.4f eV (floor = sqrt|Dm32| c13^2 cos 2th12)' % (mbb_IO_min, mbb_IO_max))
lo, hi = 1e9, 0.0
for m1_ in np.geomspace(1e-5, 0.03, 60):
    mm = masses_NO(m1_)
    for a21 in np.linspace(0, 2 * PI, 25):
        for a31 in np.linspace(0, 2 * PI, 25):
            Ue = pmns(a21, a31)[0]
            mbb = abs(np.sum(Ue ** 2 * mm))
            lo, hi = min(lo, mbb), max(hi, mbb)
print('NO m_bb over m1 in [1e-5, 0.03] eV and all Majorana phases: %.1e - %.4f eV (cancellation region reaches ~0)'
      % (lo, hi))
print('KamLAND-Zen m_bb < 0.028 - 0.122 eV; DESI DR2 + CMB Sigma < 0.0642 eV (0.053 eV Feldman-Cousins) (data sheet)')

# ------------------------------------------------------------------------------------------------------------------
# F. order-of-magnitude estimates
# ------------------------------------------------------------------------------------------------------------------
hdr('F. Order-of-magnitude estimates (rough; inputs flagged)')
alphaH = 0.0144      # GeV^3, lattice hadronic matrix element (from memory; to be checked)
mp = 0.938272
hbar = 6.582119569e-25
yr = 3.156e7
tau_bound = 2.4e34   # yr, Super-K p -> e+ pi0 (data sheet)
print('(6,1,1) colour-triplet exchange, Gamma ~ alpha_H^2 m_p |y y\'|^2 / (32 pi M^4) (rough):')
for yy in (1.0, 1e-2, 1e-4, 1e-6, 1e-10):
    # tau = 32 pi M^4 / (alpha_H^2 m_p yy^2) GeV^-1 > bound  ->  M > (bound * alpha_H^2 m_p yy^2 / 32 pi)^(1/4)
    tau_GeV = tau_bound * yr / hbar
    Mmin = (tau_GeV * alphaH ** 2 * mp * yy ** 2 / (32 * PI)) ** 0.25
    print('    |y y\'| = %.0e : M_(6,1,1) > %.1e GeV' % (yy, Mmin))
MPl = 1.22e19
for lab, w in (('(4,1,2) w', w412), ('(10,1,3) w', w1013)):
    Gmu = PI * w ** 2 / MPl ** 2
    print('string tension G mu ~ pi w^2 / M_Pl^2 for %-11s = %.2e GeV: G mu ~ %.1e (only the (10,1,3) carrier leaves'
          ' an unbroken Z2)' % (lab, w, Gmu))
print('monopole mass ~ 4 pi m_R / g^2 ~ %.1e GeV (PS -> SM monopoles; overclose unless inflated away)'
      % (4 * PI * mR / g2m ** 2))
print('\ndone')
