"""theory_seesaw.py -- agent "theory", 28 Sep 2026 (declared-input predictions scoping; not a frozen test).

Conditional seesaw consequences of the construction's "most natural" Dirac block (pure colour-universal (1,2,2) in the
up-type column: M_nuD = M_u at m_R), with type I only, the gauge-fixed w of the (10,1,3) carrier and perturbative
Majorana couplings f <= sqrt(4 pi):
  (a) aligned third family: the f needed for m_nu3 in the oscillation/cosmology window;
  (b) three families, M_R = M_D^T m_nu^{-1} M_D (charged leptons diagonal; V_L = 1 or V_CKM): heavy spectrum,
      perturbativity bound on the lightest neutrino mass, m_bb range, M_N1 versus the Davidson-Ibarra scale.
Inputs: NuFIT 6.0 IC24 and DESI DR2 from data_sheet_orchestrator.txt (this folder); up-quark MS-bar masses at M_Z
(from memory; to be checked): m_u = 1.27e-3, m_c = 0.619, m_t = 171.7 GeV (Xing-Zhang-Zhou type tables), and CKM
angles (from memory; PDG-like): s12 = 0.2250, s23 = 0.0418, s13 = 0.00369, delta = 1.14 rad.
SM running from pt_engine.py (read-only import; startup() not called).
"""
import sys, math, pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'scripts'))
import numpy as np
import pt_engine as E

rng = np.random.default_rng(92809)
PI = math.pi
V = 246.22
MR_PAR = 4.5180e13          # parity scale, SM two loops (theory_gauge.py)
GR = 0.540761               # g2(m_R) = gR(m_R)
W103 = math.sqrt(2) * MR_PAR / GR
FMAX = math.sqrt(4 * PI)
ETA_W = 0.728               # Weinberg-operator running factor M_N -> M_Z (Test A record; results/pt_AC_report.txt)


def pmns(s12sq, s13sq, s23sq, delta, a21=0.0, a31=0.0):
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = np.exp(-1j * delta)
    U = np.array([[c12 * c13, s12 * c13, s13 * e],
                  [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                  [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])
    return U @ np.diag([1, np.exp(1j * a21 / 2), np.exp(1j * a31 / 2)])


def ckm():
    return pmns(0.2250 ** 2, 0.00369 ** 2, 0.0418 ** 2, 1.14)


def main():
    print('theory_seesaw.py  (agent theory, 28 Sep 2026)')
    # SM running of y_t and the light/top Yukawa ratio suppression factor exp(-3/2 int y_t^2 dt / 16pi^2)
    inp = E.INPUTS
    cc = E.buttazzo_couplings(inp['Mt'], inp['Mh'], inp['alphas'], inp['MW'])
    y0 = [cc['g1'], cc['g2'], cc['g3'], cc['yt'], cc['lam']]
    t0, t1 = math.log(inp['Mt']), math.log(MR_PAR)
    sol = E.integrate(E.sm_rhs, t0, t1, y0, args=(2, False), dense=True)
    ts = np.linspace(t0, t1, 3001)
    yt = np.array([sol.sol(t)[3] for t in ts])
    I = np.trapezoid(yt ** 2, ts) / (16 * PI * PI)
    supp = math.exp(-1.5 * I)
    yt_mR = yt[-1]
    mt_mR = yt_mR * V / math.sqrt(2)
    rat_u, rat_c = 1.27e-3 / 171.7, 0.619 / 171.7          # at M_Z (from memory; to be checked); M_Z -> M_t neglected
    mD = np.array([rat_u * supp * mt_mR, rat_c * supp * mt_mR, mt_mR])
    print('y_t(m_R = %.3e GeV) = %.5f (SM 2 loops) ; m_t(m_R) = %.2f GeV ; ratio suppression exp(-3/2 int y_t^2) = %.4f'
          % (MR_PAR, yt_mR, mt_mR, supp))
    print('m_D = M_u(m_R) eigenvalues (GeV): %.3e %.3e %.3e' % tuple(mD))
    print('w(10,1,3) = sqrt2 m_R/g_R = %.4e GeV ; f_max = sqrt(4 pi) = %.3f -> M_N,max = %.3e GeV' % (W103, FMAX, FMAX * W103))

    # oscillation data (NuFIT 6.0 IC24, data sheet)
    NO = dict(s12=0.308, s13=0.02215, s23=0.470, d=math.radians(212), dm21=7.49e-5, dm3l=2.513e-3)
    IO = dict(s12=0.308, s13=0.02231, s23=0.550, d=math.radians(274), dm21=7.49e-5, dm3l=-2.484e-3)

    # (a) aligned third family
    print('\n(a) aligned third family, y_nu3 = y_t(m_R) (pure (1,2,2)), m_nu3 = y^2 v^2 eta_W / (2 f w):')
    for m3 in (0.0502, 0.0550, 0.0590):
        MN = yt_mR ** 2 * V ** 2 * ETA_W / (2 * m3 * 1e-9)
        print('    m_nu3 = %.4f eV -> M_N3 = %.3e GeV, f = M_N3/w = %.3f  (y_nu at M_N taken = y_t(m_R); PS running over'
              ' ln(M_N/m_R) ~ 1 neglected)' % (m3, MN, MN / W103))
    print('    m_nu3 >= y_t^2 v^2 eta_W/(2 f_max w) = %.4f eV for any perturbative f (aligned texture only)'
          % (yt_mR ** 2 * V ** 2 * ETA_W / (2 * FMAX * W103) * 1e9))

    # (b) three families
    print('\n(b) three families, M_R = -M_D^T m_nu^-1 M_D, M_D = V_L^T diag(m_D) V_L (Hermitian, P-symmetric), charged leptons diagonal')
    for order, P in (('NO', NO), ('IO', IO)):
        for VL_name in ('1', 'CKM'):
            VL = np.eye(3) if VL_name == '1' else ckm()
            MDm = VL.conj().T @ np.diag(mD) @ VL
            acc = []
            ntot = 0
            for _ in range(60000):
                ml = 10 ** rng.uniform(-5, math.log10(0.03))
                if order == 'NO':
                    m = np.array([ml, math.sqrt(ml ** 2 + P['dm21']), math.sqrt(ml ** 2 + P['dm3l'])])
                else:
                    m3 = ml; m2 = math.sqrt(m3 ** 2 - P['dm3l']); m1 = math.sqrt(m2 ** 2 - P['dm21'])
                    m = np.array([m1, m2, m3])
                a21, a31 = rng.uniform(0, 2 * PI, 2)
                U = pmns(P['s12'], P['s13'], P['s23'], P['d'], a21, a31)
                mnu = U.conj() @ np.diag(m) @ U.conj().T * 1e-9      # GeV, flavour basis
                MRm = -MDm.T @ np.linalg.inv(mnu) @ MDm
                sv = np.sort(np.linalg.svd(MRm, compute_uv=False))
                mbb = abs(mnu[0, 0]) * 1e9
                ntot += 1
                acc.append((ml, a21, a31, sv[0], sv[1], sv[2], mbb, m.sum()))
            A = np.array(acc)
            ok = A[:, 5] <= FMAX * W103
            print('  %s, V_L = %-3s: fraction with M_N3 <= f_max w: %.3f' % (order, VL_name, ok.mean()))
            if ok.any():
                B = A[ok]
                print('     lightest mass: min %.2e eV (all phases) ; M_N1 range %.1e - %.1e GeV ; M_N2 %.1e - %.1e ; M_N3 %.1e - %.1e'
                      % (B[:, 0].min(), B[:, 3].min(), B[:, 3].max(), B[:, 4].min(), B[:, 4].max(), B[:, 5].min(), B[:, 5].max()))
                des = B[B[:, 7] < 0.0642]
                if len(des):
                    print('     with DESI DR2 Sigma < 0.0642 eV: lightest %.2e - %.2e eV, m_bb %.4f - %.4f eV, fraction of accepted %.3f'
                          % (des[:, 0].min(), des[:, 0].max(), des[:, 6].min(), des[:, 6].max(), len(des) / len(B)))
                else:
                    print('     with DESI DR2 Sigma < 0.0642 eV: none')
                print('     M_N1 >= 1e9 GeV (Davidson-Ibarra, from memory) in %.4f of accepted points' % np.mean(B[:, 3] >= 1e9))
            # lightest-mass threshold at fixed zero phases
            for ml in (1e-4, 1e-3, 3e-3, 1e-2):
                if order == 'NO':
                    m = np.array([ml, math.sqrt(ml ** 2 + P['dm21']), math.sqrt(ml ** 2 + P['dm3l'])])
                else:
                    m3 = ml; m2 = math.sqrt(m3 ** 2 - P['dm3l']); m1 = math.sqrt(m2 ** 2 - P['dm21']); m = np.array([m1, m2, m3])
                U = pmns(P['s12'], P['s13'], P['s23'], P['d'])
                mnu = U.conj() @ np.diag(m) @ U.conj().T * 1e-9
                sv = np.sort(np.linalg.svd(-MDm.T @ np.linalg.inv(mnu) @ MDm, compute_uv=False))
                print('     m_light = %.0e eV, zero Majorana phases: M_N = %.2e, %.2e, %.2e GeV' % (ml, *sv))
    # (b') dependence of the lightest-mass bound on the perturbativity criterion f_max (NO, V_L = 1)
    print("\n(b') NO, V_L = 1: lightest-mass bound versus f_max (M_N3 <= f_max w); Sigma at that bound")
    MDm = np.diag(mD)
    samples = []
    for _ in range(120000):
        ml = 10 ** rng.uniform(-4, math.log10(0.03))
        m = np.array([ml, math.sqrt(ml ** 2 + NO['dm21']), math.sqrt(ml ** 2 + NO['dm3l'])])
        a21, a31 = rng.uniform(0, 2 * PI, 2)
        U = pmns(NO['s12'], NO['s13'], NO['s23'], NO['d'], a21, a31)
        mnu = U.conj() @ np.diag(m) @ U.conj().T * 1e-9
        sv = np.sort(np.linalg.svd(-MDm.T @ np.linalg.inv(mnu) @ MDm, compute_uv=False))
        samples.append((ml, sv[2], m.sum()))
    S = np.array(samples)
    for fm in (1.0, 1.5, 2.0, 2.5, FMAX):
        ok = S[:, 1] <= fm * W103
        if ok.any():
            j = np.argmin(np.where(ok, S[:, 0], np.inf))
            print('    f_max = %.3f: m1 >= %.2e eV, Sigma >= %.4f eV (DESI DR2 LCDM bound 0.0642 eV)' % (fm, S[j, 0], S[j, 2]))
        else:
            print('    f_max = %.3f: no point' % fm)
    print('    (one-loop estimate: f(m_R) <~ 2.0-2.4 keeps f perturbative up to Lambda = 1.3e15 GeV; see theory.txt)')

    print('\n(c) type II with parity (Test LR, D7): m_II/m_I = 8 f^2 xi^2/(kappa_L^2 y_nu^2) (composite reading R1);'
          ' xi = mu_Phi/w free -> the neutrino spectrum is not fixed (repo: results/jl_fits.json LR4).')
    print('\ndone')


if __name__ == '__main__':
    main()
