"""pl_controls.py -- the controls of the frozen Planck-scale protocol (section 7): K-PL1, K-PL2, Q.0 and K-VA.

Protocol: RESULTS_2026-09-24_planck_scale_tests.md.
Usage (Codex 3.12 runtime): python pl_controls.py > ../results/pl_controls_runN_output.txt
Record: ../results/pl_controls.json

K-PL1  The import is intact: C.0 is reproduced, M_h[lambda(1.22e19 GeV) = 0] = 128.77 GeV within 0.01 GeV (the frozen
       criterion).
       Recorded in addition: pt_engine.py is byte-identical to the committed 24 Sep engine (18338dc).
       In run 1 this identity check was folded into the verdict and compared against the wrong reference hash.
K-PL2  The new driver reproduces C.1's central result with the spectral Yukawa relations switched back on:
       n* = 2.5796 and M_t = 176.85 GeV within 0.01 GeV (part a, the frozen criterion).
       Driver checks, recorded in addition: the free-Yukawa start (b) and the P/Q evaluation function run_point() (c),
       at the C.1 point, give the same M_t, M_h and m_nu3.
Q.0    The SM multiple-point point: lambda = beta_lambda = 0 at 1.22e19 GeV (two-loop SM) gives (M_t, M_h), which must
       lie on Buttazzo eq. (64) within 1 GeV in M_h.
K-VA   VA's gauge terms, restricted to the nu_R line, reproduce to 1e-10 the engine's boxes for lam_s (a44, a4R, aRR)
       and the anomalous dimension 12 C2(s) (the frozen criterion).
       Recorded in addition:
       - the same code on the SM Higgs doublet;
       - the tensors T1, T2 against direct evaluation;
       - the projection residuals;
       - the shape (beta_X) box and the scalar-loop coefficients that VA will use.
"""
import sys, math, time
import pl_common as C
C.startup(__file__)
import numpy as np
from scipy.optimize import root, brentq

E, I = C.E, C.I
rec = {}
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def pf(ok):
    return 'PASS' if ok else 'FAIL'


# ------------------------------------------------------------------------------------------------------------
say('\n================ K-PL1: import intact; C.0 reproduced ================')
eng_sha = C.sha_file(E.__file__)
same = eng_sha == C.ENGINE_SHA_24SEP
lam_pl = lambda Mh: C.sm_couplings_at(I['Mt'], Mh, I['alphas'], I['MW'], E.MPL)[4]
Mh0 = brentq(lam_pl, 110.0, 150.0, xtol=1e-10)
MH0_24SEP = 128.77054363652348
ok1 = abs(Mh0 - 128.77) <= 0.01
say('M_h[lambda(1.22e19 GeV) = 0] = %.6f GeV  (frozen target 128.77 +- 0.01 GeV; 24 Sep value %.6f, difference %+.1e)'
    % (Mh0, MH0_24SEP, Mh0 - MH0_24SEP))
say('K-PL1: %s' % pf(ok1))
say('additional: pt_engine.py sha256 %s ; byte-identical to the committed 24 Sep engine (18338dc): %s' % (eng_sha, pf(same)))
rec['K_PL1'] = dict(Mh0=Mh0, diff_24sep=Mh0 - MH0_24SEP, verdict=pf(ok1), engine_sha=eng_sha, engine_identity=pf(same))

# ------------------------------------------------------------------------------------------------------------
say('\n================ K-PL2: C.1 reproduced by the new driver ================')
N_24, MT_24, MH_24, MNU_24 = 2.5795569998671675, 176.84767569013263, 125.19999999470942, 0.0848
cfgS = C.cfg_pl(pl_yukawa='spectral')
t1 = time.time()
ra = E.evaluate(2.4, cfgS, C.A_GUESS_X)
roots, _ = E.fit_n(cfgS, bracket=(2.4, 2.8, ra['x']))
r = roots[0]
mnu_a = float(r['neutrino']['m_nu3_min_eV'])
ok2a = abs(r['n'] - 2.5796) <= 1e-4 and abs(r['Mt'] - 176.85) <= 0.01
say('(a) spectral Yukawas at Lambda, quartics zero at k_tr = M_Pl_red, n fitted to M_h = 125.20 GeV:')
say('    n* = %.10f  M_t = %.6f GeV  M_h = %.6f GeV  m_nu3^min = %.6f eV  m_R = %.5e  Lambda = %.5e  (%.0f s)'
    % (r['n'], r['Mt'], r['Mh'], mnu_a, r['mR'], r['Lambda'], time.time() - t1))
say('    against the 24 Sep C.1 record: dn* = %+.1e, dM_t = %+.1e GeV, dM_h = %+.1e GeV'
    % (r['n'] - N_24, r['Mt'] - MT_24, r['Mh'] - MH_24))
say('    frozen criterion (n* = 2.5796, M_t = 176.85 within 0.01 GeV): %s' % pf(ok2a))
x = np.array(r['x']); g = math.sqrt(4 * math.pi / x[2]); n = r['n']
yt = 2 * g / math.sqrt(3 + n); yn = math.sqrt(n) * yt; ff = 2 * g
cfgF = C.cfg_pl(pl_yukawa='free', pl_yuk_L=(yt, yn, ff))
rb = E.evaluate(0.0, cfgF, x)
ok2b = abs(rb['Mt'] - r['Mt']) < 1e-6 and abs(rb['Mh'] - r['Mh']) < 1e-6
say('(b) free-Yukawa start with the spectral values at n* (y_t, y_nu, f at Lambda = %.6f, %.6f, %.6f):' % (yt, yn, ff))
say('    M_t = %.9f  M_h = %.9f  (differences from (a) %+.1e, %+.1e GeV) -> %s'
    % (rb['Mt'], rb['Mh'], rb['Mt'] - r['Mt'], rb['Mh'] - r['Mh'], pf(ok2b)))
u = np.concatenate([np.array(rb['x']), [yt, yn, ff]])
pc = C.run_point(u, C.cfg_pl(pl_yuk_L=(yt, yn, ff)))
ok2c = abs(pc['Mt'] - r['Mt']) < 1e-6 and abs(pc['Mh'] - r['Mh']) < 1e-6 and abs(pc['mnu'] - mnu_a) < 1e-9
say('(c) run_point() at the same point: M_t = %.9f  M_h = %.9f  m_nu3^min = %.9f eV  max gauge residual %.1e'
    % (pc['Mt'], pc['Mh'], pc['mnu'], float(np.max(np.abs(pc['gauge_res'])))))
say('    n(m_R) = %.6f ; Q-condition value (6y_t^4 + 2y_nu^4 - box_h)/box_h at k_tr = %+.6f ; couplings at k_tr %s -> %s'
    % (pc['n_mR'], pc['betacond'], np.round(pc['y_ktr'], 5).tolist(), pf(ok2c)))
say('K-PL2: %s   (driver checks: b %s, c %s)' % (pf(ok2a), pf(ok2b), pf(ok2c)))
rec['K_PL2'] = dict(n=r['n'], Mt=r['Mt'], Mh=r['Mh'], mnu=mnu_a, dn=r['n'] - N_24, dMt=r['Mt'] - MT_24,
                    b=dict(Mt=rb['Mt'], Mh=rb['Mh'], ok=ok2b),
                    c=dict(Mt=pc['Mt'], Mh=pc['Mh'], mnu=pc['mnu'], n_mR=pc['n_mR'], betacond=pc['betacond'],
                           y_ktr=pc['y_ktr'], ok=ok2c),
                    verdict=pf(ok2a), driver_checks=pf(ok2b and ok2c))

# ------------------------------------------------------------------------------------------------------------
say('\n================ Q.0: the Standard-Model multiple-point point ================')


def F(v):
    y = C.sm_couplings_at(v[0], v[1], I['alphas'], I['MW'], E.MPL)
    return [100.0 * y[4], 1.0e4 * C.sm_dlam_dt(y)]


sol = root(F, [174.0, 131.0], method='hybr', options=dict(xtol=1e-14))
Mt_q, Mh_q = [float(v) for v in sol.x]
yq = C.sm_couplings_at(Mt_q, Mh_q, I['alphas'], I['MW'], E.MPL)
b64 = E.buttazzo_64(Mt_q, I['alphas'])
c0 = E.buttazzo_couplings(Mt_q, Mh_q, I['alphas'], I['MW'])
s = E.integrate(E.sm_rhs, math.log(Mt_q), math.log(E.MPL), [c0['g1'], c0['g2'], c0['g3'], c0['yt'], c0['lam']],
                args=(2, False), dense=True)
tt = np.linspace(math.log(Mt_q), math.log(E.MPL), 4000)
lmin = float(np.min(s.sol(tt)[4]))
okQ0 = bool(sol.success) and abs(Mh_q - b64) <= 1.0
say('lambda = dlambda/dt = 0 at 1.22e19 GeV (two-loop SM): M_t = %.4f GeV, M_h = %.4f GeV  (solver: %s; residuals lambda %.1e, '
    'dlambda/dt %.1e)' % (Mt_q, Mh_q, sol.message, yq[4], C.sm_dlam_dt(yq)))
say('min lambda on [M_t, M_Pl] = %+.2e (a degenerate minimum at M_Pl needs lambda >= 0 below it)' % lmin)
say('eq. (64) at this M_t: M_h = %.4f GeV ; M_h - eq.(64) = %+.4f GeV (bound 1 GeV)' % (b64, Mh_q - b64))
say('for comparison, Froggatt-Nielsen 1995: M_t = 173 +- 5 GeV, M_h = 135 +- 9 GeV')
say('Q.0: %s' % pf(okQ0))
rec['Q0'] = dict(Mt=Mt_q, Mh=Mh_q, eq64=b64, diff=Mh_q - b64, lambda_min=lmin, solver=str(sol.message), verdict=pf(okQ0))

# ------------------------------------------------------------------------------------------------------------
say('\n================ K-VA: the (4,1,2) quartic machinery ================')
t2 = time.time()
g2t, gYt = 0.65, 0.36
c_sm, r_sm = C.sm_doublet_box(g2t, gYt)
exp_sm = 3.0 / 8.0 * (2 * g2t ** 4 + (g2t ** 2 + gYt ** 2) ** 2)
ok_sm = abs(c_sm[0] / exp_sm - 1.0) < 1e-10 and r_sm < 1e-12
say("(0) SM Higgs doublet, same code: box %.12f vs (3/8)[2g^4 + (g^2 + g'^2)^2] = %.12f (rel. %+.1e; projection residual %.1e) -> %s"
    % (c_sm[0], exp_sm, c_sm[0] / exp_sm - 1.0, r_sm, pf(ok_sm)))
coef, (R4, R2, T1, T2) = C.va_coefficients()
cas = coef['casimir']
eng = E.CONTENTS['composite']
ok_cas = abs(cas['c4'] - eng['c4s']) < 1e-10 and abs(cas['cR'] - eng['cRs']) < 1e-10 and cas['offdiag'] < 1e-10
say('(1) Casimir of X: C2 = %.12f g4^2 + %.12f gR^2 (engine c4s = %.6f, cRs = %.6f; off-diagonal %.1e) -> %s'
    % (cas['c4'], cas['cR'], eng['c4s'], eng['cRs'], cas['offdiag'], pf(ok_cas)))
say('    anomalous-dimension term -3 LambdaS = -12 C2 lambda: 12 C2 = %.6f g4^2 + %.6f gR^2' % (12 * cas['c4'], 12 * cas['cR']))
rng = np.random.default_rng(20260924)
errs = []
for k in range(5):
    phi = rng.normal(size=16)
    X = C.X_from_phi(phi)
    XX = X.conj().T @ X
    d2 = float(np.real(np.trace(XX @ XX)))
    d1 = float(np.real(np.trace(XX))) ** 2
    errs.append(max(abs(C.quartic_value(T1, phi) / d1 - 1.0), abs(C.quartic_value(T2, phi) / d2 - 1.0)))
ok_T = max(errs) < 1e-12
say('(2) T1, T2 against direct (tr X^+X)^2 and tr((X^+X)^2) at 5 random points: max rel. error %.1e -> %s' % (max(errs), pf(ok_T)))
bx = coef['box']
line = {k: bx['alpha'][k] + bx['beta'][k] for k in ('g4_4', 'g4_2gR_2', 'gR_4')}
ok_box = (abs(line['g4_4'] - eng['a44']) < 1e-10 and abs(line['g4_2gR_2'] - eng['a4R']) < 1e-10
          and abs(line['gR_4'] - eng['aRR']) < 1e-10 and bx['proj_residual'] < 1e-10)
say('(3) gauge box 3A projected on (alpha, beta_X): projection residual %.1e' % bx['proj_residual'])
say('    16pi^2 beta_alpha  (box) = %.10f g4^4 %+.10f g4^2 gR^2 %+.10f gR^4'
    % (bx['alpha']['g4_4'], bx['alpha']['g4_2gR_2'], bx['alpha']['gR_4']))
say('    16pi^2 beta_betaX  (box) = %.10f g4^4 %+.10f g4^2 gR^2 %+.10f gR^4'
    % (bx['beta']['g4_4'], bx['beta']['g4_2gR_2'], bx['beta']['gR_4']))
say('(4) nu_R line, lam_s = alpha + beta_X: box = %.10f g4^4 %+.10f g4^2 gR^2 %+.10f gR^4' % (line['g4_4'], line['g4_2gR_2'], line['gR_4']))
say('    engine (hand-derived): a44 = %.10f, a4R = %.10f, aRR = %.10f -> %s' % (eng['a44'], eng['a4R'], eng['aRR'], pf(ok_box)))
okVA = ok_box and ok_cas
say('K-VA: %s   (additional checks: SM doublet %s, tensors %s)' % (pf(okVA), pf(ok_sm), pf(ok_T)))
say('(5) informational: the drafting estimate for the shape box was 2.25 g4^2 (g4^2 - gR^2), i.e. (2.25, -2.25, 0); computed (%.6f, %+.6f, %+.6f)'
    % (bx['beta']['g4_4'], bx['beta']['g4_2gR_2'], bx['beta']['gR_4']))
sc = coef['scalar']
say('(6) informational, for VA: scalar loops, projection residual %.1e' % sc['proj_residual'])
say('    16pi^2 beta_alpha  (scalar) = %.6f alpha^2 %+.6f alpha beta_X %+.6f beta_X^2' % (sc['alpha']['aa'], sc['alpha']['ab'], sc['alpha']['bb']))
say('    16pi^2 beta_betaX  (scalar) = %.6f alpha^2 %+.6f alpha beta_X %+.6f beta_X^2' % (sc['beta']['aa'], sc['beta']['ab'], sc['beta']['bb']))
say('    (O(16) check: the alpha^2 term of beta_alpha should be 2(N+8) = 48 for N = 16)')
say('    (%.0f s)' % (time.time() - t2))
rec['K_VA'] = dict(sm_doublet=dict(box=c_sm[0], expected=exp_sm, residual=r_sm, ok=ok_sm), casimir=cas,
                   tensors_max_rel_error=max(errs), box=bx, nuR_line=line,
                   engine=dict(a44=eng['a44'], a4R=eng['a4R'], aRR=eng['aRR'], c4s=eng['c4s'], cRs=eng['cRs']),
                   scalar=sc, verdict=pf(okVA), additional=pf(ok_sm and ok_T))

# ------------------------------------------------------------------------------------------------------------
allok = ok1 and ok2a and okQ0 and okVA
drv = same and ok2b and ok2c and ok_sm and ok_T
say('\nSUMMARY (frozen criteria): K-PL1 %s | K-PL2 %s | Q.0 %s | K-VA %s  ->  controls %s ; additional checks (engine '
    'identity, driver, tensors) %s ; %.0f s'
    % (pf(ok1), pf(ok2a), pf(okQ0), pf(okVA), 'PASS' if allok else 'FAIL', 'PASS' if drv else 'FAIL', time.time() - T0))
rec['summary'] = dict(controls=('PASS' if allok else 'FAIL'), driver_checks=('PASS' if drv else 'FAIL'),
                      seconds=time.time() - T0)
C.save_json('pl_controls.json', rec)
