"""jl_controls.py -- controls K-J0 ... K-J7 and K-LR1 of the frozen protocol
RESULTS_2026-09-24_adjoint_parity_tests.md (section 5). All must pass before a J or LR verdict counts."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import jl_common as J
J.startup(__file__)
import math, json, time
import numpy as np
from scipy.optimize import minimize

E, PLC = J.E, J.PLC
rng = np.random.default_rng(20260924)
out = dict()
verdicts = dict()


def say(*a):
    print(*a, flush=True)


def verdict(name, ok, detail):
    verdicts[name] = dict(ok=bool(ok), detail=detail)
    say('%s: %s  (%s)' % (name, 'PASS' if ok else 'FAIL', detail))


t0 = time.time()
say('\n==== K-J0: hashes ====')
verdict('K-J0', True, 'frozen prefix and engine sha256 checked at start-up')

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J1: beta-function machinery ====')
va, _ = PLC.va_coefficients()
bx = va['box']
line = (bx['alpha']['g4_4'] + bx['beta']['g4_4'], bx['alpha']['g4_2gR_2'] + bx['beta']['g4_2gR_2'],
        bx['alpha']['gR_4'] + bx['beta']['gR_4'])
dev_a = max(abs(line[0] - 99 / 32), abs(line[1] - 9 / 8), abs(line[2] - 9 / 8),
            abs(va['casimir']['c4'] - 15 / 8), abs(va['casimir']['cR'] - 0.75))
say('  (a) (4,1,2) nu_R-line boxes', [round(x, 12) for x in line], 'Casimirs', va['casimir']['c4'], va['casimir']['cR'])
co2 = J.adjoint_beta_coeffs(n=2)
co4 = J.adjoint_beta_coeffs(n=4)
phi3 = rng.normal(size=3); A3 = sum(c * T for c, T in zip(phi3, co2['T']))
phi15 = rng.normal(size=15); A15 = sum(c * T for c, T in zip(phi15, co4['T']))
inv_dev = max(abs(PLC.quartic_value(co2['T1'], phi3) - np.real(np.trace(A3 @ A3)) ** 2),
              abs(PLC.quartic_value(co4['T1'], phi15) - np.real(np.trace(A15 @ A15)) ** 2),
              abs(PLC.quartic_value(co4['T2'], phi15) - np.real(np.trace(A15 @ A15 @ A15 @ A15))))
dev_b = abs(co2['scalar']['11'][0] - 22.0)
say('  (b) SU(2) adjoint: scalar loop coefficient %.12f (O(3): 22), C2 = %.12f, C2(SU(4) adj) = %.12f; '
    'invariant-tensor check %.2e' % (co2['scalar']['11'][0], co2['C2'], co4['C2'], inv_dev))
g2, gY = 0.61, 0.37
cS, rS = PLC.sm_doublet_box(g2, gY)
dev_c = abs(cS[0] - 3 / 8 * (2 * g2 ** 4 + (g2 * g2 + gY * gY) ** 2))
say('  (c) SM doublet box %.12f vs (3/8)(2g^4+(g^2+g\'^2)^2) = %.12f' % (cS[0], 3 / 8 * (2 * g2 ** 4 + (g2 * g2 + gY * gY) ** 2)))
say('  SU(4) adjoint: gauge box (c1, c2) = (%.10f, %.10f), projection residual %.1e; scalar loop 11 %s 12 %s 22 %s'
    % (co4['box'][0], co4['box'][1], co4['proj_residual'], co4['scalar']['11'], co4['scalar']['12'], co4['scalar']['22']))
ok1 = dev_a < 1e-10 and dev_b < 1e-9 and dev_c < 1e-10 and inv_dev < 1e-10 and abs(co2['C2'] - 2) < 1e-12 \
    and abs(co4['C2'] - 4) < 1e-12
verdict('K-J1', ok1, 'dev (a) %.1e (b) %.1e (c) %.1e, invariants %.1e' % (dev_a, dev_b, dev_c, inv_dev))
out['K-J1'] = dict(line=line, casimir=va['casimir'], su2_scalar=co2['scalar']['11'].tolist(), su4_box=co4['box'].tolist(),
                   su4_scalar={k: v.tolist() for k, v in co4['scalar'].items()}, C2_su4=co4['C2'], sm_box=float(cS[0]))

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J2: analytic gradients vs central differences ====')
worst = 0.0
for trial in range(4):
    pr = {k: float(rng.normal()) for k in J.PKEYS}
    pr.update({k: float(rng.normal()) for k in J.LRKEYS})
    pr.update(b=abs(float(rng.normal())) + 0.3, gam=float(rng.normal()) * 0.2, m2c=1.0)
    p = J.params(**pr)
    for fun, dim in ((J.vj, 20), (J.vlr, 37), (J.vcone, 20)):
        z = rng.normal(size=dim) * 0.7
        g = fun(z, p)[1]
        gf = J.fd_grad(fun, z, p, h=1e-6)
        rel = float(np.max(np.abs(g - gf)) / max(1.0, np.max(np.abs(g))))
        worst = max(worst, rel)
verdict('K-J2', worst < 1e-6, 'worst relative gradient error %.2e' % worst)
out['K-J2'] = worst

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J3: heavy-adjoint exchange (D1, D2) ====')
def min_over_adjoints(fun, X, p):
    def f(y, p):
        z = np.concatenate([y, X.real.ravel(), X.imag.ravel()])
        V, g = fun(z, p)
        return V, g[:4]
    best = None
    for y0 in (np.zeros(4), rng.normal(size=4) * 1e-3):
        r = minimize(f, y0, args=(p,), jac=True, method='L-BFGS-B', options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14))
        if best is None or r.fun < best.fun:
            best = r
    return float(best.fun)

M2 = 1.0e4
cA, cT = 0.3, 0.2
devs = []
for (x, y) in ((1.0, 0.0), (1.0, 0.5), (0.8, 0.8), (0.3, 1.1)):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y
    t = x * x + y * y; q = x ** 4 + y ** 4
    p = J.params(mX2=0.0, alpha=0.0, beta=0.0, mA2=M2, mT2=M2, lA1=0.5, lT=0.5,
                 muA=2 * math.sqrt(cA * M2), muT=2 * math.sqrt(cT * M2))
    Vn = min_over_adjoints(J.vj, X, p)
    Va = -cA * (q - t * t / 4) - cT * (q - t * t / 2)
    devs.append(abs(Vn - Va) / abs(Va))
    # cone: H = composite(X), z = t, delta = det(X^+X)/t^2
    pc = J.params(m2c=0.0, b=0.0, gam=0.0, mA2=M2, mT2=M2, lA1=0.5, lT=0.5, muA=math.sqrt(cA * M2), muT=math.sqrt(cT * M2))
    Vc = min_over_adjoints(J.vcone, X, pc)
    dl = (x * x * y * y) / t ** 2
    Vca = -t ** 4 * (cA * (0.75 - 2 * dl) + cT * (0.5 - 2 * dl))
    devs.append(abs(Vc - Vca) / abs(Vca))
    say('  x=%.2f y=%.2f  linear: numeric %.9f analytic %.9f | cone: numeric %.9f analytic %.9f'
        % (x, y, Vn, Va, Vc, Vca))
verdict('K-J3', max(devs) < 1e-3, 'worst relative deviation %.2e (M^2 = 1e4)' % max(devs))
out['K-J3'] = max(devs)

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J4: stabiliser dimensions ====')
Z2 = np.zeros((2, 2)); Z42 = np.zeros((4, 2))
AS = np.diag(0.7 * J.A31).astype(complex); TS = np.diag([0.3, -0.3]).astype(complex)
dSM = J.stab_dim(AS, Z2, TS, Z42, J.Xprod(3, 0, 2.0))
dline = J.stab_dim(AS, Z2, TS, Z42, Z42)
Xsp = np.zeros((4, 2), complex); Xsp[0, 0] = Xsp[1, 1] = 1.0
dsp = J.stab_dim(np.zeros((4, 4)), Z2, Z2, Z42, Xsp)
danti = J.stab_dim(AS, Z2, TS, Z42, J.Xprod(0, 0, 2.0))
dLR = J.stab_dim(AS, Z2, TS, Z42 * 0, J.Xprod(3, 0, 2.0))
dmirror = J.stab_dim(AS, TS, Z2, J.Xprod(3, 0, 2.0), Z42)
say('  SM %d (expect 12), line %d (expect 13), spread %d (recorded), anti %d (recorded, < 12), LR R-side SM %d, '
    'mirror %d' % (dSM, dline, dsp, danti, dLR, dmirror))
c1 = J.classify_J(0.7 * J.A31, 0.3, J.Xprod(3, 0, 2.0)); c2 = J.classify_J(0.7 * J.A31, 0.3, J.Xprod(0, 0, 2.0))
c3 = J.classify_J(np.zeros(4), 0.0, Xsp)
say('  classify: aligned %s, anti %s, spread %s' % (c1['cls'], c2['cls'], c3['cls']))
ok4 = dSM == 12 and dline == 13 and danti < 12 and dLR == 12 and dmirror == 12 and c1['cls'] == 'SM' \
    and c2['cls'] == 'ANTI' and c3['cls'] == 'SPREAD'
verdict('K-J4', ok4, 'SM %d, line %d, spread %d, anti %d' % (dSM, dline, dsp, danti))
out['K-J4'] = dict(SM=dSM, line=dline, spread=dsp, anti=danti, LR=dLR, mirror=dmirror)

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J5: cone identities (D2) ====')
worst5 = 0.0
for trial in range(20):
    X = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    H = J.composite(X)
    HH, C, B = J.cone_bilinears(H)
    t = float(np.sum(np.abs(X) ** 2)); P = X.conj().T @ X
    dl = float(np.real(np.linalg.det(P))) / t ** 2
    HtH = H.conj().T @ H
    checks = [(np.real(np.trace(HH)), t ** 2), (np.real(np.trace(HtH @ HtH)), t ** 4 * (1 - 2 * dl) ** 2),
              (np.real(np.trace(C @ C)), t ** 4 * (1 - 2 * dl)), (np.real(np.trace(B @ B)), t ** 4 * (1 - 2 * dl)),
              (np.real(np.trace(C)), t ** 2), (np.real(np.trace(B)), t ** 2),
              (np.real(np.trace(C @ C)) - np.real(np.trace(C)) ** 2 / 4, t ** 4 * (0.75 - 2 * dl)),
              (np.real(np.trace(B @ B)) - np.real(np.trace(B)) ** 2 / 2, t ** 4 * (0.5 - 2 * dl))]
    for v, w in checks:
        worst5 = max(worst5, abs(v - w) / max(1.0, abs(w)))
    assert np.allclose(H, H.T)
verdict('K-J5', worst5 < 1e-12, 'worst relative deviation %.2e over 20 random X' % worst5)
out['K-J5'] = worst5

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J7: minimiser ====')
L1a, L1b = J.lock_L1()
p = J.params(alpha=L1a, beta=L1b, mA2=1.0, mT2=1.0, muA=0.0, muT=0.0)
r = J.solve_point('J', p, rng)
Vex = -1.0 / (4 * (L1a + L1b / 2))
say('  (a) decoupled X, L1: vacuum %s, V = %.12f, expected spread V = %.12f' % (r['cls'], r['V'], Vex))
ok7a = r['cls'] == 'SPREAD' and abs(r['V'] - Vex) < 1e-8 * abs(Vex)
ok7b = True
rows7 = []
for l2 in (-0.4, -0.2, 0.2, 0.4):
    pa = J.params(mA2=-1.0, lA1=0.5, lA2=l2, a3=0.0)
    f = lambda y, p: (lambda a: J._VA(a, p))(J.BD @ y)
    def fA(y, p):
        V, g = J._VA(J.BD @ y, p)
        return V, J.BD.T @ g
    best = None
    for _ in range(20):
        rr = minimize(fA, rng.normal(size=3), args=(pa,), jac=True, method='L-BFGS-B',
                      options=dict(maxiter=5000, ftol=1e-16, gtol=1e-13))
        if best is None or rr.fun < best.fun:
            best = rr
    a = J.BD @ best.x
    # run 1 used an orbit test that could not tell (3,1) from (2,2) (both have two small sorted gaps); fixed in run 2
    orbit = J.orbit_of(a)
    V31 = -1.0 / (4 * (0.5 + 7 * l2 / 12)); V22 = -1.0 / (4 * (0.5 + l2 / 4))
    exp_orbit = '31' if l2 < 0 else '22'
    Vexp = min(V31, V22)
    rows7.append((l2, orbit, float(best.fun), Vexp))
    ok7b = ok7b and orbit == exp_orbit and abs(best.fun - Vexp) < 1e-9
    say('  (b) lambda_2 = %+.1f: orbit %s (expected %s), V = %.10f, analytic %.10f' % (l2, orbit, exp_orbit, best.fun, Vexp))
verdict('K-J7', ok7a and ok7b, '(a) %s (b) %s' % (ok7a, ok7b))
out['K-J7'] = dict(a=dict(cls=r['cls'], V=r['V'], Vexp=Vex), b=rows7)

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-LR1: parity facts (fst_check2 basis) ====')
FO = J.finite_objects()
Gam = FO['Gam']
Pm = Gam[6] @ Gam[7] @ Gam[8]
Pi = np.linalg.inv(Pm)
c6 = max(float(np.max(np.abs(Pm @ G - G @ Pm))) for G in FO['so6'])
def span_res(Gs, M):
    A = np.array([np.concatenate([g.real.ravel(), g.imag.ravel()]) for g in Gs]).T
    v = np.concatenate([M.real.ravel(), M.imag.ravel()])
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    return float(np.linalg.norm(A @ c - v) / np.linalg.norm(v))
sw1 = max(span_res(FO['suR'], Pm @ G @ Pi) for G in FO['suL'])
sw2 = max(span_res(FO['suL'], Pm @ G @ Pi) for G in FO['suR'])
anti = bool(np.allclose(Pm @ FO['chi'], -FO['chi'] @ Pm))
say('  |[P, spin(6)]| max = %.2e ; P su(2)_L P^-1 in su(2)_R residual %.2e ; P su(2)_R P^-1 in su(2)_L residual %.2e ; '
    'P anticommutes with chirality: %s' % (c6, sw1, sw2, anti))
verdict('K-LR1', c6 < 1e-10 and sw1 < 1e-10 and sw2 < 1e-10 and anti, 'spin(6) %.1e, swap %.1e/%.1e' % (c6, sw1, sw2))
out['K-LR1'] = dict(so6=c6, swapLR=sw1, swapRL=sw2, anticommutes_chirality=anti)

# ------------------------------------------------------------------------------------------------------------------
say('\n==== K-J6: engine and content swap ====')
A_REF = json.loads((J.RESULTS / 'pt_A_run.json').read_text(encoding='utf-8'))['central']
cfg = E.default_cfg()
root, rows = J.fit_pipeline(cfg, log=say)
dev6 = max(abs(root['n'] - A_REF['n']) / A_REF['n'], abs(root['Mt'] - A_REF['Mt']) / A_REF['Mt'],
           abs(root['mR'] - A_REF['mR']) / A_REF['mR'], abs(root['Lambda'] - A_REF['Lambda']) / A_REF['Lambda'],
           abs(root['g'] - A_REF['g']) / A_REF['g'])
say('  re-fit: n* = %.10f (A %.10f), M_t = %.6f (A %.6f), m_R = %.6e, Lambda = %.6e, g = %.8f ; worst rel dev %.2e'
    % (root['n'], A_REF['n'], root['Mt'], A_REF['Mt'], root['mR'], root['Lambda'], root['g'], dev6))
r0 = E.evaluate(root['n'], cfg, root['x'])
with J.swap_content(J.SC_COMPOSITE) as new:
    r1 = E.evaluate(root['n'], cfg, root['x'])
    bsame = float(np.max(np.abs(np.array(new['b']) - np.array(J.E.CONTENTS['composite']['b']))))
swapdev = max(abs(r0['Mt'] - r1['Mt']), abs(r0['Mh'] - r1['Mh']), abs(r0['mR'] - r1['mR']) / r0['mR'])
yps = r0['yps_m']
g4R, gLR, gRR, lamsR = yps[0], yps[1], yps[2], yps[8]
say('  swap with the unchanged list: max deviation %.2e ; couplings at m_R: g4 = %.8f, gL = %.8f, gR = %.8f, '
    'lambda_s(m_R) = %.8f' % (swapdev, g4R, gLR, gRR, lamsR))
with J.swap_content(J.SC_J) as nj:
    bJ = list(nj['b'])
with J.swap_content(J.SC_LR) as nl:
    bLR = list(nl['b'])
say('  one-loop b (4, L, R): composite %s ; J %s ; LR %s' % (np.round(E.CONTENTS['composite']['b'], 6),
                                                          np.round(bJ, 6), np.round(bLR, 6)))
verdict('K-J6', dev6 < 1e-4 and swapdev < 1e-12, 'A re-fit worst rel dev %.2e, swap dev %.1e' % (dev6, swapdev))
out['K-J6'] = dict(nstar=root['n'], Mt=root['Mt'], mR=root['mR'], Lambda=root['Lambda'], g=root['g'], dev=dev6,
                   swapdev=swapdev, g4_mR=g4R, gL_mR=gLR, gR_mR=gRR, lam_s_mR=lamsR, b_J=bJ, b_LR=bLR,
                   neutrino=root.get('neutrino'), x=list(root['x']))

say('\nSUMMARY controls: ' + '  '.join('%s %s' % (k, 'PASS' if v['ok'] else 'FAIL') for k, v in verdicts.items()))
say('all controls pass: %s ; time %.1f s' % (all(v['ok'] for v in verdicts.values()), time.time() - t0))
out['verdicts'] = verdicts
J.save_json('jl_controls.json', out)
