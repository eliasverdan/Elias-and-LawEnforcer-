"""TS-N2 checks C2-C5 (C1 is sm_test.py, W1's file copied unchanged) and engine controls.
Usage: python tsn2_checks.py > tsn2_checks_run1_output.txt
"""
import hashlib
import math
import os
import sys

import numpy as np

import lr_model as lr
from tsn2_engine import Engine, K16, sm_inputs

HERE = os.path.dirname(os.path.abspath(__file__))
print('protocol sha256 (whole file at run time):',
      hashlib.sha256(open(os.path.join(HERE, '..', 'TSN2_PROTOCOL.txt'), 'rb').read()).hexdigest())
print('python', sys.version.split()[0], 'numpy', np.__version__)
E = Engine(verbose=True)
M = E.M; B = E.B; IDX = lr.IDX
rng = np.random.default_rng(20261112)
print('basis K =', B.K, '; fit residuals: worst %.2e (scalar %.2e)' % (max(M.res.values()), M.res['scalar']))
print('norm-only quartic N = (x.x)^2/4 = (tr Phi^dag Phi + tr D_L^dag D_L + tr D_R^dag D_R)^2 in the basis:')
print('   ', {n: round(float(v), 12) for n, v in zip(B.names, E.cN) if abs(v) > 1e-12}, ' residual %.1e' % E.cN_res)
print('Yukawa gauge invariance (all generators, all structures): %.1e' % lr.yukawa_invariance(M))
print('gauge b (16 pi^2 dg/dt = -b g^3):', {k: round(float(v), 10) for k, v in E.b.items()})
print('Y2 (rows P, L, R; columns ht, yn, f):', np.round(E.Y2, 10).tolist())
print('C2 (rows P, L, R; columns L, R, B):', np.round(E.C2, 10).tolist())
print('Yukawa polynomial: fit residual %.1e, projection residual/leak %.1e' % (E.yuk_fit_res, E.yuk_proj_res))
print('  gauge coefficients k[o, f] (beta_o contains -k g_f^2 y_o; rows ht, yn, f1, f2, f3; columns 3, L, R, B):')
print('  ', np.round(E.ygauge, 10).tolist())
names_y = ['ht', 'yn', 'f1', 'f2', 'f3']
for o in range(5):
    terms = ['%+.6g %s' % (cf, '*'.join(names_y[i] for i in mono)) for cf, mono in zip(E.ycoef[o], E.monos) if abs(cf) > 1e-9]
    print('  16 pi^2 beta(%s) = %s - gauge' % (names_y[o], ' '.join(terms)))
w = 0.0
for _ in range(5):
    yv = rng.uniform(-1, 1, size=5); g = {k: rng.uniform(0.2, 1.2) for k in ('3', 'L', 'R', 'B')}
    d, r = E.yuk_direct(yv, g)
    w = max(w, np.abs(d - E.yuk_beta(yv, g['3'], g['L'], g['R'], g['B'])).max())
print('  polynomial against betacore.yukawa_beta_matrices at 5 random points: %.1e' % w)
w = 0.0
for _ in range(5):
    c = rng.normal(size=B.K); yv = rng.uniform(-1, 1, size=5); gL, gR, gB = rng.uniform(0.2, 1.2, size=3)
    w = max(w, np.abs(E.beta_c(c, gL, gR, gB, yv) - E.beta_c_model(c, gL, gR, gB, yv)).max())
print('fast beta_c against betacore.Model.beta_c at 5 random points: %.1e' % w)
ok = {}

# ---------------------------------------------------------------- C2
print('\n===== C2: gauge term along NEUTRAL and the NEUTRAL/charge-breaking separation =====')
zero = np.zeros(B.K); y0 = np.zeros(5)
worst = 0.0; worst2 = 0.0; worst3 = 0.0
for trial in range(6):
    g, gB = rng.uniform(0.2, 1.2, size=2)
    if trial == 0:
        s = sm_inputs(3.162e13); g, gB = s['g'], s['gB']
    bg = E.beta_c(zero, g, g, gB, y0)                               # pure-gauge g^4 part of 16 pi^2 dc/dt
    eng = bg @ E.named_vals['NEUTRAL_R']
    cf = 1.5 * (2 * g ** 4 + 4 * (g * g + gB * gB) ** 2) / 4.0
    direct = 1.5 * np.sum(E.vec_masses(E.nR, g, g, gB) ** 2)
    engCB = bg @ E.named_vals['CB_R']
    cfCB = 1.5 * (8 * g ** 4 + 4 * gB ** 4) / 4.0
    rho2 = bg[IDX['rho2R']]
    # V(CB) - V(NEUTRAL) at |x| = 1: I_rho2R(CB) - I_rho2R(NEUTRAL) = 1/4, all other basis values equal?
    dv = E.named_vals['CB_R'] - E.named_vals['NEUTRAL_R']
    print('  g = %.5f gB = %.5f: engine %.12f, (3/2)(1/4) x TS-N1 closed form %.12f, direct (3/2) tr M_V^4 %.12f' %
          (g, gB, eng, cf, direct))
    print('      CB: engine %.12f, (3/2)(1/4)(8 g^4 + 4 gB^4) %.12f ; gauge part of 16 pi^2 beta(rho2R) = %.12f,'
          ' 3 g^2 (g^2 - 4 gB^2) = %.12f' % (engCB, cfCB, rho2, 3 * g * g * (g * g - 4 * gB * gB)))
    worst = max(worst, abs(eng - cf), abs(eng - direct), abs(engCB - cfCB))
    worst2 = max(worst2, abs(rho2 - 3 * g * g * (g * g - 4 * gB * gB)))
    worst3 = max(worst3, abs((engCB - eng) - 0.25 * rho2), abs((engCB - eng) - 1.5 * (-2 * g * g * (4 * gB * gB - g * g)) / 4))
print('  basis values CB_R - NEUTRAL_R (the only non-zero entry should be rho2R = 1/4):',
      {n: round(float(v), 12) for n, v in zip(B.names, dv) if abs(v) > 1e-12})
print('  normalisation: the unit sphere here is |x| = 1, tr D^dag D = 1/2; TS-N1 has tr D^dag D = 1; factor (1/2)^2.')
print('  worst deviations: NEUTRAL/CB gauge terms %.1e; beta(rho2R) gauge part vs 3 g^2 (g^2 - 4 gB^2) %.1e;' % (worst, worst2))
print('  [gauge term CB - NEUTRAL] vs (1/4) beta(rho2R) and vs (3/2)(1/4)(-TS-N1 difference): %.1e' % worst3)
ok['C2'] = max(worst, worst2, worst3) < 1e-10
print('  C2', 'PASS' if ok['C2'] else 'FAIL')

# ---------------------------------------------------------------- C3
print('\n===== C3: published one-loop equations (Chauhan-Dev-Mohapatra-Zhang, as quoted in L_literature.txt) =====')
print('  basis change: the engine basis is the potential of L_literature L2.1 term by term (lam1..4, rho1..4, alpha1..3,')
print('  beta1..3) with canonical complex fields; rho1 = c[rho1R], rho2 = c[rho2R], alpha1 = c[al1R], alpha2 = c[al2Rr],')
print('  alpha3 = c[al3R], lambda_i = c[lam_i(r)]. The published set has no Delta_L and no Majorana Yukawa: the engine is')
print('  evaluated with every coupling that contains Delta_L set to zero and f = y_nu = 0.')

def lit(l1, l2, l3, l4, r1, r2, a1, a2, a3, gL, gR, gB, ht):
    b = {}
    b['rho1'] = (3 * (3 * gR ** 4 + 4 * gR ** 2 * gB ** 2 + 2 * gB ** 4) + 2 * (2 * a1 ** 2 + 8 * a2 ** 2 + 2 * a1 * a3 + a3 ** 2)
                 + 28 * r1 ** 2 + 16 * r2 ** 2 - 12 * r1 * (2 * gR ** 2 + gB ** 2) + 16 * r1 * r2)
    b['rho2'] = 3 * gR ** 2 * (gR ** 2 - 4 * gB ** 2) - a3 ** 2 + 12 * r2 * (2 * r1 + r2) - 12 * r2 * (2 * gR ** 2 + gB ** 2)
    b['alpha1'] = (6 * gR ** 4 + 4 * a1 ** 2 + 16 * a2 ** 2 + a3 ** 2 + 4 * a1 * (5 * l1 + 2 * l3) + 48 * a2 * l4
                   + 8 * a3 * (l1 + l3) + 8 * a1 * (2 * r1 + r2) + 2 * a3 * (3 * r1 + 4 * r2)
                   - 1.5 * a1 * (3 * gL ** 2 + 11 * gR ** 2 + 4 * gB ** 2) + 6 * a1 * ht ** 2)
    b['alpha3'] = (4 * a3 ** 2 - 1.5 * a3 * (3 * gL ** 2 + 11 * gR ** 2 + 4 * gB ** 2) + 8 * a1 * a3 + 4 * a3 * (l1 - 2 * l3)
                   + 4 * a3 * (r1 - 2 * r2) + 6 * a3 * ht ** 2)
    b['lambda1'] = (3 / 8 * (3 * gL ** 4 + 2 * gL ** 2 * gR ** 2 + 3 * gR ** 4) + 16 * (2 * l1 ** 2 + 4 * l2 ** 2 + l3 ** 2 + 3 * l4 ** 2)
                    + 3 * a1 ** 2 + 3 * a1 * a3 + 5 / 4 * a3 ** 2 - 6 * ht ** 4 - 9 * l1 * (gL ** 2 + gR ** 2) + 16 * l1 * l3
                    + 12 * l1 * ht ** 2)
    return b

ENG = {'rho1': 'rho1R', 'rho2': 'rho2R', 'alpha1': 'al1R', 'alpha3': 'al3R', 'lambda1': 'lam1'}
VARS = ['l1', 'l2', 'l3', 'l4', 'r1', 'r2', 'a1', 'a2', 'a3', 'gL', 'gR', 'gB', 'ht']

def eng(p):
    c = np.zeros(B.K)
    c[IDX['lam1']] = p['l1']; c[IDX['lam2r']] = p['l2']; c[IDX['lam3']] = p['l3']; c[IDX['lam4r']] = p['l4']
    c[IDX['rho1R']] = p['r1']; c[IDX['rho2R']] = p['r2']; c[IDX['al1R']] = p['a1']; c[IDX['al2Rr']] = p['a2']
    c[IDX['al3R']] = p['a3']
    bt = E.beta_c_model(c, p['gL'], p['gR'], p['gB'], np.array([p['ht'], 0, 0, 0, 0.0]))
    return {k: bt[IDX[v]] for k, v in ENG.items()}, bt

# (a) random points, whole expression
worst = {k: 0.0 for k in ENG}
for _ in range(8):
    p = {v: rng.uniform(-1, 1) for v in VARS}
    e, bt = eng(p); l = lit(**p)
    for k in ENG:
        worst[k] = max(worst[k], abs(e[k] - l[k]))
print('  (a) whole right-hand sides at 8 random points, max |engine - published|:',
      {k: '%.2e' % v for k, v in worst.items()})

# (b) coefficient by coefficient: second-order Taylor coefficients of both polynomials in the 13 variables
def coeffs(fn):
    """fn: dict of vars -> dict of outputs; returns for each output the coefficients of all monomials of degree <= 4
    in (couplings; g^2 enter squared) by exact finite differences on a quadratic form in u = (quartics, g^2, ht^2)."""
    U = ['l1', 'l2', 'l3', 'l4', 'r1', 'r2', 'a1', 'a2', 'a3', 'gL2', 'gR2', 'gB2', 'ht2']
    def at(u):
        p = {k: u[i] for i, k in enumerate(U[:9])}
        p['gL'] = math.sqrt(u[9]); p['gR'] = math.sqrt(u[10]); p['gB'] = math.sqrt(u[11]); p['ht'] = math.sqrt(u[12])
        return fn(p)
    n = len(U); out = {}
    base = np.zeros(n)
    f0 = at(base)
    e = np.eye(n)
    f1 = [at(e[i]) for i in range(n)]
    f2 = [at(2 * e[i]) for i in range(n)]
    for k in f0:
        co = {}
        for i in range(n):
            # f(s e_i) = a s + b s^2 (no constant): a = 2 f(1) - f(2)/2, b = f(2)/2 - f(1)
            a = 2 * f1[i][k] - f2[i][k] / 2; b = f2[i][k] / 2 - f1[i][k]
            if abs(a) > 1e-9:
                co[(U[i],)] = a
            if abs(b) > 1e-9:
                co[(U[i], U[i])] = b
        for i in range(n):
            for j in range(i + 1, n):
                fij = at(e[i] + e[j])[k]
                cij = fij - f1[i][k] - f1[j][k]
                if abs(cij) > 1e-9:
                    co[(U[i], U[j])] = cij
        out[k] = co
    return out

ce = coeffs(lambda p: eng(p)[0]); cl = coeffs(lambda p: lit(**p))
nbad = 0
for k in ENG:
    keys = sorted(set(ce[k]) | set(cl[k]))
    bad = [(kk, ce[k].get(kk, 0.0), cl[k].get(kk, 0.0)) for kk in keys if abs(ce[k].get(kk, 0.0) - cl[k].get(kk, 0.0)) > 1e-8]
    nbad += len(bad)
    print('  (b) 16 pi^2 beta(%s): %d monomials in the engine, %d in the published form, %d differ' %
          (k, len(ce[k]), len(cl[k]), len(bad)))
    print('      engine: ' + ' '.join('%+.6g %s' % (v, '*'.join(kk)) for kk, v in sorted(ce[k].items())))
    for kk, a, b in bad:
        print('      DIFFERENCE at %-12s engine %+.8f published (as transcribed) %+.8f' % ('*'.join(kk), a, b))
# other couplings generated in the engine from this start? (a check that the published set closes)
p = {v: rng.uniform(-1, 1) for v in VARS}
e, bt = eng(p)
others = {B.names[m]: float(bt[m]) for m in range(B.K) if B.names[m] not in ENG.values() and abs(bt[m]) > 1e-10
          and B.names[m] not in ('lam2r', 'lam3', 'lam4r', 'al2Rr')}
print('  couplings outside the published set that the engine generates from a Delta_R + Phi start:', others)
# gauge beta functions of the published model (no Delta_L): b_R = 7/3, b_BL = -11/3
print('  gauge running, engine (with Delta_L): b_L = %.6f, b_R = %.6f, b_B = %.6f; published without Delta_L:' %
      (E.b['L'], E.b['R'], E.b['B']))
print('     b_R = 7/3 (Delta_L does not carry SU(2)_R: same), b_BL = -11/3 (engine minus the Delta_L part: %.6f)' %
      (E.b['B'] + 1.0))
ok['C3'] = (nbad == 0)
print('  C3', 'PASS (every coefficient agrees)' if ok['C3'] else 'DIFFERENCES FOUND: see lines above; to be resolved')

# ---------------------------------------------------------------- C4
print('\n===== C4: the flow at the boundary =====')
cN = E.cN
# decomposition of a coupling vector into its part along N and the rest, by the Gram matrix of the invariants on
# random points (any fixed complement works for the statement; printed components are in the named basis)
def beta_boundary(lN, g, gB, yv):
    return E.beta_c(lN * cN, g, g, gB, yv)
# (i) scalar loops alone: beta proportional to cN
w = 0.0
for lN in (0.003, 0.1, 0.6, 1.0):
    bt = beta_boundary(lN, 0.0, 0.0, np.zeros(5))
    k = (bt @ cN) / (cN @ cN)
    w = max(w, np.abs(bt - k * cN).max() / abs(k))
    print('  g = y = 0, lam_N = %.3f: 16 pi^2 beta = %.10f x N, relative remainder %.1e; (n+8) 4 lam_N^2 /2 with n = 20: %.10f' %
          (lN, k, np.abs(bt - k * cN).max() / abs(k), 28 * 4 * lN ** 2 / 2))
c4a = w < 1e-10
# (ii) polynomial structure of the non-norm part: beta(lN, u) with u = (g^2, gB^2, y^2...) ; test
#      beta_nonnorm = Q(u, u) + lN * L(u), no lN^2 term, by exact differences
def nonnorm(bt):
    # remove the component along cN in the engine's coordinates
    return bt - (bt @ cN) / (cN @ cN) * cN
g, gB = 0.55, 0.62; yv = np.array([0.45, 0.3, 0.2, 0.25, 0.5])
b0 = beta_boundary(0.0, g, gB, yv); b1 = beta_boundary(0.1, g, gB, yv); b2 = beta_boundary(0.2, g, gB, yv)
quad = nonnorm(b2 - 2 * b1 + b0)                      # the lN^2 coefficient x 0.02
lin = nonnorm(b1 - b0) / 0.1
print('  non-norm part of beta at the boundary, generic g, gB, Yukawas: lam_N^2 coefficient max %.1e (should vanish);' %
      (np.abs(quad).max() / 0.02))
print('  lam_N-independent part (g^4 and Yukawa^4 terms):')
print('     ', {n: round(float(v), 8) for n, v in zip(B.names, nonnorm(b0)) if abs(v) > 1e-10})
print('  part linear in lam_N (lam_N x g^2 and lam_N x Yukawa^2: the anomalous dimensions differ between Phi and Delta):')
print('     ', {n: round(float(v), 8) for n, v in zip(B.names, lin) if abs(v) > 1e-10})
# homogeneity of the lam_N-independent part: degree 2 in (g^2, y^2)
s = 1.7
b0s = beta_boundary(0.0, g * math.sqrt(s), gB * math.sqrt(s), yv * math.sqrt(s))
hom = np.abs(b0s - s * s * b0).max()
lins = nonnorm(beta_boundary(0.1, g * math.sqrt(s), gB * math.sqrt(s), yv * math.sqrt(s)) - b0s) / 0.1
hom2 = np.abs(lins - s * lin).max()
print('  homogeneity: lam_N-independent part of degree 2 in (g^2, y^2) to %.1e; linear part of degree 1 to %.1e' % (hom, hom2))
# gauge^4 x Yukawa^4 cross terms absent: beta0(g, y) = beta0(g, 0) + beta0(0, y)
cross = np.abs(b0 - beta_boundary(0.0, g, gB, np.zeros(5)) - beta_boundary(0.0, 0.0, 0.0, yv)).max()
print('  lam_N-independent part = [gauge only] + [Yukawa only] to %.1e' % cross)
ok['C4'] = c4a and np.abs(quad).max() / 0.02 < 1e-10 and hom < 1e-10 and hom2 < 1e-10 and cross < 1e-10
print('  C4', 'PASS' if ok['C4'] else 'FAIL',
      '(with g = y = 0 the flow stays on N; the non-norm flow is [g^4] + [Yukawa^4] + lam_N x [g^2, Yukawa^2] terms)')

# ---------------------------------------------------------------- C5
print('\n===== C5: the beta functional against its expansion on the basis at 25 fresh random points =====')
worst = 0.0
for trial in range(25):
    x = rng.normal(size=20)
    c = rng.normal(size=B.K) * 0.3
    gL, gR, gB = rng.uniform(0.2, 1.2, size=3); yv = rng.uniform(-1, 1, size=5)
    C4 = B.tensor(c)
    Hs = 12.0 * np.einsum('abcd,c,d->ab', C4, x, x)
    grad = 4.0 * np.einsum('abcd,b,c,d->a', C4, x, x, x)
    gv = np.array([gL] * 3 + [gR] * 3 + [gB])
    U = (E.gens @ x) * gv[:, None]; MV = U @ U.T
    fam = [np.array([0, 0, yv[2]]), np.array([0, 0, yv[3]]), np.array([yv[0], yv[1], yv[4]])]
    ferm = 0.0
    for cp in fam:
        MF = sum(cp[i] * np.tensordot(x, lr.YT[s], 1) for i, s in enumerate(('ht', 'yn', 'f')))
        MM = MF @ MF.conj().T
        ferm += np.trace(MM @ MM).real
    ysum2 = sum(cp ** 2 for cp in fam)
    gam = E.Y2 @ ysum2 - 3.0 * (E.C2 @ np.array([gL ** 2, gR ** 2, gB ** 2]))
    wf = sum(gam[i] * (x[lr.SL[gname]] @ grad[lr.SL[gname]]) for i, gname in enumerate(lr.GROUPS))
    direct = 0.5 * np.sum(Hs * Hs) + 1.5 * np.sum(MV * MV) - ferm + wf
    fitted = E.beta_c_model(c, gL, gR, gB, yv) @ B.val(x)
    worst = max(worst, abs(direct - fitted) / max(abs(direct), 1e-30))
print('  max relative residual |direct functional - fitted expansion| at 25 random (field, coupling) points: %.2e' % worst)
print('  fit residuals of the structure constants (betacore.Model.fit): worst %.2e over %d fits' %
      (max(M.res.values()), len(M.res)))
ok['C5'] = worst < 1e-10 and max(M.res.values()) < 1e-10
print('  C5', 'PASS' if ok['C5'] else 'FAIL')

# ---------------------------------------------------------------- symmetry of the flow
print('\n===== controls: symmetries of the flow from the norm-only start =====')
PMs = np.load(os.path.join(HERE, 'parity_matrices_named.npy'))
for label, yv in (('gauge + h_t + y_nu + f (S)', np.array([0.45, 0.45, 0.0, 0.0, 0.5])),
                  ('gauge + h_t + y_nu + f (D)', np.array([0.45, 0.45, 0.5, 0.5, 0.5]))):
    c = 0.1 * cN.copy(); g, gB = 0.55, 0.62
    for _ in range(200):
        c = c - 0.02 * E.beta_c(c, g, g, gB, yv) / K16
    # invariance of V under parity: c must be a fixed vector of the transposed action; test on field points
    wP = wC = wCP = 0.0
    for _ in range(5):
        x = rng.normal(size=20)
        v = c @ B.val(x)
        wP = max(wP, abs(c @ B.val(lr.parity_P(x)) - v)); wC = max(wC, abs(c @ B.val(lr.parity_C(x)) - v))
        wCP = max(wCP, abs(c @ B.val(lr.cp(x)) - v))
    print('  %s, 4 e-folds down: V(Px) - V(x) %.1e, V(Cx) - V(x) %.1e, V(CPx) - V(x) %.1e' % (label, wP, wC, wCP))
    print('     couplings generated:', {n: round(float(v), 8) for n, v in zip(B.names, c) if abs(v) > 1e-12})
print('\nsummary of checks:', ok)
