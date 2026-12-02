"""dt4_diag_rg.py -- T4 diagnostic (recorded, not a protocol control): one-loop RG consistency of the matching module
dt4_match at Test M's central matching point.

If the matching is complete and consistent with the running, then at one loop
    d lambda_eff^{1L}/d ln mu = [dV1-part/d ln mu at fixed couplings] + [grad lambda_tree . beta(c)]
equals the Standard-Model beta function of lambda (light fields only) at the matched couplings. This script evaluates
the three pieces separately, and splits the explicit mu-dependence of the one-loop part by species (scalars, vectors,
the heavy neutrino) to locate any mismatch.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dt_common as D
D.startup(__file__, 'T4', imports=['pt_engine.py', 'pl_common.py', 'jl_common.py', 'mp_common.py', 'dt2_quartics.py',
                                   'dt4_match.py'])
import math, json
import numpy as np
import mp_common as M
import dt4_match as DM

E, C, J = M.E, M.C, M.J
say = D.say
MP = json.loads((D.RESULTS / 'mp_run.json').read_text(encoding='utf-8'))
NSTAR, MT_REC = MP['central']['n'], MP['central']['Mt']
K1 = DM.K1
DM.machinery(log=say)
DM.install()
with J.swap_content(M.CONTENTS['LRT']):
    u0, Mt0 = M.content_guess('LRT', log=say)
    state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
    s = M.q_at(NSTAR, {}, state, (np.array(u0, float), Mt0))
pt = s['point']; tr = pt['tr']; cfg = dict(pt['cfg'])
y, c, w = DM.point_couplings(tr, cfg)
g4, gL, gR, yt, yn, f = y[:6]
mu = math.exp(tr.tm)
say('matching point: mu = %.4e GeV, w = %.4e GeV, mu/w = %.5f ; g4 %.5f gL %.5f gR %.5f yt %.5f ynu %.5f f %.5f'
    % (mu, w, mu / w, g4, gL, gR, yt, yn, f))
IDX = DM.IDX


def lam_tree(cc):
    return cc[IDX['Phi1']] - ((cc[IDX['pi1R']] + cc[IDX['pi2R']]) / 2) ** 2 / (cc[IDX['tR']] + cc[IDX['qR']])


bt = DM.machinery()
beta_c = K1 * bt.beta(c, g4, gL, gR, yt, yn, f, f)
eps = 1e-6
grad = np.array([(lam_tree(c + eps * np.eye(22)[k]) - lam_tree(c - eps * np.eye(22)[k])) / (2 * eps) for k in range(22)])
B = float(grad @ beta_c)
say('B = grad lambda_tree . beta(c) = %+.6e per e-fold' % B)
for k in range(22):
    if abs(grad[k] * beta_c[k]) > 1e-6:
        say('   %-5s grad %+.4f  beta %+.4e  product %+.4e' % (DM.QT.NAMES[k], grad[k], beta_c[k], grad[k] * beta_c[k]))
# A: explicit mu-dependence of the one-loop part at fixed couplings (one-loop lambda_eff at mu e^{+-h})
h = 0.05
lams = {}
for sgn in (-1, 0, 1):
    mt = DM.Matcher(c, (g4, gL, gR), (yt, yn, f), (mu / w) * math.exp(sgn * h), model='M1')
    lams[sgn], _ = mt.lambda_eff(loop=True)
A = (lams[1] - lams[-1]) / (2 * h)
say('A = d lambda_eff^{1L}/d ln mu at fixed couplings = %+.6e per e-fold (lambda_eff^{1L} = %.6e at mu, %.6e and %.6e at '
    'mu e^{-+%.2f})' % (A, lams[0], lams[-1], lams[1], h))
# the SM beta at the matched couplings
g1, g2, g3 = E.match_ps_to_sm(list(y), False, 'composite')
lam = lams[0]
bSM = E.sm_rhs(0.0, [g1, g2, g3, yt, lam], 1, False)[4]
say('SM one-loop beta_lambda at the matched couplings (lambda = lambda_eff^{1L}) = %+.6e per e-fold' % bSM)
say('A + B = %+.6e ; mismatch (A + B) - beta_SM = %+.6e per e-fold (in units of 1/16pi^2: %+.3f)'
    % (A + B, A + B - bSM, (A + B - bSM) / K1))
# split A by species: recompute V1 with one species switched off
mt0 = DM.Matcher(c, (g4, gL, gR), (yt, yn, f), mu / w, model='M1')
orig_V1 = DM.Matcher.V1


def V1_species(self, phi, keep):
    thr = self.thr
    V, g, H = self.potential(phi)
    es = np.linalg.eigvalsh(H)
    ev = self.vector_m2(phi)
    s_ = phi[DM.I_S]; hh = phi[self.i_h]
    MN = self.f * s_; mD = self.yn * hh / math.sqrt(2.0)
    Mp = 0.5 * (MN + math.sqrt(MN * MN + 4 * mD * mD))
    tot = 0.0
    if 'S' in keep:
        for m2 in es:
            if m2 > thr:
                tot += m2 * m2 * (math.log(m2 / self.mu2) - 1.5)
    if 'V' in keep:
        for m2 in ev:
            if m2 > thr:
                tot += 3.0 * m2 * m2 * (math.log(m2 / self.mu2) - 5.0 / 6.0)
    if 'F' in keep and Mp * Mp > thr:
        tot -= 2.0 * Mp ** 4 * (math.log(Mp * Mp / self.mu2) - 1.5)
    return tot / (64 * math.pi ** 2), 0


for keep in ('S', 'V', 'F'):
    DM.Matcher.V1 = lambda self, phi, keep=keep: V1_species(self, phi, keep)
    vals = {}
    for sgn in (-1, 1):
        mt = DM.Matcher(c, (g4, gL, gR), (yt, yn, f), (mu / w) * math.exp(sgn * h), model='M1')
        vals[sgn], _ = mt.lambda_eff(loop=True)
    say('  explicit mu-dependence from species %s alone: %+.6e per e-fold' % (keep, (vals[1] - vals[-1]) / (2 * h)))
DM.Matcher.V1 = orig_V1
# the same split for the beta side: gauge boxes, scalar loops, Yukawa boxes, legs
parts = {}
G4, GL, GR = g4 * g4, gL * gL, gR * gR
T, Nn, F = yt * yt, yn * yn, f * f
box = (bt.box['44'] * G4 * G4 + bt.box['LL'] * GL * GL + bt.box['RR'] * GR * GR + bt.box['4L'] * G4 * GL
       + bt.box['4R'] * G4 * GR + bt.box['LR'] * GL * GR)
scal = np.einsum('kij,i,j->k', bt.Q, c, c)
glegs = -3.0 * (G4 * bt.S['4'] + GL * bt.S['L'] + GR * bt.S['R']) @ c
ylegs = ((3 * T + Nn) * bt.Y['Phi'] + F * bt.Y['XR'] + F * bt.Y['XL']) @ c
ybox = bt.beta(np.zeros(22), 0, 0, 0, yt, yn, f, f)
for lab, vec in (('gauge boxes', box), ('scalar loops', scal), ('gauge legs', glegs), ('Yukawa legs', ylegs),
                 ('Yukawa boxes', ybox)):
    say('  beta side, %-13s: grad . beta = %+.6e per e-fold' % (lab, K1 * float(grad @ vec)))
# SM side split
bSM_g = K1 * (3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + 0.6 * g1 ** 2) ** 2))
bSM_y = K1 * (-6 * yt ** 4)
bSM_l = K1 * (24 * lam ** 2 + lam * (12 * yt ** 2 - 9 * g2 ** 2 - 1.8 * g1 ** 2))
say('  SM side: gauge box %+.6e, top box %+.6e, lambda terms %+.6e' % (bSM_g, bSM_y, bSM_l))
