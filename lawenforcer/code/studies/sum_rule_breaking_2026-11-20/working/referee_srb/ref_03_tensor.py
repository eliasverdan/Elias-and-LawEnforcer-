"""ref_03_tensor.py -- referee re-computation of M-a (reading P) and M-b (the partner doublet H') with MY OWN one-loop
tensor RG (ref_lib.Theory: general Machacek-Vaughn / Luo-Wang-Xiao formulas; my own field, generator and Yukawa
conventions; Test A's scheme: gauge terms from the full multiplets projected on the tracked fields, scalar and Yukawa loops
over the tracked fields).  Gauge trajectory: the engine's fit for the stated content (as the compute agent did).

Runs
 V   validation: my one-loop betas for Test A's field set against pt_engine.ps_rhs at random points; gauge invariance of my
     Yukawa matrices under SU(2)_L, T3R and SU(3)_c;
 T0  Test A through my tensor code (h = up column of the bidoublet, s):           target n* 1.97100, M_t 181.331
 TP  reading P at the reported P1 point (n = 1.92939, sin(beta) = 0.01290, nd = n), no refit:  target M_h 125.20,
     M_t 181.445
 T5  B5: h and H' up columns of two (1,2,2), spectral couplings from theta(n), gauge content F1+F2+F1:   target 178.205
 T4  B4: h, H' in the (1,2,2)+(15,2,2) span (H' mostly the T15 component), gauge content F1+F2+F3:      target 181.086

EXPECTED OUTCOME (written before the first run): V agrees to 1e-12 and the Yukawas are invariant; T0 reproduces Test A
within 0.005 GeV; TP gives M_h within 0.05 GeV of 125.20 and M_t within 0.05 GeV of 181.445; T5 and T4 reproduce the
compute agent's B5 and B4 within 0.1 GeV (if they do not, the difference is a finding to be traced).
Usage: py -3.11 -u ref_03_tensor.py > ref_03_tensor_output.txt
"""
import math
import numpy as np
from scipy.optimize import brentq
import ref_lib as R
E = R.E
I = R.I
say = R.say
R.header(__file__)
rng = np.random.default_rng(11)
rec = {}
wQ, wR = R.wQ, R.wR


# ----------------------------------------------------------------------------------------------------------------
# model builder
# ----------------------------------------------------------------------------------------------------------------
class Model:
    """blocks: list of (name, gens); tracked doublets: list of (name, {complex index for a=0: weight}, {a=1: weight},
    entries) where entries = [(alpha, beta, adot, c)]: coupling of each SU(2)_L component a to Q^{alpha a} R^c_{beta adot}.
    Plus the singlet s (real x-part of a complex index)."""
    def __init__(self, blocks, s_index):
        self.blocks = blocks
        self.Rs, self.N, self.off = R.assemble([b for _, b in blocks])
        self.s_index = s_index
        Rm = np.array([r for _, r in self.Rs])
        self.ACfull = np.einsum('Aab,Bbc->ABac', Rm, Rm)
        self.ACfull = self.ACfull + self.ACfull.transpose(1, 0, 2, 3)
        self.RR = np.einsum('Aab,Abc->Aac', Rm, Rm)

    def offset(self, name):
        k = [b[0] for b in self.blocks].index(name)
        return int(self.off[k])

    def theory(self, doublets):
        N = self.N
        cols = []
        for (_, w0, w1, _) in doublets:
            for w in (w0, w1):
                vx = np.zeros(2 * N); vy = np.zeros(2 * N)
                for k, c in w.items():
                    vx[k] = c; vy[N + k] = c
                cols += [vx, vy]
        vs = np.zeros(2 * N); vs[self.s_index] = 1.0; cols.append(vs)
        P = np.array(cols).T
        assert np.allclose(P.T @ P, np.eye(P.shape[1]), atol=1e-12), 'tracked directions not orthonormal'
        th = R.Theory.__new__(R.Theory)
        th.P = P; th.nr = P.shape[1]
        th.grp = np.array([gi for gi, _ in self.Rs])
        th.ACp = np.einsum('ai,ABab,bj->ABij', P, self.ACfull, P, optimize=True)
        th.C2p = -np.einsum('ai,Aab,bj->Aij', P, self.RR, P, optimize=True)
        th.fgrp = np.array([gi for gi, _ in R.FGEN]); th.FG = np.array([t for _, t in R.FGEN])
        return th

    @staticmethod
    def yukawas(doublets, f):
        nr = 4 * len(doublets) + 1
        Y = np.zeros((nr, 16, 16), complex)
        for k, (_, _, _, entries) in enumerate(doublets):
            for a in (0, 1):
                for (al, be, ad, c) in entries:
                    i, j = wQ(al, a), wR(be, ad)
                    for part, ph in ((0, 1.0), (1, 1j)):
                        idx = 4 * k + 2 * a + part
                        Y[idx, i, j] += ph * c / math.sqrt(2); Y[idx, j, i] += ph * c / math.sqrt(2)
        Y[nr - 1, wR(3, 0), wR(3, 0)] = f
        return Y


def gauge_check(model, th, Y, label):
    """sum_b R_ba Y^b + i (t^T Y^a + Y^a t) = 0 for SU(3)_c (first 8 SU(4) generators of my basis are not SU(3); use the
    generators acting inside colours 0-2), SU(2)_L, T3R."""
    worst = {}
    Rp = [(gi, th.P.T @ r @ th.P) for gi, r in model.Rs]
    # SU(4) generators of ref_lib.sun(4): indices whose matrix vanishes on colour 3 -> SU(3)
    su3 = [A for A in range(15) if np.allclose(R.T4[A][3, :], 0) and np.allclose(R.T4[A][:, 3], 0)]
    sets = {'SU3c': su3, 'SU2L': list(range(15, 18)), 'T3R': [20]}
    for nm, ids in sets.items():
        w = 0.0
        for A in ids:
            Rt = Rp[A][1]
            t = R.FGEN[A][1]
            for a in range(th.nr - 1):                        # the singlet s is not gauge-covariant (vev mode)
                lhs = np.einsum('b,bij->ij', Rt[:, a], Y) + 1j * (t.T @ Y[a] + Y[a] @ t)
                w = max(w, float(np.max(np.abs(lhs))))
        worst[nm] = w
    say('   gauge invariance of the Yukawas (%s): %s' % (label, {k: '%.1e' % v for k, v in worst.items()}))
    return worst


def theta_of_n(n, branch=1):
    r = branch * math.sqrt(n)
    return math.atan2(1 - r, math.sqrt(3) + r / math.sqrt(3))


def couplings(g, th):
    c, s = math.cos(th), math.sin(th)
    return ((g * c + g * s / math.sqrt(3), g * c - math.sqrt(3) * g * s),
            (-g * s + g * c / math.sqrt(3), -g * s - math.sqrt(3) * g * c))


def bd_entries(adot, yq, yl):
    return [(al, al, adot, yq if al < 3 else yl) for al in range(4)]


# ----------------------------------------------------------------------------------------------------------------
# V: validation against the engine's ps_rhs (Test A's field set)
# ----------------------------------------------------------------------------------------------------------------
say('\n=== V: my tensor betas vs pt_engine.ps_rhs (Test A field set) ===')
mA = Model([('phi', R.bidoublet_gens()), ('delta', R.delta_gens())], s_index=None)
oD = mA.offset('delta')
mA.s_index = oD + 2 * 3 + 0                                    # x-part of Delta_{alpha=3, adot=0}
o1 = mA.offset('phi')


def h_up(o):
    return ({o + 0: 1.0}, {o + 2: 1.0})


def h_dn(o):
    return ({o + 1: 1.0}, {o + 3: 1.0})


worst = 0.0
for trial in range(3):
    g4, gL, gR = rng.uniform(0.5, 0.7, 3)
    yt, ynu, f = rng.uniform(0.3, 1.0, 3)
    lh, lhs, ls = rng.uniform(0.1, 1.0), rng.uniform(-0.5, 1.0), rng.uniform(0.5, 2.5)
    dbl = [('h',) + h_up(o1) + (bd_entries(0, yt, ynu),)]
    th = mA.theory(dbl)
    Y = Model.yukawas(dbl, f)
    nr = th.nr
    lam = np.zeros((nr,) * 4)
    hidx = range(4); s = nr - 1
    for i in hidx:
        for j in hidx:
            for k in hidx:
                for l in hidx:
                    lam[i, j, k, l] = 2 * lh * ((i == j) * (k == l) + (i == k) * (j == l) + (i == l) * (j == k))
    for i in hidx:
        for (a, b, c, d) in set([(i, i, s, s), (i, s, i, s), (i, s, s, i), (s, i, i, s), (s, i, s, i), (s, s, i, i)]):
            lam[a, b, c, d] = 2 * lhs
    lam[s, s, s, s] = 6 * ls
    bl, bY = th.beta(lam, Y, np.array([g4, gL, gR]))
    mine = [math.sqrt(2) * bY[0, wQ(0, 0), wR(0, 0)].real, math.sqrt(2) * bY[0, wQ(3, 0), wR(3, 0)].real,
            bY[nr - 1, wR(3, 0), wR(3, 0)].real, bl[0, 0, 0, 0] / 6, bl[0, 0, s, s] / 2, bl[s, s, s, s] / 6]
    P = dict(gl=1, content=E.CONTENTS['composite'], has_s=True, has_N=True)
    eng = E.ps_rhs(0.0, [g4, gL, gR, yt, ynu, f, lh, lhs, ls], P)[3:]
    d = np.max(np.abs(np.array(mine) - np.array(eng)) / (np.abs(np.array(eng)) + 1e-12))
    worst = max(worst, d)
    say('  trial %d: mine %s' % (trial, np.round(mine, 8).tolist()))
    say('           eng  %s   rel.diff %.1e' % (np.round(eng, 8).tolist(), d))
gauge_check(mA, th, Y, 'Test A set, y_nu != y_t')
rec['V'] = dict(worst=worst)


# ----------------------------------------------------------------------------------------------------------------
# generic evaluation: gauge trajectory from the engine (content), tensor run, matching, SM, pole at mu = M_t
# ----------------------------------------------------------------------------------------------------------------
def evaluate(n, setup, cache, sinb=0.0, nd=None):
    with R.content('composite', setup['content']):
        cfg = E.default_cfg()
        x, _ = E.gauge_fit(n, cfg, cache.get('x'))
        cache['x'] = x
        trA = E.down_run(x, n, cfg, dense=True)
    seg = trA.segments[0][0]
    tR, tL = x[0], x[0] + x[1]
    g = math.sqrt(4 * R.PI / x[2])
    model = setup['model']
    dbl = setup['doublets'](g, n, nd)
    th = model.theory(dbl)
    Y0 = Model.yukawas(dbl, 2 * g)
    lam0 = R.spectral_quartic(Y0, g)
    lam, Y = R.run_tensor(th, lam0, Y0, seg.sol, tL, tR)
    nr = th.nr; s = nr - 1
    # light direction (real, neutral): h_u-type component (index 0) and, for reading P, the h_d component that gives
    # the bottom mass: (h_d, a=1, x) = index 6 when h_d is the second tracked doublet
    e = np.zeros(nr); e[0] = math.sqrt(1 - sinb ** 2)
    if sinb:
        e[setup['hd_bottom_index']] = -sinb
    l4 = np.einsum('abcd,a,b,c,d->', lam, e, e, e, e) / 6
    lhs = np.einsum('abss,a,b->', lam[:, :, s:s + 1, s:s + 1], e, e) / 2
    ls = lam[s, s, s, s] / 6
    lamSM = l4 - lhs ** 2 / ls
    Ye = np.einsum('a,aij->ij', e, Y[:nr])
    ytSM = abs(math.sqrt(2) * Ye[wQ(0, 0), wR(0, 0)])
    ybSM = abs(math.sqrt(2) * Ye[wQ(0, 1), wR(0, 1)]); ytaSM = abs(math.sqrt(2) * Ye[wQ(3, 1), wR(3, 1)])
    g1, g2, g3 = E.match_ps_to_sm(trA.yps_m[:3])
    if sinb:
        sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False, True), (tR, math.log(I['MZ'])),
                         [g1, g2, g3, ytSM, lamSM, ybSM, ytaSM], method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
    else:
        sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False), (tR, math.log(I['MZ'])), [g1, g2, g3, ytSM, lamSM],
                         method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
    Mh, Mt = R.pole_sc(sm.sol)
    out = dict(n=n, Mh=Mh, Mt=Mt, lam_mR=lamSM, yt_mR=ytSM, g=g, mR=math.exp(tR), Lambda=math.exp(tL),
               lam0_h=lam0[0, 0, 0, 0] / 6, lam0_hs=lam0[0, 0, s, s] / 2, lam0_s=lam0[s, s, s, s] / 6)
    if sinb:
        yb_Mt = sm.sol(math.log(Mt))[5]
        out['yb_Mt'] = yb_Mt
    return out


def fit(setup, n0, width=0.3):
    cache = {}
    for w in (width, 2 * width, 3 * width):
        a, b = max(0.05, n0 - w), min(3.0, n0 + w)
        fa = evaluate(a, setup, cache)['Mh'] - I['Mh']
        fb = evaluate(b, setup, cache)['Mh'] - I['Mh']
        if fa * fb < 0:
            ns = brentq(lambda nn: evaluate(nn, setup, cache)['Mh'] - I['Mh'], a, b, xtol=1e-7)
            return evaluate(ns, setup, cache)
    return None


F1 = [('1', '2', '2', 1)]; F2 = [('4', '1', '2', 1)]; F3 = [('15', '2', '2', 1)]

# T0: Test A
setT0 = dict(model=mA, content=F1 + F2,
             doublets=lambda g, n, nd: [('h',) + h_up(o1) + (bd_entries(0, 2 * g / math.sqrt(3 + n),
                                                                          math.sqrt(n) * 2 * g / math.sqrt(3 + n)),)])
say('\n=== T0: Test A through my tensor code ===')
r0 = fit(setT0, 1.97, 0.2)
say('T0: n* = %.5f  M_t = %.3f  M_h = %.3f  lam(m_R) = %+.5f  y_t(m_R) = %.5f ; at Lambda lam_h %.4f lam_hs %.4f lam_s %.4f'
    % (r0['n'], r0['Mt'], r0['Mh'], r0['lam_mR'], r0['yt_mR'], r0['lam0_h'], r0['lam0_hs'], r0['lam0_s']))
say('    vs Test A 1.97100 / 181.331: dn = %+.1e, dM_t = %+.4f GeV' % (r0['n'] - 1.971, r0['Mt'] - 181.331))
rec['T0'] = r0

# TP: reading P at P1's point (h_u, h_d with per-doublet normalisation, nd = n), no refit
say('\n=== TP: reading P at the reported P1 point (n = 1.92939, sin(beta) = 0.01290, nd = n) ===')


def dbl_P(g, n, nd):
    nd = n if nd is None else nd
    yt = 2 * g / math.sqrt(3 + n); yb = 2 * g / math.sqrt(3 + nd)
    return [('hu',) + h_up(o1) + (bd_entries(0, yt, math.sqrt(n) * yt),),
            ('hd',) + h_dn(o1) + (bd_entries(1, yb, math.sqrt(nd) * yb),)]


setP = dict(model=mA, content=F1 + F2, doublets=dbl_P, hd_bottom_index=4 + 2 * 1 + 0)
th_tmp = mA.theory(dbl_P(0.53, 1.93, None)); Y_tmp = Model.yukawas(dbl_P(0.53, 1.93, None), 1.06)
gauge_check(mA, th_tmp, Y_tmp, 'h_u + h_d')
rP = evaluate(1.92939, setP, {}, sinb=0.01290)
say('TP: M_h = %.3f  M_t = %.3f  lam(m_R) = %+.5f  y_t(m_R) light = %.5f  y_b(M_t) = %.5f  (REPORT P1: 125.200, 181.445, '
    '-0.07123, y_b(M_t) 0.0158)' % (rP['Mh'], rP['Mt'], rP['lam_mR'], rP['yt_mR'], rP['yb_Mt']))
rec['TP'] = rP

# T5: B5, two (1,2,2)
say('\n=== T5: B5 (h, H\' up columns of two complex (1,2,2); gauge content F1+F2+F1) ===')
m5 = Model([('phi', R.bidoublet_gens()), ('phi2', R.bidoublet_gens()), ('delta', R.delta_gens())], s_index=None)
m5.s_index = m5.offset('delta') + 6
p1, p2 = m5.offset('phi'), m5.offset('phi2')


def dbl_5(g, n, nd):
    (yth, ynh), (ytH, ynH) = couplings(g, theta_of_n(n))
    return [('h',) + h_up(p1) + (bd_entries(0, yth, ynh),), ('H',) + h_up(p2) + (bd_entries(0, ytH, ynH),)]


set5 = dict(model=m5, content=F1 + F2 + F1, doublets=dbl_5)
r5 = fit(set5, 2.3, 0.2)
say('T5: n* = %.5f  M_t = %.3f  M_h = %.3f  lam(m_R) = %+.5f  y_t(m_R) = %.5f  m_R %.4e  Lambda %.4e  g %.5f'
    % (r5['n'], r5['Mt'], r5['Mh'], r5['lam_mR'], r5['yt_mR'], r5['mR'], r5['Lambda'], r5['g']))
say('    vs B5 2.30897 / 178.205: dn = %+.1e, dM_t = %+.4f GeV' % (r5['n'] - 2.30897, r5['Mt'] - 178.205))
rec['T5'] = r5

# T4: B4, span (1,2,2)+(15,2,2)
say('\n=== T4: B4 (h, H\' in the (1,2,2)+(15,2,2) span; gauge content F1+F2+F3) ===')
m4 = Model([('span', R.span_gens()), ('delta', R.delta_gens())], s_index=None)
m4.s_index = m4.offset('delta') + 6
os_ = m4.offset('span')


def span_idx(al, be, a, ad):
    return os_ + ((al * 4 + be) * 2 + a) * 2 + ad


def dbl_4(g, n, nd):
    th = theta_of_n(n)
    c, s = math.cos(th), math.sin(th)
    w1 = np.array([0.5, 0.5, 0.5, 0.5]); w15 = np.array([1, 1, 1, -3]) / math.sqrt(12)
    dh = c * w1 + s * w15; dH = -s * w1 + c * w15
    out = []
    for nm, d in (('h', dh), ('H', dH)):
        w0 = {span_idx(al, al, 0, 0): d[al] for al in range(4)}
        w1_ = {span_idx(al, al, 1, 0): d[al] for al in range(4)}
        out.append((nm, w0, w1_, [(al, al, 0, 2 * g * d[al]) for al in range(4)]))
    return out


th4 = m4.theory(dbl_4(0.55, 2.38, None)); Y4 = Model.yukawas(dbl_4(0.55, 2.38, None), 1.1)
gauge_check(m4, th4, Y4, 'span h, H\'')
c4 = th4.C2p
say('   Casimir check on h (n = 2.38): SU4 %.5f, SU2L %.5f, SU2R %.5f (h has a small (15,2,2) part: SU4 = 4 sin^2 th)'
    % (sum(c4[A][0, 0] for A in range(15)), sum(c4[A][0, 0] for A in range(15, 18)), sum(c4[A][0, 0] for A in range(18, 21))))
set4 = dict(model=m4, content=F1 + F2 + F3, doublets=dbl_4)
r4 = fit(set4, 2.38, 0.2)
say('T4: n* = %.5f  M_t = %.3f  M_h = %.3f  lam(m_R) = %+.5f  y_t(m_R) = %.5f  m_R %.4e  Lambda %.4e  g %.5f'
    % (r4['n'], r4['Mt'], r4['Mh'], r4['lam_mR'], r4['yt_mR'], r4['mR'], r4['Lambda'], r4['g']))
say('    vs B4 2.38270 / 181.086: dn = %+.1e, dM_t = %+.4f GeV' % (r4['n'] - 2.38270, r4['Mt'] - 181.086))
rec['T4'] = r4
R.save('ref_03_tensor.json', rec)
say('DONE')
