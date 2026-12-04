"""ref_06_q_points.py -- referee re-evaluation of the reported M-a points with MY tensor code (same code as ref_03, which
reproduced Test A, P1, B5 and B4): the reading-Q point Q*, the hybrid Qp*, and the reading-P scan point cos(beta) = 0.92.
No refits: each point is evaluated at the reported parameters and must give M_h = 125.20 and the reported M_t.

 Q*   n = 1.58748, cos(beta) = 0.86607, Q couplings (y_b, y_tau at Lambda 0.01173, 0.01789; y_t from the joint trace),
      single-trace quartics (R1 form)                         -> REPORT: M_t 172.570, ld(m_R) = -0.00575 (unbounded)
 Qp*  n = 1.66442, cos(beta) = 0.87318, y_b, y_tau = 0.01203, 0.01835; ld and l4 replaced by the per-doublet ratio values
                                                              -> REPORT: M_t 172.570, ld(m_R) = 0.3044
 P3   n = 1.6955, cos(beta) = 0.92, nd = n, reading P          -> REPORT: M_t 172.589, m_b(M_t) = 80.07 GeV

EXPECTED OUTCOME (written before the first run): all three reproduce M_h within 0.05 GeV of 125.20 and M_t within
0.05 GeV of the reported values; Q*'s h_d quartic is negative at m_R (about -0.006) and Qp*'s positive (about 0.30);
P3's bottom mass is about 80 GeV (so P3 is excluded by m_b, as reported).
Usage: py -3.11 -u ref_06_q_points.py > ref_06_q_points_output.txt
"""
import math
import numpy as np
import sympy as sp
import ref_lib as R
E = R.E
I = R.I
say = R.say
R.header(__file__)
wQ, wR = R.wQ, R.wR
rec = {}


class Model:
    def __init__(self, blocks, s_index=None):
        self.blocks = blocks
        self.Rs, self.N, self.off = R.assemble([b for _, b in blocks])
        self.s_index = s_index
        Rm = np.array([r for _, r in self.Rs])
        self.ACfull = np.einsum('Aab,Bbc->ABac', Rm, Rm)
        self.ACfull = self.ACfull + self.ACfull.transpose(1, 0, 2, 3)
        self.RR = np.einsum('Aab,Abc->Aac', Rm, Rm)

    def offset(self, name):
        return int(self.off[[b[0] for b in self.blocks].index(name)])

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


m = Model([('phi', R.bidoublet_gens()), ('delta', R.delta_gens())])
m.s_index = m.offset('delta') + 6
o1 = m.offset('phi')


def bd(adot, yq, yl):
    return [(al, al, adot, yq if al < 3 else yl) for al in range(4)]


# tensor of |h_u^+ h_d|^2 and |h_d|^4 on the tracked real fields [hu: a0x a0y a1x a1y | hd: same | s]
xs = sp.symbols('x0:9', real=True)
hu = [(xs[0] + sp.I * xs[1]) / sp.sqrt(2), (xs[2] + sp.I * xs[3]) / sp.sqrt(2)]
hd = [(xs[4] + sp.I * xs[5]) / sp.sqrt(2), (xs[6] + sp.I * xs[7]) / sp.sqrt(2)]
ov = sp.expand(sum(sp.conjugate(hu[a]) * hd[a] for a in range(2)))
V_l4 = sp.expand(ov * sp.conjugate(ov))
V_ld = sp.expand((sum(sp.conjugate(hd[a]) * hd[a] for a in range(2))) ** 2)


def tensor_of(V):
    T = np.zeros((9, 9, 9, 9))
    for a in range(9):
        da = sp.diff(V, xs[a])
        if da == 0:
            continue
        for b in range(9):
            db = sp.diff(da, xs[b])
            if db == 0:
                continue
            for c in range(9):
                dc = sp.diff(db, xs[c])
                if dc == 0:
                    continue
                for d in range(9):
                    T[a, b, c, d] = float(sp.re(sp.diff(dc, xs[d])))
    return T


T_l4, T_ld = tensor_of(V_l4), tensor_of(V_ld)
say('symbolic tensors built: |hu^+hd|^2 norm %.4f, |hd|^4 norm %.4f' % (np.abs(T_l4).sum(), np.abs(T_ld).sum()))


def evaluate(n, sinb, dbl_fn, extra=None):
    with R.content('composite', [('1', '2', '2', 1), ('4', '1', '2', 1)]):
        cfg = E.default_cfg()
        x, _ = E.gauge_fit(n, cfg, None)
        trA = E.down_run(x, n, cfg, dense=True)
    seg = trA.segments[0][0]
    tR, tL = x[0], x[0] + x[1]
    g = math.sqrt(4 * R.PI / x[2])
    dbl = dbl_fn(g, n)
    th = m.theory(dbl)
    Y0 = Model.yukawas(dbl, 2 * g)
    lam0 = R.spectral_quartic(Y0, g)
    if extra is not None:
        lam0 = lam0 + extra(g, n, dbl)
    # h_d quartic at Lambda along (hd a0 x) and running
    lam, Y = R.run_tensor(th, lam0, Y0, seg.sol, tL, tR)
    nr = th.nr; s = nr - 1
    e = np.zeros(nr); e[0] = math.sqrt(1 - sinb ** 2); e[6] = -sinb
    l4e = np.einsum('abcd,a,b,c,d->', lam, e, e, e, e) / 6
    lhs = np.einsum('ab,a,b->', lam[:, :, s, s], e, e) / 2
    lamSM = l4e - lhs ** 2 / (lam[s, s, s, s] / 6)
    Ye = np.einsum('a,aij->ij', e, Y[:nr])
    yt, yb, yta = (abs(math.sqrt(2) * Ye[wQ(0, 0), wR(0, 0)]), abs(math.sqrt(2) * Ye[wQ(0, 1), wR(0, 1)]),
                   abs(math.sqrt(2) * Ye[wQ(3, 1), wR(3, 1)]))
    g1, g2, g3 = E.match_ps_to_sm(trA.yps_m[:3])
    sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False, True), (tR, math.log(I['MZ'])), [g1, g2, g3, yt, lamSM, yb, yta],
                     method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
    Mh, Mt = R.pole_sc(sm.sol)
    ybMt = sm.sol(math.log(Mt))[5]
    return dict(Mh=Mh, Mt=Mt, lam_mR=lamSM, ld0=lam0[4, 4, 4, 4] / 6, ld_mR=lam[4, 4, 4, 4] / 6,
                mb_Mt=ybMt * E.V_EW / math.sqrt(2), yb_Mt=ybMt)


def dbl_Q(yb0, yta0):
    def f(g, n):
        yt = math.sqrt((4 * g * g - 3 * yb0 ** 2 - yta0 ** 2) / (3 + n))
        return [('hu', {o1 + 0: 1.0}, {o1 + 2: 1.0}, bd(0, yt, math.sqrt(n) * yt)),
                ('hd', {o1 + 1: 1.0}, {o1 + 3: 1.0}, bd(1, yb0, yta0))]
    return f


def dbl_P(g, n):
    yt = 2 * g / math.sqrt(3 + n)
    return [('hu', {o1 + 0: 1.0}, {o1 + 2: 1.0}, bd(0, yt, math.sqrt(n) * yt)),
            ('hd', {o1 + 1: 1.0}, {o1 + 3: 1.0}, bd(1, yt, math.sqrt(n) * yt))]


say('\nQ*:')
rQ = evaluate(1.58748, math.sqrt(1 - 0.86607 ** 2), dbl_Q(0.01173, 0.01789))
say('  M_h %.3f  M_t %.3f  lam(m_R) %+.5f  ld(Lambda) %.2e  ld(m_R) %+.5f  m_b(M_t) %.3f GeV  (REPORT 125.200, 172.570, '
    '-0.00843, ld(m_R) -0.00575, m_b 2.751)' % (rQ['Mh'], rQ['Mt'], rQ['lam_mR'], rQ['ld0'], rQ['ld_mR'], rQ['mb_Mt']))
rec['Qstar'] = rQ


def qp_extra(yb0, yta0):
    def f(g, n, dbl):
        ndq = (yta0 / yb0) ** 2
        G4 = 4 * g * g
        yt = math.sqrt((G4 - 3 * yb0 ** 2 - yta0 ** 2) / (3 + n)); ynu = math.sqrt(n) * yt
        ld_t, l4_t = (3 * yb0 ** 4 + yta0 ** 4) / G4, 2 * (3 * yt ** 2 * yb0 ** 2 + ynu ** 2 * yta0 ** 2) / G4
        ld_p, l4_p = G4 * (3 + ndq ** 2) / (3 + ndq) ** 2, 2 * G4 * (3 + n * ndq) / ((3 + n) * (3 + ndq))
        return (ld_p - ld_t) * T_ld + (l4_p - l4_t) * T_l4
    return f


say('\nQp*:')
rQp = evaluate(1.66442, math.sqrt(1 - 0.87318 ** 2), dbl_Q(0.01203, 0.01835), extra=qp_extra(0.01203, 0.01835))
say('  M_h %.3f  M_t %.3f  lam(m_R) %+.5f  ld(Lambda) %.4f  ld(m_R) %+.5f  (REPORT 125.200, 172.570, -0.00843, ld(m_R) 0.3044)'
    % (rQp['Mh'], rQp['Mt'], rQp['lam_mR'], rQp['ld0'], rQp['ld_mR']))
rec['Qpstar'] = rQp

say('\nP3 (cos beta = 0.92):')
rP3 = evaluate(1.6955, math.sqrt(1 - 0.92 ** 2), dbl_P)
say('  M_h %.3f  M_t %.3f  m_b(M_t) %.2f GeV  (REPORT M_t 172.589, m_b 80.07)' % (rP3['Mh'], rP3['Mt'], rP3['mb_Mt']))
rec['P3'] = rP3
R.save('ref_06_q_points.json', rec)
say('DONE')
