"""srb_02_beta.py -- Test SRB, M-a groundwork: one-loop PS-phase beta functions of the reduced model with BOTH doublets of
the complex bidoublet tracked (h_u couples to t, nu; h_d couples to b, tau) and the singlet s, derived numerically from
the general Machacek-Vaughn / Luo-Wang-Xiao formulas on explicit representation matrices (the method of Test A's K3,
pt_A_controls.py l.61-198, re-implemented here; the record's code is not imported).

Scheme (Test A's, A.1 and pt_AC_report 1b): gauge terms from the full PS multiplets (Phi in (1,2,2): 8 real; Delta in
(4,1,2): 16 real); scalar loops and Yukawa loops over the tracked fields only (h_u, h_d: 4 real each; s: 1 real).
Gauge-invariant Yukawa: L_Y = - sum y_i(alpha) psi_L^{alpha a} Phi*_{a i} psi^c_{R alpha i} + h.c. - f s N N/2 + h.c.
(column i = 0 of Phi is h_u, column i = 1 is h_d; y_0 = (y_t, y_t, y_t, y_nu), y_1 = (y_b, y_b, y_b, y_tau)).  This is
SU(2)_L x U(1)_{T3R} x SU(4) invariant; it breaks SU(2)_R when y_t != y_b (as Test A's reduced model already does).
Potential (h_u, h_d complex doublets = columns of Phi; s real):
  V4 = lu |h_u|^4 + ld |h_d|^4 + l3 |h_u|^2 |h_d|^2 + l4 |h_u^+ h_d|^2 + lhs |h_u|^2 s^2 + lds |h_d|^2 s^2 + ls s^4/4
  (lu = Test A's lam_h, lhs = lam_hs, ls = lam_s; on the light direction h_u = c H~, h_d = s H the term l4 vanishes).
Output: polynomial beta functions (fitted on random coupling points, exact up to round-off; residuals printed) saved to
srb_beta_coeffs.json, and the two-loop Yukawa trace coefficients of each gauge factor.

CHECKS
 C1 gauge invariance of the Yukawa matrices (sum_a Y^a R_ab + i (t^T Y^b + Y^b t) = 0 for every generator);
 C2 closure: the beta tensor on the tracked fields is a combination of the 7 structures (least-squares residual);
 C3 with the h_d sector switched off, the betas of lu, lhs, ls, y_t, y_nu, f equal pt_engine.ps_rhs exactly;
 C4 SM limit (SU(3) x SU(2)_L x U(1)_Y generators only, no s): the h_u/h_d betas equal the standard type-II 2HDM
    one-loop RGEs (Branco et al., Phys. Rept. 516 (2012) 1, app.; convention lam1/2|Phi1|^4 + ... ) after the map
    lam1 = 2 ld, lam2 = 2 lu, lam3 = l3 + l4, lam4 = -l4, lam5 = 0 (Phi1 = h_d, Phi2 = i sigma2 h_u*).

EXPECTED OUTCOME (written before the first run): C1 residual < 1e-14; C2 residual < 1e-10 (the 7 structures close at
one loop, PQ-violating structures are not generated); C3 agreement < 1e-10; C4 agreement < 1e-10 if my memory of the
2HDM RGEs is right (gauge boxes (3/4)(3g^4+g'^4-2g^2g'^2) in lam3 and 3g^2g'^2 in lam4; Yukawa -12 y_t^2 y_b^2 in lam3,
+12 y_t^2 y_b^2 in lam4).  Expected new PS coefficients: the h_d-s box equals the h_u-s box (9/8 gR^4); l3 and l4 get
SU(2)_L and SU(2)_R boxes; beta(y_t) gets +1/2 y_b^2 (Q_L leg), no vertex term; two-loop Yukawa trace 3/2 y_b^2 + 1/2
y_tau^2 in each factor.
Usage: py -3.11 -u srb_02_beta.py > srb_02_beta_output.txt
"""
import math, itertools, json
from fractions import Fraction
import numpy as np
import srb_lib as L
E = L.E
say = L.say
L.provenance(__file__, call_engine_startup=False)
rng = np.random.default_rng(20261120)

# ------------------------------------------------------------------------------------------------------------
# representation matrices (as Test A's K3)
# ------------------------------------------------------------------------------------------------------------
T4 = E.su_gens(4); T2 = E.su_gens(2)
I2, I4 = np.eye(2), np.eye(4)


def scal_gen(kind, T):
    """complex scalar vector z = [vec(Phi) (index 2a+i), vec(Delta) (index 4 + 2 alpha + i)]"""
    t = np.zeros((12, 12), complex)
    if kind == '4':
        t[4:, 4:] = np.kron(T, I2)
    elif kind == 'L':
        t[:4, :4] = np.kron(T, I2)
    elif kind == 'R':
        t[:4, :4] = -np.kron(I2, T.T)          # Phi -> U_L Phi U_R^+
        t[4:, 4:] = np.kron(I4, T)             # Delta -> U_4 Delta U_R^T
    return t


def ferm_gen(kind, T):
    """Weyl fermions of one family: psi_L (alpha,a) -> 2 alpha + a ; psi_R^c (alpha,i) -> 8 + 2 alpha + i"""
    t = np.zeros((16, 16), complex)
    if kind == '4':
        t[:8, :8] = np.kron(T, I2); t[8:, 8:] = np.kron(-T.conj(), I2)
    elif kind == 'L':
        t[:8, :8] = np.kron(I4, T)
    elif kind == 'R':
        t[8:, 8:] = np.kron(I4, -T.conj())
    return t


GENS = [('4', T) for T in T4] + [('L', T) for T in T2] + [('R', T) for T in T2]
GRP = np.array([{'4': 0, 'L': 1, 'R': 2}[k] for k, _ in GENS])
S_c = [scal_gen(k, T) for k, T in GENS]
F_c = [ferm_gen(k, T) for k, T in GENS]
S_r = np.array([E.real_form(t) for t in S_c])
NS = 24
HU = [0, 2, 12, 14]          # h_u = (Phi_00, Phi_10): x parts 0, 2 ; y parts 12, 14
HD = [1, 3, 13, 15]          # h_d = (Phi_01, Phi_11)
IS = 10                      # s = sqrt2 Re Delta_{alpha=3, i=0}
RED = HU + HD + [IS]
NR = len(RED)
pos = {a: k for k, a in enumerate(RED)}


def bil(entries):
    M = np.zeros((NS, NS))
    for (a, b, v) in entries:
        M[a, b] += v
        if a != b:
            M[b, a] += v
    return M


P_u = bil([(a, a, 0.5) for a in HU])
P_d = bil([(a, a, 0.5) for a in HD])
P_s = bil([(IS, IS, 1.0)])
A_ud = bil([(0, 1, 0.25), (12, 13, 0.25), (2, 3, 0.25), (14, 15, 0.25)])            # Re h_u^+ h_d
B_ud = bil([(0, 13, 0.25), (12, 1, -0.25), (2, 15, 0.25), (14, 3, -0.25)])          # Im h_u^+ h_d


def sym4(Tn):
    out = np.zeros_like(Tn)
    for p in itertools.permutations(range(4)):
        out += Tn.transpose(p)
    return out / 24.0


def outer(M, N):
    return np.einsum('ab,cd->abcd', M, N)


STRUCT = ['lu', 'ld', 'l3', 'l4', 'lhs', 'lds', 'ls']


def struct_tensors():
    """24 Sym of each structure, restricted to the tracked fields (lambda_abcd = d^4 V)."""
    R = np.ix_(RED, RED)
    Pu, Pd, Ps, Au, Bu = P_u[R], P_d[R], P_s[R], A_ud[R], B_ud[R]
    T = {'lu': outer(Pu, Pu), 'ld': outer(Pd, Pd), 'l3': outer(Pu, Pd), 'l4': outer(Au, Au) + outer(Bu, Bu),
         'lhs': outer(Pu, Ps), 'lds': outer(Pd, Ps), 'ls': 0.25 * outer(Ps, Ps)}
    return {k: 24.0 * sym4(v) for k, v in T.items()}


ST = struct_tensors()


def quartic_tensor(lam):
    return sum(lam[k] * ST[k] for k in STRUCT)


def yukawa_mats(yt, ynu, yb, ytau, f):
    Y = np.zeros((NS, 16, 16), complex)
    for alpha in range(4):
        yu = yt if alpha < 3 else ynu
        yd = yb if alpha < 3 else ytau
        for (i, y) in ((0, yu), (1, yd)):
            for a in range(2):
                ci = 2 * a + i                      # Phi_{a i}
                Lf = 2 * alpha + a; Rf = 8 + 2 * alpha + i
                for (ri, ph) in ((ci, 1.0), (12 + ci, -1j)):     # Phi* = (x - i y)/sqrt2
                    Y[ri, Lf, Rf] += ph * y / math.sqrt(2); Y[ri, Rf, Lf] += ph * y / math.sqrt(2)
    N = 8 + 2 * 3 + 0
    Y[IS, N, N] = f
    return Y


# ------------------------------------------------------------------------------------------------------------
# C1: gauge invariance of the Yukawa matrices
# ------------------------------------------------------------------------------------------------------------
Yt = yukawa_mats(0.7, 0.9, 0.4, 0.3, 0.0)
worst = 0.0
for A in range(len(GENS)):
    R = S_r[A]; t = F_c[A]
    if GENS[A][0] == '4' or GENS[A][0] == 'L' or True:
        for b in range(NS):
            res = np.einsum('aij,a->ij', Yt, R[:, b]) + 1j * (t.T @ Yt[b] + Yt[b] @ t)
            worst = max(worst, np.max(np.abs(res)))
say('C1 gauge invariance of the Dirac Yukawas under SU(4) x SU(2)_L (and T3R): residual reported per group below')
# SU(2)_R is broken by y_t != y_b: check SU(4), SU(2)_L, and the T3R generator separately
def inv_res(Ymat, gens):
    w = 0.0
    for (R, t) in gens:
        for b in range(NS):
            res = np.einsum('aij,a->ij', Ymat, R[:, b]) + 1j * (t.T @ Ymat[b] + Ymat[b] @ t)
            w = max(w, np.max(np.abs(res)))
    return w
T3R = np.diag([0.5, -0.5]).astype(complex)
g4set = [(S_r[A], F_c[A]) for A in range(15)]
gLset = [(S_r[A], F_c[A]) for A in range(15, 18)]
gRset = [(S_r[A], F_c[A]) for A in range(18, 21)]
t3set = [(E.real_form(scal_gen('R', T3R)), ferm_gen('R', T3R))]
r4, rL, rR, r3 = inv_res(Yt, g4set), inv_res(Yt, gLset), inv_res(Yt, gRset), inv_res(Yt, t3set)
Ysym = yukawa_mats(0.7, 0.9, 0.7, 0.9, 0.0)
rRsym = inv_res(Ysym, gRset)
# run 2 (added after run 1): run 1 tested SU(4) with y_nu != y_t, which breaks SU(4) by construction (Test A's n != 1);
# the covariance check of the construction is SU(4) with y_nu = y_t and y_tau = y_b.
Y4sym = yukawa_mats(0.7, 0.7, 0.4, 0.4, 0.0)
r4sym = inv_res(Y4sym, g4set)
say('   SU(4) with y_nu != y_t: %.2e (broken by n != 1, as in Test A) ; SU(4) with y_nu = y_t, y_tau = y_b: %.1e'
    % (r4, r4sym))
say('   SU(2)_L: %.1e   T3R: %.1e   full SU(2)_R with y_t != y_b: %.2e (broken, expected) ; '
    'SU(2)_R with y_b = y_t, y_tau = y_nu: %.1e' % (rL, r3, rR, rRsym))
okC1 = max(r4sym, rL, r3, rRsym) < 1e-13

# ------------------------------------------------------------------------------------------------------------
# beta tensors (general formulas), restricted to the tracked fields
# ------------------------------------------------------------------------------------------------------------
RR = np.ix_(RED, RED)
Pm_full = np.einsum('Aab,Bbc->ABac', S_r, S_r)
Pm_full = Pm_full + Pm_full.transpose(1, 0, 2, 3)                   # {R^A, R^B}
PmR = Pm_full[:, :, RED][:, :, :, RED]
CsR_unit = [-(S_r[A] @ S_r[A])[RR] for A in range(len(GENS))]        # per-generator Casimir contribution


def quartic_beta(lam_t, Y, g):
    gw = g[GRP] ** 2
    lamR = lam_t
    L2 = np.einsum('abef,efcd->abcd', lamR, lamR)
    L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)
    W = np.sqrt(gw)[:, None] * np.sqrt(gw)[None, :]
    Pw = PmR * W[:, :, None, None]
    A1 = np.einsum('ABab,ABcd->abcd', Pw, Pw)
    A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
    Cs = sum(w * c for w, c in zip(gw, CsR_unit))
    YR = Y[RED]
    Yd = np.conj(YR).transpose(0, 2, 1)
    M = np.einsum('aij,bjk->abik', YR, Yd)
    nf = M.shape[-1]
    Am = M.reshape(NR * NR, nf * nf)
    Bm = M.transpose(0, 1, 3, 2).reshape(NR * NR, nf * nf)
    Tt = (Am @ Bm.T).real.reshape(NR, NR, NR, NR)
    H = 6.0 * sym4(Tt)
    Y2 = np.einsum('aij,bij->ab', np.conj(YR), YR).real

    def legs(Mx):
        return (np.einsum('ae,ebcd->abcd', Mx, lamR) + np.einsum('be,aecd->abcd', Mx, lamR)
                + np.einsum('ce,abed->abcd', Mx, lamR) + np.einsum('de,abce->abcd', Mx, lamR))
    return L2 - 4 * H + 3 * A + legs(Y2) - 3 * legs(Cs)


def yukawa_beta(Y, g):
    gw = g[GRP] ** 2
    CF = sum(w * (t @ t) for w, t in zip(gw, F_c))
    Yd = np.conj(Y).transpose(0, 2, 1)
    Y2F = np.einsum('bij,bjk->ik', Yd, Y)
    gam = np.einsum('aij,bij->ab', np.conj(Y), Y).real
    out = {}
    for a in (0, 3, IS):                                            # x parts of Phi_00, Phi_11 and s
        out[a] = (0.5 * (Y2F.T @ Y[a] + Y[a] @ Y2F) + 2 * np.einsum('bij,jk,bkl->il', Y, Yd[a], Y)
                  + np.einsum('b,bij->ij', gam[:, a], Y) - 3 * (CF.T @ Y[a] + Y[a] @ CF))
    return out


# field configurations for the projection of a quartic tensor on the structures
NPT = 40
PTS = rng.normal(size=(NPT, NR))
STV = np.array([[np.einsum('abcd,a,b,c,d->', ST[k], p, p, p, p) / 24.0 for k in STRUCT] for p in PTS])


def project(Bt):
    vals = np.array([np.einsum('abcd,a,b,c,d->', Bt, p, p, p, p) / 24.0 for p in PTS])
    coef, *_ = np.linalg.lstsq(STV, vals, rcond=None)
    res = np.max(np.abs(STV @ coef - vals)) / max(1.0, np.max(np.abs(vals)))
    return dict(zip(STRUCT, coef)), res


def betas_numeric(c):
    """c: dict of couplings -> (16 pi^2 x) betas of the 7 quartics and of y_t, y_nu, y_b, y_tau, f; closure residual."""
    g = np.array([c['g4'], c['gL'], c['gR']])
    Y = yukawa_mats(c['yt'], c['ynu'], c['yb'], c['ytau'], c['f'])
    lam = quartic_tensor(c)
    Bq, res = project(quartic_beta(lam, Y, g))
    By = yukawa_beta(Y, g)
    out = dict(Bq)
    out['yt'] = math.sqrt(2) * By[0][0, 8].real
    out['ynu'] = math.sqrt(2) * By[0][6, 14].real
    out['yb'] = math.sqrt(2) * By[3][1, 9].real
    out['ytau'] = math.sqrt(2) * By[3][7, 15].real
    out['f'] = By[IS][14, 14].real
    return out, res


# ------------------------------------------------------------------------------------------------------------
# fit polynomial forms
# ------------------------------------------------------------------------------------------------------------
LAMS = STRUCT
YS = ['yt', 'ynu', 'yb', 'ytau', 'f']
GS = ['g4', 'gL', 'gR']
MONO_Q = ([('L', a, b) for i, a in enumerate(LAMS) for b in LAMS[i:]] + [('LY', a, y) for a in LAMS for y in YS] +
          [('LG', a, gg) for a in LAMS for gg in GS] + [('YY', a, b) for i, a in enumerate(YS) for b in YS[i:]] +
          [('GG', a, b) for i, a in enumerate(GS) for b in GS[i:]])
MONO_Y = [('Y', y) for y in YS] + [('G', gg) for gg in GS]


def mono_q(c, m):
    k = m[0]
    if k == 'L':
        return c[m[1]] * c[m[2]]
    if k == 'LY':
        return c[m[1]] * c[m[2]] ** 2
    if k == 'LG':
        return c[m[1]] * c[m[2]] ** 2
    if k == 'YY':
        return c[m[1]] ** 2 * c[m[2]] ** 2
    return c[m[1]] ** 2 * c[m[2]] ** 2


def mono_y(c, m):
    return c[m[1]] ** 2


def rand_c():
    c = {k: rng.uniform(0.3, 0.9) for k in GS}
    c.update({k: rng.uniform(0.1, 1.1) for k in YS})
    c.update({k: rng.uniform(-0.6, 1.2) for k in LAMS})
    return c


NFIT = 170
samples = []
worst_closure = 0.0
for k in range(NFIT):
    c = rand_c()
    b, res = betas_numeric(c)
    worst_closure = max(worst_closure, res)
    samples.append((c, b))
say('C2 closure: worst relative least-squares residual of the 7-structure projection over %d points: %.2e' %
    (NFIT, worst_closure))
okC2 = worst_closure < 1e-10

coeffs = {}
fit_res = {}
for q in LAMS:
    Xm = np.array([[mono_q(c, m) for m in MONO_Q] for (c, b) in samples])
    yv = np.array([b[q] for (c, b) in samples])
    co, *_ = np.linalg.lstsq(Xm, yv, rcond=None)
    fit_res[q] = float(np.max(np.abs(Xm @ co - yv)))
    coeffs[q] = co
for yk in YS:
    Xm = np.array([[c[yk] * mono_y(c, m) for m in MONO_Y] for (c, b) in samples])
    yv = np.array([b[yk] for (c, b) in samples])
    co, *_ = np.linalg.lstsq(Xm, yv, rcond=None)
    fit_res[yk] = float(np.max(np.abs(Xm @ co - yv)))
    coeffs[yk] = co
say('polynomial fit residuals (max abs, 16pi^2 units):', {k: '%.1e' % v for k, v in fit_res.items()})


def rat(x):
    if abs(x) < 1e-9:
        return None
    fr = Fraction(x).limit_denominator(2000)
    return fr if abs(float(fr) - x) < 1e-8 else x


say('\nONE-LOOP BETA FUNCTIONS (16 pi^2 d/dt), nonzero coefficients:')
tables = {}
for q in LAMS:
    terms = []
    for m, v in zip(MONO_Q, coeffs[q]):
        r = rat(v)
        if r is None:
            continue
        lab = {'L': '%s*%s', 'LY': '%s*%s^2', 'LG': '%s*%s^2', 'YY': '%s^2*%s^2', 'GG': '%s^2*%s^2'}[m[0]] % (m[1], m[2])
        terms.append((lab, r))
    tables[q] = [(lab, str(r)) for lab, r in terms]
    say('  beta_%-4s = ' % q + ' + '.join('(%s) %s' % (r, lab) for lab, r in terms))
for yk in YS:
    terms = []
    for m, v in zip(MONO_Y, coeffs[yk]):
        r = rat(v)
        if r is None:
            continue
        terms.append(('%s^2' % m[1], r))
    tables[yk] = [(lab, str(r)) for lab, r in terms]
    say('  beta_%-4s = %s [ ' % (yk, yk) + ' + '.join('(%s) %s' % (r, lab) for lab, r in terms) + ' ]')

# ------------------------------------------------------------------------------------------------------------
# C3: h_d sector off -> pt_engine.ps_rhs
# ------------------------------------------------------------------------------------------------------------
def poly_betas(c):
    out = {}
    for q in LAMS:
        out[q] = sum(v * mono_q(c, m) for m, v in zip(MONO_Q, coeffs[q]))
    for yk in YS:
        out[yk] = c[yk] * sum(v * mono_y(c, m) for m, v in zip(MONO_Y, coeffs[yk]))
    return out


worst3 = 0.0
for k in range(6):
    c = rand_c()
    for z in ('ld', 'l3', 'l4', 'lds', 'yb', 'ytau'):
        c[z] = 0.0
    pb = poly_betas(c)
    nb, _ = betas_numeric(c)
    P = dict(gl=1, content=E.CONTENTS['composite'], has_s=True, has_N=True)
    hand = np.array(E.ps_rhs(0.0, [c['g4'], c['gL'], c['gR'], c['yt'], c['ynu'], c['f'], c['lu'], c['lhs'], c['ls']], P)) / E.K1
    mine = np.array([pb['yt'], pb['ynu'], pb['f'], pb['lu'], pb['lhs'], pb['ls']])
    mineN = np.array([nb['yt'], nb['ynu'], nb['f'], nb['lu'], nb['lhs'], nb['ls']])
    d = max(np.max(np.abs(mine - hand[3:])), np.max(np.abs(mineN - hand[3:]))) / max(1, np.max(np.abs(hand[3:])))
    worst3 = max(worst3, d)
say('\nC3 h_d sector off vs pt_engine.ps_rhs (y_t, y_nu, f, lam_h, lam_hs, lam_s): worst relative difference %.2e' % worst3)
okC3 = worst3 < 1e-10

# check of the polynomial against fresh numeric points (all couplings on)
worstP = 0.0
for k in range(6):
    c = rand_c()
    pb = poly_betas(c); nb, _ = betas_numeric(c)
    worstP = max(worstP, max(abs(pb[q] - nb[q]) for q in LAMS + YS) / max(1, max(abs(nb[q]) for q in LAMS + YS)))
say('polynomial vs fresh numeric points (all couplings on): worst relative difference %.2e' % worstP)

# ------------------------------------------------------------------------------------------------------------
# C4: SM limit vs the type-II 2HDM one-loop RGEs
# ------------------------------------------------------------------------------------------------------------
su3 = []
for T in E.su_gens(3):
    Mx = np.zeros((4, 4), complex); Mx[:3, :3] = T; su3.append(Mx)
T15 = np.diag([1, 1, 1, -3]).astype(complex) / (2 * math.sqrt(6))
YS_c = scal_gen('R', T3R) + scal_gen('4', math.sqrt(2 / 3) * T15)
YF = np.zeros((16, 16), complex)
YF[:8, :8] = np.kron(math.sqrt(2 / 3) * T15, I2)
YF[8:, 8:] = -(np.kron(math.sqrt(2 / 3) * T15, I2) + np.kron(I4, T3R)).conj()
GSM = ([(E.real_form(scal_gen('4', T)), ferm_gen('4', T), 0) for T in su3] +
       [(E.real_form(scal_gen('L', T)), ferm_gen('L', T), 1) for T in T2] + [(E.real_form(YS_c), YF, 2)])
S_sm = np.array([x[0] for x in GSM]); F_sm = [x[1] for x in GSM]; G_sm = np.array([x[2] for x in GSM])
Pm_sm = np.einsum('Aab,Bbc->ABac', S_sm, S_sm); Pm_sm = Pm_sm + Pm_sm.transpose(1, 0, 2, 3)
PmR_sm = Pm_sm[:, :, RED][:, :, :, RED]
Cs_sm_unit = [-(S_sm[A] @ S_sm[A])[RR] for A in range(len(GSM))]


def quartic_beta_sm(lam_t, Y, gsm):
    gw = gsm[G_sm] ** 2
    L2 = np.einsum('abef,efcd->abcd', lam_t, lam_t)
    L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)
    W = np.sqrt(gw)[:, None] * np.sqrt(gw)[None, :]
    Pw = PmR_sm * W[:, :, None, None]
    A1 = np.einsum('ABab,ABcd->abcd', Pw, Pw)
    A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
    Cs = sum(w * c for w, c in zip(gw, Cs_sm_unit))
    YR = Y[RED]
    Yd = np.conj(YR).transpose(0, 2, 1)
    M = np.einsum('aij,bjk->abik', YR, Yd)
    nf = M.shape[-1]
    Tt = (M.reshape(NR * NR, nf * nf) @ M.transpose(0, 1, 3, 2).reshape(NR * NR, nf * nf).T).real.reshape(NR, NR, NR, NR)
    H = 6.0 * sym4(Tt)
    Y2 = np.einsum('aij,bij->ab', np.conj(YR), YR).real

    def legs(Mx):
        return (np.einsum('ae,ebcd->abcd', Mx, lam_t) + np.einsum('be,aecd->abcd', Mx, lam_t)
                + np.einsum('ce,abed->abcd', Mx, lam_t) + np.einsum('de,abce->abcd', Mx, lam_t))
    return L2 - 4 * H + 3 * A + legs(Y2) - 3 * legs(Cs)


def thdm_typeII(l1, l2, l3, l4, gg, gp, yt, yb, ytau):
    """Standard one-loop type-II 2HDM RGEs (16 pi^2 d/dt), lam5 = 0, Phi2 -> up quarks, Phi1 -> down quarks, leptons."""
    G, Gp = gg ** 2, gp ** 2
    T, B, TA = yt ** 2, yb ** 2, ytau ** 2
    b1 = (12 * l1 ** 2 + 4 * l3 ** 2 + 4 * l3 * l4 + 2 * l4 ** 2 + 0.75 * (3 * G ** 2 + Gp ** 2 + 2 * G * Gp)
          - 3 * l1 * (3 * G + Gp) + 4 * l1 * (3 * B + TA) - 4 * (3 * B ** 2 + TA ** 2))
    b2 = (12 * l2 ** 2 + 4 * l3 ** 2 + 4 * l3 * l4 + 2 * l4 ** 2 + 0.75 * (3 * G ** 2 + Gp ** 2 + 2 * G * Gp)
          - 3 * l2 * (3 * G + Gp) + 12 * l2 * T - 12 * T ** 2)
    b3 = ((l1 + l2) * (6 * l3 + 2 * l4) + 4 * l3 ** 2 + 2 * l4 ** 2 + 0.75 * (3 * G ** 2 + Gp ** 2 - 2 * G * Gp)
          - 3 * l3 * (3 * G + Gp) + 2 * l3 * (3 * T + 3 * B + TA) - 12 * T * B)
    b4 = (2 * (l1 + l2) * l4 + 8 * l3 * l4 + 4 * l4 ** 2 + 3 * G * Gp - 3 * l4 * (3 * G + Gp)
          + 2 * l4 * (3 * T + 3 * B + TA) + 12 * T * B)
    return b1, b2, b3, b4


worst4 = 0.0
for k in range(5):
    lu, ld, l3, l4 = rng.uniform(-0.3, 0.8, 4)
    g3, gg, gp = rng.uniform(0.3, 1.1, 3)
    yt, yb, ytau = rng.uniform(0.1, 1.0, 3)
    c = dict(lu=lu, ld=ld, l3=l3, l4=l4, lhs=0.0, lds=0.0, ls=0.0)
    Bt = quartic_beta_sm(quartic_tensor(c), yukawa_mats(yt, 0.0, yb, ytau, 0.0), np.array([g3, gg, gp]))
    pr, res = project(Bt)
    mine = (2 * pr['ld'], 2 * pr['lu'], pr['l3'] + pr['l4'], -pr['l4'])
    ref = thdm_typeII(2 * ld, 2 * lu, l3 + l4, -l4, gg, gp, yt, yb, ytau)
    d = max(abs(a - b) for a, b in zip(mine, ref)) / max(1.0, max(abs(b) for b in ref))
    worst4 = max(worst4, d)
    say('C4 trial %d: mine (lam1..lam4) %s ; 2HDM-II %s ; closure %.1e ; rel.diff %.2e' %
        (k, np.round(mine, 8), np.round(ref, 8), res, d))
okC4 = worst4 < 1e-10
say('C4 worst relative difference: %.2e' % worst4)

# ------------------------------------------------------------------------------------------------------------
# two-loop gauge: Yukawa trace coefficients (1/d(G_a)) Tr[C2_a(F) sum Y Y+]
# ------------------------------------------------------------------------------------------------------------
fg = [[ferm_gen('4', T) for T in T4], [ferm_gen('L', T) for T in T2], [ferm_gen('R', T) for T in T2]]


def yuk2(Y):
    YY = np.einsum('aij,akj->ik', Y, np.conj(Y))
    return [np.trace(sum(t @ t for t in fg[a]) @ YY).real / d for a, d in zip(range(3), (15, 3, 3))]


Y2C = {k: yuk2(yukawa_mats(*[1.0 if kk == k else 0.0 for kk in YS])) for k in YS}
say('\ntwo-loop Yukawa trace coefficients (SU4, SU2L, SU2R):', {k: np.round(v, 10).tolist() for k, v in Y2C.items()})

say('\nCHECKS: C1 %s  C2 %s  C3 %s  C4 %s' % (okC1, okC2, okC3, okC4))
out = dict(MONO_Q=MONO_Q, MONO_Y=MONO_Y, coeffs={k: v.tolist() for k, v in coeffs.items()}, tables=tables,
           yuk2=Y2C, fit_residuals=fit_res, closure=worst_closure, checks=dict(C1=okC1, C2=okC2, C3=okC3, C4=okC4),
           C3=worst3, C4=worst4, poly_vs_numeric=worstP)
L.save('srb_beta_coeffs.json', out)
