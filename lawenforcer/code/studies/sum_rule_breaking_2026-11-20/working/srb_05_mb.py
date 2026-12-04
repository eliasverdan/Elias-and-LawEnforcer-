"""srb_05_mb.py -- Test SRB, mechanism M-b: (15,2,2) doublets in the light Higgs.

PART 1 (algebra, checked numerically).  For any canonically normalised direction h in the space of Dirac fluctuations
(here: the up-type columns of a (1,2,2) and of the T15 component of a (15,2,2), and the down-type columns), the
spectral kinetic term Tr(D Phi D Phi^+)/(4 g^2) and the single-trace quartic give, for h's own couplings,
     sum_f y_f(h)^2 = 4 g^2   and   lambda(h) = sum_f y_f(h)^4 / (4 g^2),   lambda_hs(h) = 2 y_nu(h)^2,
whatever the composition.  The admixture angle theta of the (15,2,2) is therefore Test A's n:
     y_t(h) = g cos(th) + (g/sqrt3) sin(th),  y_nu(h) = g cos(th) - sqrt3 g sin(th),  n = (y_nu/y_t)^2.
PART 2 (running; what Test A's reduced model left out).  With the light Higgs partly in the (15,2,2):
  (a) its gauge interactions include SU(4) (Casimir and boxes of the (15,2,2) component);
  (b) the orthogonal combination H' = -sin(th) h_1 + cos(th) h_15 is present in the PS phase with spectrally fixed
      Yukawas y_t(H') = -g sin(th) + (g/sqrt3) cos(th), y_nu(H') = -g sin(th) - sqrt3 g cos(th) and the single-trace
      quartics (portals with h and s).
  Computed with the general one-loop formulas on explicit (1,2,2) + (15,2,2) + (4,1,2) representation matrices (144 real
  scalars), reduced loops over the tracked fields {h, H', s} (Test A's scheme), the quartic TENSOR run directly, the
  gauge trajectory taken from the engine's Test A fit at each n (the extra Yukawas' two-loop effect on the gauge running
  is neglected: an approximation, stated).  Light direction at m_R = the field h (declared splitting); H' removed at m_R
  (no tree threshold: no vev).  Pole relation at mu = M_t.
  Runs: B0 validation (h gauge-wise a pure (1,2,2), no H')   -> must reproduce Test A (n* = 1.97100, M_t = 181.33);
        B1 h with its (15,2,2) gauge component, no H';  B2 = B1 + H' (the spectral span's second doublet);
        B3 = B2 on the other branch (y_nu/y_t < 0, large admixture).

EXPECTED OUTCOME (written before the first run): Part 1 identities hold to round-off.  B0 reproduces Test A within
0.02 GeV.  On the minimal branch (y_nu/y_t > 0) sin^2(theta) is about 0.03 at n = 2, so B1 differs from B0 by < 0.2 GeV;
B2's H' (y_t(H') about 0.39, |y_nu(H')| about 0.8 at Lambda) lowers y_t(m_R) through the top wave function (about -0.5%)
while its portals lower lambda(m_R): net |dM_t| < 1.5 GeV, either sign.  B3 (sin^2 theta about 0.87) changes the gauge
running of the light quartic substantially; |dM_t| a few GeV at most.  No branch reaches 172.57 GeV.
Usage: py -3.11 -u srb_05_mb.py > srb_05_mb_output.txt
"""
import math, itertools
import numpy as np
from scipy.optimize import brentq
import srb_lib as L
E = L.E
say = L.say
L.provenance(__file__, call_engine_startup=False)
PI = math.pi
K1 = E.K1
I = E.INPUTS
rng = np.random.default_rng(7)
rec = {}

# ------------------------------------------------------------------------------------------------------------
# representation matrices: z = [Phi (4: 2a+i), Sigma (60: 4 + 4A + 2a+i), Delta (8: 64 + 2 alpha + i)]
# ------------------------------------------------------------------------------------------------------------
T4 = E.su_gens(4); T2 = E.su_gens(2)
I2, I4, I15 = np.eye(2), np.eye(4), np.eye(15)
NC = 72
fABC = np.zeros((15, 15, 15))
for A in range(15):
    for B in range(15):
        comm = T4[A] @ T4[B] - T4[B] @ T4[A]
        for C in range(15):
            fABC[A, B, C] = (-2j * np.trace(comm @ T4[C])).real
Tadj = [-1j * fABC[B] for B in range(15)]                 # (T^B_adj)_{AC} = -i f^{BAC}


def gen(kind, T, B=None):
    t = np.zeros((NC, NC), complex)
    if kind == '4':
        t[4:64, 4:64] = np.kron(Tadj[B], I4)
        t[64:, 64:] = np.kron(T, I2)
    elif kind == 'L':
        t[:4, :4] = np.kron(T, I2)
        t[4:64, 4:64] = np.kron(I15, np.kron(T, I2))
    elif kind == 'R':
        t[:4, :4] = -np.kron(I2, T.T)
        t[4:64, 4:64] = np.kron(I15, -np.kron(I2, T.T))
        t[64:, 64:] = np.kron(I4, T)
    return t


GENS = [gen('4', T4[B], B) for B in range(15)] + [gen('L', T) for T in T2] + [gen('R', T) for T in T2]
GRP = np.array([0] * 15 + [1] * 3 + [2] * 3)
SR = np.array([E.real_form(t) for t in GENS])               # 21 x 144 x 144
NS = 2 * NC
# checks: algebra closure on Sigma (Casimir) and antisymmetry
C2_unit = [-(SR[A] @ SR[A]) for A in range(21)]
iS15_0 = 4 + 4 * 14 + 0                                      # Sigma^{15}_{a=0,i=0} complex index
c4 = sum(C2_unit[A] for A in range(15))[iS15_0, iS15_0]
cL = sum(C2_unit[A] for A in range(15, 18))[iS15_0, iS15_0]
cR = sum(C2_unit[A] for A in range(18, 21))[iS15_0, iS15_0]
say('Casimirs on the (15,2,2) component (expected 4, 3/4, 3/4): SU4 %.6f  SU2L %.6f  SU2R %.6f' % (c4, cL, cR))
say('max |R + R^T| = %.1e' % max(np.max(np.abs(R + R.T)) for R in SR))


def ferm_gen(kind, T):
    t = np.zeros((16, 16), complex)
    if kind == '4':
        t[:8, :8] = np.kron(T, I2); t[8:, 8:] = np.kron(-T.conj(), I2)
    elif kind == 'L':
        t[:8, :8] = np.kron(I4, T)
    elif kind == 'R':
        t[8:, 8:] = np.kron(I4, -T.conj())
    return t


FG = [ferm_gen('4', T) for T in T4] + [ferm_gen('L', T) for T in T2] + [ferm_gen('R', T) for T in T2]


# ------------------------------------------------------------------------------------------------------------
# reduced fields {h (4 real), H' (4 real), s (1 real)}
# ------------------------------------------------------------------------------------------------------------
def reduced_basis(th_gauge, with_Hp=True):
    cols = []
    for (ca, cb) in ((math.cos(th_gauge), math.sin(th_gauge)), (-math.sin(th_gauge), math.cos(th_gauge))):
        for a in (0, 1):                                    # SU(2)_L component of column i = 0
            iP, iS = 2 * a + 0, 4 + 4 * 14 + 2 * a + 0
            for part in (0, 1):                             # x, y
                v = np.zeros(NS); v[part * NC + iP] = ca; v[part * NC + iS] = cb
                cols.append(v)
    v = np.zeros(NS); v[64 + 6 + 0] = 1.0; cols.append(v)    # s = sqrt2 Re Delta_{3,0}
    P = np.array(cols).T
    keep = list(range(4)) + (list(range(4, 8)) if with_Hp else []) + [8]
    return P[:, keep]
# reduced index order: h: (a0 x, a0 y, a1 x, a1 y) ; H' same ; s last


def yukawas(yh, yH, f, with_Hp=True):
    """yh = (y_t(h), y_nu(h)), yH = (y_t(H'), y_nu(H')); Phi* convention; Weyl matrices 16x16 per reduced real field."""
    fields = [yh] + ([yH] if with_Hp else [])
    nr = 4 * len(fields) + 1
    Y = np.zeros((nr, 16, 16), complex)
    for k, (yt, yn) in enumerate(fields):
        for a in (0, 1):
            for alpha in range(4):
                y = yt if alpha < 3 else yn
                Lf, Rf = 2 * alpha + a, 8 + 2 * alpha + 0
                for part, ph in ((0, 1.0), (1, -1j)):
                    idx = 4 * k + 2 * a + part
                    Y[idx, Lf, Rf] += ph * y / math.sqrt(2); Y[idx, Rf, Lf] += ph * y / math.sqrt(2)
    Y[nr - 1, 14, 14] = f
    return Y


def sym4(Tn):
    out = np.zeros_like(Tn)
    for p in itertools.permutations(range(4)):
        out += Tn.transpose(p)
    return out / 24.0


def spectral_quartic(Y, g):
    """lambda_abcd from V4 = [Tr((M M+)^2) + 2 Tr(M+M R R+) + (1/2) Tr((R R+)^2)]/(4 g^2) with M the (L, R^c) block and
    R the (R^c, R^c) block of sum_a phi_a Y^a."""
    Mb = Y[:, :8, 8:]
    Rb = Y[:, 8:, 8:]
    Md = np.conj(Mb).transpose(0, 2, 1)
    Rd = np.conj(Rb).transpose(0, 2, 1)
    TD = np.einsum('aij,bjk,ckl,dli->abcd', Mb, Md, Mb, Md).real
    TP = np.einsum('aij,bjk,ckl,dli->abcd', Md, Mb, Rb, Rd).real
    TM = np.einsum('aij,bjk,ckl,dli->abcd', Rb, Rd, Rb, Rd).real
    return 24.0 * sym4(TD + 2 * TP + 0.5 * TM) / (4 * g * g)


# ------------------------------------------------------------------------------------------------------------
# PART 1: identities for random light directions (up and down columns, (1) and (15) channels, phi and phi~ types)
# ------------------------------------------------------------------------------------------------------------
say('\n=== PART 1: light-Higgs sum rule for random compositions ===')
g0 = 0.53
w15 = np.array([1, 1, 1, -3]) / math.sqrt(12)
w1 = np.array([1, 1, 1, 1]) / 2.0
worst = 0.0
for trial in range(6):
    # D_F-level couplings of four neutral directions: up-(1), up-(15), down-(1), down-(15) (unit trace-norm each)
    c = rng.normal(size=4) + 1j * rng.normal(size=4)
    c /= np.linalg.norm(c)
    # canonically normalised light direction: couplings to (t x3, nu) and (b x3, tau)
    yu = 2 * g0 * (c[0] * w1 + c[1] * w15)
    yd = 2 * g0 * (c[2] * w1 + c[3] * w15)
    s2 = 3 * abs(yu[0]) ** 2 + abs(yu[3]) ** 2 + 3 * abs(yd[0]) ** 2 + abs(yd[3]) ** 2
    # single-trace quartic of this direction / (4 g^2): Tr((Y Y+)^2) over the diagonal entries
    s4 = 3 * abs(yu[0]) ** 4 + abs(yu[3]) ** 4 + 3 * abs(yd[0]) ** 4 + abs(yd[3]) ** 4
    lam_dir = s4 / (4 * g0 * g0)
    # independent route: build the 8x8 L-R block for this neutral direction and take traces
    Mb = np.zeros((8, 8), complex)
    for alpha in range(4):
        Mb[2 * alpha + 0, 2 * alpha + 0] = yu[alpha]
        Mb[2 * alpha + 1, 2 * alpha + 1] = yd[alpha]
    tr2 = np.trace(Mb @ Mb.conj().T).real
    tr4 = np.trace(Mb @ Mb.conj().T @ Mb @ Mb.conj().T).real
    worst = max(worst, abs(tr2 - 4 * g0 * g0), abs(tr4 / (4 * g0 * g0) - lam_dir), abs(s2 - 4 * g0 * g0))
    say('  trial %d: sum y^2 = %.12f (4g^2 = %.12f) ; lambda(h) = %.6f = sum y^4/(4g^2) = %.6f' %
        (trial, s2, 4 * g0 * g0, tr4 / (4 * g0 * g0), lam_dir))
say('  worst deviation %.1e' % worst)
rec['part1_worst'] = worst
say('  theta <-> n map (up column, (1) + (15) T15 channel):')
for th in (-0.30, -0.20, -0.1625, -0.10, 0.0, 0.5, 1.0, 1.21, 1.3):
    yt = g0 * math.cos(th) + g0 / math.sqrt(3) * math.sin(th)
    yn = g0 * math.cos(th) - math.sqrt(3) * g0 * math.sin(th)
    say('    theta = %+.4f : sin^2 = %.4f  y_t = %.4f  y_nu = %+.4f  n = %.4f  3y_t^2 + y_nu^2 = %.6f' %
        (th, math.sin(th) ** 2, yt, yn, (yn / yt) ** 2, 3 * yt * yt + yn * yn))


def theta_of_n(n, branch=+1):
    """y_nu/y_t = branch*sqrt(n): cos - sqrt3 sin = r (cos + sin/sqrt3)  ->  tan(th) = (1 - r)/(sqrt3 + r/sqrt3)."""
    r = branch * math.sqrt(n)
    return math.atan2(1 - r, math.sqrt(3) + r / math.sqrt(3))


# ------------------------------------------------------------------------------------------------------------
# PART 2: tensor running
# ------------------------------------------------------------------------------------------------------------
class Model:
    def __init__(self, th_gauge, with_Hp):
        self.P = reduced_basis(th_gauge, with_Hp)
        self.nr = self.P.shape[1]
        Pm = np.einsum('Aab,Bbc->ABac', SR, SR)
        Pm = Pm + Pm.transpose(1, 0, 2, 3)
        self.PmR = np.einsum('ai,ABab,bj->ABij', self.P, Pm, self.P)
        self.C2R = [self.P.T @ C2_unit[A] @ self.P for A in range(21)]
        self.with_Hp = with_Hp

    def beta(self, lam, Y, g):
        gw = g[GRP] ** 2
        nr = self.nr
        L2 = np.einsum('abef,efcd->abcd', lam, lam)
        L2 = L2 + L2.transpose(0, 2, 1, 3) + L2.transpose(0, 3, 2, 1)
        W = np.sqrt(gw)[:, None] * np.sqrt(gw)[None, :]
        Pw = self.PmR * W[:, :, None, None]
        A1 = np.einsum('ABab,ABcd->abcd', Pw, Pw)
        A = A1 + A1.transpose(0, 2, 1, 3) + A1.transpose(0, 3, 2, 1)
        Cs = sum(w * c for w, c in zip(gw, self.C2R))
        Yd = np.conj(Y).transpose(0, 2, 1)
        M = np.einsum('aij,bjk->abik', Y, Yd)
        Tt = (M.reshape(nr * nr, 256) @ M.transpose(0, 1, 3, 2).reshape(nr * nr, 256).T).real.reshape(nr, nr, nr, nr)
        H = 6.0 * sym4(Tt)
        Y2 = np.einsum('aij,bij->ab', np.conj(Y), Y).real

        def legs(Mx):
            return (np.einsum('ae,ebcd->abcd', Mx, lam) + np.einsum('be,aecd->abcd', Mx, lam)
                    + np.einsum('ce,abed->abcd', Mx, lam) + np.einsum('de,abce->abcd', Mx, lam))
        bl = L2 - 4 * H + 3 * A + legs(Y2) - 3 * legs(Cs)
        CF = sum(w * (t @ t) for w, t in zip(gw, FG))
        Y2F = np.einsum('bij,bjk->ik', Yd, Y)
        bY = (0.5 * (np.einsum('ij,ajk->aik', Y2F.T, Y) + np.einsum('aij,jk->aik', Y, Y2F))
              + 2 * np.einsum('bij,ajk,bkl->ail', Y, Yd, Y) + np.einsum('ba,bij->aij', Y2, Y)
              - 3 * (np.einsum('ij,ajk->aik', CF.T, Y) + np.einsum('aij,jk->aik', Y, CF)))
        return K1 * bl, K1 * bY


def run_ps(model, lam0, Y0, gsol, tL, tR):
    nr = model.nr
    nl = nr ** 4
    shY = Y0.shape

    def rhs(t, z):
        lam = z[:nl].reshape(nr, nr, nr, nr)
        Y = (z[nl:nl + Y0.size] + 1j * z[nl + Y0.size:]).reshape(shY)
        g = gsol(t)[:3]
        bl, bY = model.beta(lam, Y, g)
        return np.concatenate([bl.ravel(), bY.real.ravel(), bY.imag.ravel()])
    z0 = np.concatenate([lam0.ravel(), Y0.real.ravel(), Y0.imag.ravel()])
    sol = E.integrate(rhs, tL, tR, z0, rtol=1e-9, atol=1e-11)
    z = sol.y[:, -1]
    return z[:nl].reshape(nr, nr, nr, nr), (z[nl:nl + Y0.size] + 1j * z[nl + Y0.size:]).reshape(shY)


def evaluate_mb(n, mode, cache):
    cfg = E.default_cfg()
    x, _ = E.gauge_fit(n, cfg, cache.get('x'))
    cache['x'] = x
    trA = E.down_run(x, n, cfg, dense=True)
    seg = trA.segments[0][0]
    tR, tL = x[0], x[0] + x[1]
    g = math.sqrt(4 * PI / x[2])
    th = theta_of_n(n, mode['branch'])
    yt_h = g * math.cos(th) + g / math.sqrt(3) * math.sin(th)
    yn_h = g * math.cos(th) - math.sqrt(3) * g * math.sin(th)
    yt_H = -g * math.sin(th) + g / math.sqrt(3) * math.cos(th)
    yn_H = -g * math.sin(th) - math.sqrt(3) * g * math.cos(th)
    model = cache.setdefault(('model', round(th, 12), mode['gauge_mix'], mode['Hp']),
                             Model(th if mode['gauge_mix'] else 0.0, mode['Hp']))
    Y0 = yukawas((yt_h, yn_h), (yt_H, yn_H), 2 * g, mode['Hp'])
    lam0 = spectral_quartic(Y0, g)
    lam, Y = run_ps(model, lam0, Y0, seg.sol, tL, tR)
    ih, isx = 0, model.nr - 1
    lh, lhs, ls = lam[ih, ih, ih, ih] / 6, lam[ih, ih, isx, isx] / 2, lam[isx, isx, isx, isx] / 6
    lamSM = lh - lhs ** 2 / ls
    ytSM = math.sqrt(2) * Y[0, 0, 8].real
    yp = trA.yps_m
    g1, g2, g3 = E.match_ps_to_sm(yp[:3])
    sm = E.integrate(E.sm_rhs, tR, math.log(I['MZ']), [g1, g2, g3, ytSM, lamSM], args=(2, False), dense=True)

    def sc(Mx):
        yy = sm.sol(math.log(Mx))
        return E.invert_pole(yy[4], yy[3], I['alphas'])[1] - Mx
    Ms = brentq(sc, 100, 320, xtol=1e-11)
    yy = sm.sol(math.log(Ms))
    Mh, Mt = E.invert_pole(yy[4], yy[3], I['alphas'])
    out = dict(n=n, theta=th, sin2=math.sin(th) ** 2, Mh=Mh, Mt=Mt, lam_match=lamSM, lh=lh, lhs=lhs, ls=ls, yt_mR=ytSM,
               ynu_mR=math.sqrt(2) * Y[0, 6, 14].real, couplings_L=(yt_h, yn_h, yt_H, yn_H), g=g, mR=math.exp(tR),
               lh0=lam0[ih, ih, ih, ih] / 6, lhs0=lam0[ih, ih, isx, isx] / 2, ls0=lam0[isx, isx, isx, isx] / 6)
    if mode['Hp']:
        out['yt_H_mR'] = math.sqrt(2) * Y[4, 0, 8].real
        out['ynu_H_mR'] = math.sqrt(2) * Y[4, 6, 14].real
        out['l_hhHH'] = lam[0, 0, 4, 4] / 2
    return out


def fit_mb(mode, n0, w=0.25):
    cache = {}
    a, b = max(0.05, n0 - w), min(3.0, n0 + w)
    fa = evaluate_mb(a, mode, cache)['Mh'] - L.MH_T
    fb = evaluate_mb(b, mode, cache)['Mh'] - L.MH_T
    if fa * fb > 0:
        return None
    ns = brentq(lambda n: evaluate_mb(n, mode, cache)['Mh'] - L.MH_T, a, b, xtol=1e-7)
    return evaluate_mb(ns, mode, cache)


MODES = [('B0', dict(branch=+1, gauge_mix=False, Hp=False), 1.971),
         ('B1', dict(branch=+1, gauge_mix=True, Hp=False), 1.971),
         ('B2', dict(branch=+1, gauge_mix=True, Hp=True), 1.95),
         ('B3', dict(branch=-1, gauge_mix=True, Hp=True), 1.95)]
say('\n=== PART 2: tensor running with the (15,2,2) admixture and its partner ===')
for (lab, mode, n0) in MODES:
    r = None
    for w in (0.25, 0.6, 1.2):
        try:
            r = fit_mb(mode, n0, w)
        except Exception as ex:
            say('  %s: failed (%s)' % (lab, ex)); r = None; break
        if r is not None:
            break
    if r is None:
        say('  %s %s: no n* found' % (lab, mode)); rec[lab] = None; continue
    say('  %s %s: n* = %.5f  sin^2(theta) = %.4f  M_t = %.3f  M_h = %.3f  lam(m_R) = %+.5f  y_t(m_R) = %.5f  '
        'y_nu(m_R) = %.5f' % (lab, mode, r['n'], r['sin2'], r['Mt'], r['Mh'], r['lam_match'], r['yt_mR'], r['ynu_mR']))
    say('       at Lambda: y_t(h) %.4f y_nu(h) %+.4f y_t(H\') %+.4f y_nu(H\') %+.4f ; lam_h %.4f lam_hs %.4f lam_s %.4f '
        '(Test A form: %.4f %.4f %.4f)' % (r['couplings_L'] + (r['lh0'], r['lhs0'], r['ls0'],
                                           4 * r['g'] ** 2 * (3 + r['n'] ** 2) / (3 + r['n']) ** 2,
                                           8 * r['g'] ** 2 * r['n'] / (3 + r['n']), 8 * r['g'] ** 2)))
    if 'yt_H_mR' in r:
        say('       H\' at m_R: y_t %+.4f y_nu %+.4f ; portal |h|^2|H\'|^2-type lambda_{hhH\'H\'}/2 = %.4f' %
            (r['yt_H_mR'], r['ynu_H_mR'], r['l_hhHH']))
    rec[lab] = {k: v for k, v in r.items()}
    L.save('srb_05_mb.json', rec)
if rec.get('B0'):
    say('\n  B0 control deviation: dn = %.2e, dM_t = %+.4f GeV (Test A 1.97100, 181.331)' %
        (rec['B0']['n'] - 1.97100, rec['B0']['Mt'] - 181.331))
for lab in ('B1', 'B2', 'B3'):
    if rec.get(lab) and rec.get('B0'):
        say('  %s - B0: dM_t = %+.3f GeV' % (lab, rec[lab]['Mt'] - rec['B0']['Mt']))
L.save('srb_05_mb.json', rec)
say('\nDONE')
