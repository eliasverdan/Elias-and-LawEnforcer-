"""ref_05_span15.py -- referee estimate of the item the report left open (its section 11 item 6): the Yukawa and quartic
effects of the WHOLE (15,2,2) when the light Higgs carries its admixture (M-b) under the spectral normalisation.

Why it is needed.  y_nu != y_t at Lambda requires the (15,2,2) admixture (M-b).  SU(4) invariance of the (15,2,2) Yukawa
term psi_L Sigma^A T^A psi_R fixes the couplings of its colour-octet and leptoquark doublets to be those of its colour-
singlet (T15) doublet, and the spectral trace fixes each canonical component's coupling: in the matrix-unit basis of the
(1,2,2)+(15,2,2) span (both columns) every complex component F_{alpha beta adot} couples Q^{alpha a} R^c_{beta adot}
with strength 2g (checked in ref_02 part A), and the Dirac quartic is the single trace 4g^2 Tr((Phi Phi^+)^2).  The report's
B4 put the whole (15,2,2) into the gauge running but gave its octet and leptoquark doublets (and the down column) no
Yukawas and no portals; that is not SU(4)-covariant.

Method (an ESTIMATE, not a computation of the full model).  Fields: the light doublet h (direction (1,1,1,sqrt n)/sqrt(3+n)
on the up-column diagonal, Test A's couplings exactly, R2), the singlet s, and the 31 heavy complex doublets that complete
the span (3 diagonal + 12 off-diagonal up-column directions, 16 down-column directions), all at m_R (protocol rule).
 1. At Lambda, with the exact single-trace quartic and the exact Yukawas, the one-loop (MV/LWX) contributions of the heavy
    doublets to the betas of the light couplings (y_t, y_nu of h; f; lam_h, lam_hs, lam_s) are computed exactly
    (scalar-loop Lambda^2 terms with at least one heavy line; fermion-leg and vertex terms of the heavy Yukawas).
 2. They are added as SOURCES to Test A's own PS running (engine ps_rhs, gauge content F1+F2+F3 = the M-c set +F3), and
    n is fitted to M_h = 125.20 GeV; M_t predicted (pole at mu = M_t).  Variants: LL (sources constant), SC (sources
    scaled with the running of the light top coupling: Yukawa legs ~ y^2, portal terms ~ y^4), HALF (sources x 0.5, as
    if the heavy doublets lived on half the logarithmic range).  The heavy couplings' own running and the extra
    two-loop gauge terms are not followed (stated approximations).

EXPECTED OUTCOME (written before the first run): the heavy-doublet sources are an order of magnitude larger than Test A's
own terms: 16 pi^2 d ln y_t/dt gains about +8.7 (Test A: about 1.5 from Yukawas) and 16 pi^2 beta(lam_h) gains about +20
to +35 from portals; in LL the light quartic at m_R is driven so negative that no n in [0,3] fits M_h (the configuration
then fails Test A's rule by non-existence of n*); if a fit exists in HALF or SC it has M_t above Test A's value (the
portal effect, which forces smaller n, outweighs the y_t wave-function effect).  Either way the full (15,2,2) does not
bring M_t to 172.57 GeV.
Usage: py -3.11 -u ref_05_span15.py > ref_05_span15_output.txt
"""
import math, itertools
import numpy as np
from scipy.optimize import brentq
import ref_lib as R
E = R.E
I = R.I
say = R.say
R.header(__file__)
PI = R.PI
L16 = 16 * PI * PI
wQ, wR = R.wQ, R.wR
F1 = [('1', '2', '2', 1)]; F2 = [('4', '1', '2', 1)]; F3 = [('15', '2', '2', 1)]


def unit_index(al, be, ad):
    return (al * 4 + be) * 2 + ad


def build(g, n):
    """Yukawa stack for [h (4 real) | 31 heavy doublets (124 real) | s]; returns Y (129 x 16 x 16)."""
    d = np.array([1, 1, 1, math.sqrt(n)]) / math.sqrt(3 + n)
    # complex directions over the 32 units, for ONE SU(2)_L component
    dirs = []
    uh = np.zeros(32);
    for al in range(4):
        uh[unit_index(al, al, 0)] = d[al]
    dirs.append(uh)
    # diagonal up-column completion
    D = np.zeros((32, 4))
    for al in range(4):
        D[unit_index(al, al, 0), al] = 1.0
    Qm, _ = np.linalg.qr(np.column_stack([uh @ D] + [np.eye(4)[:, k] for k in range(4)]))
    for k in range(1, 4):
        v = D @ Qm[:, k]; dirs.append(v)
    for al in range(4):
        for be in range(4):
            if al != be:
                v = np.zeros(32); v[unit_index(al, be, 0)] = 1.0; dirs.append(v)
    for al in range(4):
        for be in range(4):
            v = np.zeros(32); v[unit_index(al, be, 1)] = 1.0; dirs.append(v)
    Dm = np.array(dirs)
    assert Dm.shape == (32, 32) and np.allclose(Dm @ Dm.T, np.eye(32), atol=1e-12)
    nr = 4 * 32 + 1
    Y = np.zeros((nr, 16, 16), complex)
    for X, u in enumerate(Dm):
        for a in (0, 1):
            for al in range(4):
                for be in range(4):
                    for ad in range(2):
                        c = 2 * g * u[unit_index(al, be, ad)]
                        if c == 0.0:
                            continue
                        i, j = wQ(al, a), wR(be, ad)
                        for part, ph in ((0, 1.0), (1, 1j)):
                            idx = 4 * X + 2 * a + part
                            Y[idx, i, j] += ph * c / math.sqrt(2); Y[idx, j, i] += ph * c / math.sqrt(2)
    Y[nr - 1, wR(3, 0), wR(3, 0)] = 2 * g
    return Y


def lam_slice(Y, g, a, b):
    """lambda_{a b c d} for all (c, d), from V4 = [Tr((MM+)^2) + 2 Tr(M+M RR+) + (1/2) Tr((RR+)^2)]/(4 g^2)."""
    Mall = Y[:, :8, 8:]; Rall = Y[:, 8:, 8:]
    out = np.zeros((Y.shape[0], Y.shape[0]))
    syms = ['a', 'b', 'c', 'd']
    chain = [('i', 'j'), ('j', 'k'), ('k', 'l'), ('l', 'i')]
    for perm in itertools.permutations(syms):
        for kind, coef in (('D', 1.0), ('P', 2.0), ('M', 0.5)):
            if kind == 'D':
                mats = [Mall, Mall, Mall, Mall]; dag = [False, True, False, True]
            elif kind == 'P':
                mats = [Mall, Mall, Rall, Rall]; dag = [True, False, False, True]
            else:
                mats = [Rall, Rall, Rall, Rall]; dag = [False, True, False, True]
            ops, subs = [], []
            for pos in range(4):
                s = perm[pos]
                r, c_ = chain[pos]
                if dag[pos]:
                    idx = c_ + r
                else:
                    idx = r + c_
                if s in ('a', 'b'):
                    m = mats[pos][a if s == 'a' else b]
                    ops.append(np.conj(m) if dag[pos] else m); subs.append(idx)
                else:
                    st = mats[pos]
                    ops.append(np.conj(st) if dag[pos] else st); subs.append(('c' if s == 'c' else 'd') + idx)
            expr = ','.join(subs) + '->cd'
            out += coef * np.einsum(expr, *ops, optimize=True).real
    return out / (4 * g * g)


def sources(g, n):
    Y = build(g, n)
    nr = Y.shape[0]; s = nr - 1; h0 = 0
    light = [0, 1, 2, 3, s]
    heavy = [k for k in range(nr) if k not in light]
    Lhh = lam_slice(Y, g, h0, h0); Lhs = lam_slice(Y, g, h0, s); Lss = lam_slice(Y, g, s, s)
    mask = np.ones((nr, nr), bool); mask[np.ix_(light, light)] = False
    # checks against Test A's boundary values
    yt = 2 * g / math.sqrt(3 + n); ynu = math.sqrt(n) * yt
    chk = (Lhh[h0, h0] / 6 - (3 * yt ** 4 + ynu ** 4) / (4 * g * g), Lhh[s, s] / 2 - 2 * ynu ** 2, Lss[s, s] / 6 - 8 * g * g)
    dL_h = 3 * np.sum(Lhh[mask] ** 2) / 6
    dL_hs = (np.sum((Lhh * Lss)[mask]) + 2 * np.sum(Lhs[mask] ** 2)) / 2
    dL_s = 3 * np.sum(Lss[mask] ** 2) / 6
    full_h = 3 * np.sum(Lhh ** 2) / 6
    Yh = Y[h0]; Ys = Y[s]
    Yd = np.conj(Y).transpose(0, 2, 1)
    dY2F = np.einsum('bij,bjk->ik', Yd[heavy], Y[heavy])
    def dbeta(Ya):
        legs = 0.5 * (dY2F.T @ Ya + Ya @ dY2F)
        vert = 2 * np.einsum('bij,jk,bkl->il', Y[heavy], np.conj(Ya).T, Y[heavy])
        mix = np.einsum('b,bij->ij', np.einsum('bij,ij->b', np.conj(Y[heavy]), Ya).real, Y[heavy])
        return legs, vert, mix
    lg, vt, mx = dbeta(Yh)
    d_yt = math.sqrt(2) * np.array([lg, vt, mx])[:, wQ(0, 0), wR(0, 0)].real / yt
    # run 2: guard y_nu = 0 at n = 0 (run 1 produced NaN there and the n = 0 integration stalled; it was stopped)
    d_ynu = (math.sqrt(2) * np.array([lg, vt, mx])[:, wQ(3, 0), wR(3, 0)].real / ynu) if ynu > 0 else np.zeros(3)
    lg, vt, mx = dbeta(Ys)
    d_f = np.array([lg, vt, mx])[:, wR(3, 0), wR(3, 0)].real / (2 * g)
    return dict(chk=chk, dlh=dL_h, dlhs=dL_hs, dls=dL_s, full_h=full_h, dyt=d_yt, dynu=d_ynu, df=d_f,
                portal_max=float(np.max(np.abs(Lhh[mask]))))


# ----------------------------------------------------------------------------------------------------------------
say('=== 1. heavy-doublet contributions at Lambda (16 pi^2 units; g = 0.55174, Lambda of the +F3 fit) ===')
g0 = 0.55174
src_tab = {}
for n in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
    S = sources(g0, n)
    src_tab[n] = S
    yt = 2 * g0 / math.sqrt(3 + n); ynu = math.sqrt(n) * yt; f = 2 * g0
    lh = 4 * g0 ** 2 * (3 + n * n) / (3 + n) ** 2; lhs = 8 * g0 ** 2 * n / (3 + n); ls = 8 * g0 ** 2
    eng = np.array(E.ps_rhs(0.0, [g0, g0, g0, yt, ynu, f, lh, lhs, ls],
                            dict(gl=1, content=E.CONTENTS['composite'], has_s=True, has_N=True))) * L16
    say('  n = %.1f: checks %s' % (n, ['%.1e' % c for c in S['chk']]))
    say('     16pi^2 dln y_t/dt : Test A %+.3f ; heavy legs %+.3f vertex %+.3f mixing %+.3f' %
        (eng[3] / yt, *S['dyt']))
    say('     16pi^2 dln y_nu/dt: Test A %+.3f ; heavy legs %+.3f vertex %+.3f mixing %+.3f' %
        (eng[4] / ynu if ynu else 0.0, *S['dynu']))
    say('     16pi^2 dln f/dt   : Test A %+.3f ; heavy legs %+.3f vertex %+.3f' % (eng[5] / f, S['df'][0], S['df'][1]))
    say('     16pi^2 beta(lam_h): Test A %+.3f ; heavy scalar loops %+.3f   (max |portal| lambda_hhef %.3f)'
        % (eng[6], S['dlh'], S['portal_max']))
    say('     16pi^2 beta(lam_hs): Test A %+.3f ; heavy %+.3f ;  16pi^2 beta(lam_s): Test A %+.3f ; heavy %+.3f'
        % (eng[7], S['dlhs'], eng[8], S['dls']))
ns_tab = sorted(src_tab)


def interp(key, n, comp=None):
    vals = [src_tab[k][key] if comp is None else src_tab[k][key][comp] for k in ns_tab]
    return float(np.interp(n, ns_tab, vals))


# ----------------------------------------------------------------------------------------------------------------
def evaluate(n, variant, cache):
    with R.content('composite', F1 + F2 + F3):
        cfg = E.default_cfg()
        x, _ = E.gauge_fit(n, cfg, cache.get('x'))
        cache['x'] = x
        P = E.ps_params(cfg)
        tR, u, aU = x
        tL = tR + u
        g = math.sqrt(4 * PI / aU)
        y0 = E.boundary_at_Lambda(g, n)
        sy = sum(interp('dyt', n, k) for k in range(3)) / L16
        snu = sum(interp('dynu', n, k) for k in range(3)) / L16
        sf = (interp('df', n, 0) + interp('df', n, 1)) / L16
        slh, slhs, sls = interp('dlh', n) / L16, interp('dlhs', n) / L16, interp('dls', n) / L16
        scale = dict(LL=1.0, HALF=0.5, SC=1.0)[variant]
        yt0 = y0[3]

        def rhs(t, y):
            b = np.array(E.ps_rhs(t, y, P))
            wy = (y[3] / yt0) ** 2 if variant == 'SC' else 1.0
            wl = (y[3] / yt0) ** 4 if variant == 'SC' else 1.0
            b[3] += scale * wy * sy * y[3]
            b[4] += scale * wy * snu * y[4]
            b[5] += scale * wy * sf * y[5]
            b[6] += scale * wl * slh
            b[7] += scale * wl * slhs
            b[8] += scale * wl * sls
            return b
        def blow(t, y):                                   # run 2: stop if a quartic runs away (|lam| > 30)
            return 30.0 - max(abs(y[6]), abs(y[7]), abs(y[8]))
        blow.terminal = True; blow.direction = -1
        ps = R.solve_ivp(rhs, (tL, tR), y0, method='DOP853', rtol=1e-10, atol=1e-12, events=blow)
        if ps.status == 1:
            return dict(n=n, Mh=float('nan'), Mt=float('nan'), lam_mR=float('nan'), yt_mR=float('nan'),
                        lh_mR=float('nan'), lhs_mR=float('nan'), ls_mR=float('nan'), f_mR=float('nan'),
                        mR=math.exp(tR), Lambda=math.exp(tL), g=g, blowup_at=math.exp(ps.t[-1]))
        yp = ps.y[:, -1]
        g1, g2, g3 = E.match_ps_to_sm(yp)
        lam = yp[6] - yp[7] ** 2 / yp[8]
        sm = R.solve_ivp(lambda t, y: E.sm_rhs(t, y, 2, False), (tR, math.log(I['MZ'])), [g1, g2, g3, yp[3], lam],
                         method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
        try:
            Mh, Mt = R.pole_sc(sm.sol, lo=60.0, hi=320.0)
        except ValueError:
            Mh = Mt = float('nan')
    return dict(n=n, Mh=Mh, Mt=Mt, lam_mR=lam, yt_mR=yp[3], lh_mR=yp[6], lhs_mR=yp[7], ls_mR=yp[8], f_mR=yp[5],
                mR=math.exp(tR), Lambda=math.exp(tL), g=g)


rec = dict(sources={str(k): {kk: (vv if not isinstance(vv, np.ndarray) else vv.tolist()) for kk, vv in v.items()}
                    for k, v in src_tab.items()})
for variant in ('LL', 'SC', 'HALF'):
    say('\n=== 2. sourced running, variant %s (gauge content F1+F2+F3) ===' % variant)
    cache = {}
    rows = []
    for n in np.linspace(0.0, 3.0, 13):
        r = evaluate(float(n), variant, cache)
        rows.append(r)
        say('  n = %.2f  lam_h(m_R) %+.4f  lam_hs %.4f  lam_s %.4f  lam(m_R) %+.4f  y_t(m_R) %.4f  f(m_R) %.4f  M_h %8.2f  M_t %8.2f%s'
            % (n, r['lh_mR'], r['lhs_mR'], r['ls_mR'], r['lam_mR'], r['yt_mR'], r['f_mR'], r['Mh'], r['Mt'],
               ('  [quartic runaway at %.2e GeV]' % r['blowup_at']) if 'blowup_at' in r else ''))
    fit = None
    for a, b in zip(rows[:-1], rows[1:]):
        if np.isfinite(a['Mh']) and np.isfinite(b['Mh']) and (a['Mh'] - I['Mh']) * (b['Mh'] - I['Mh']) < 0:
            ns = brentq(lambda nn: evaluate(nn, variant, cache)['Mh'] - I['Mh'], a['n'], b['n'], xtol=1e-6)
            fit = evaluate(ns, variant, cache)
            break
    if fit:
        say('  FIT %s: n* = %.4f  M_t = %.2f GeV  lam(m_R) = %+.4f  y_t(m_R) = %.4f' % (variant, fit['n'], fit['Mt'],
                                                                                     fit['lam_mR'], fit['yt_mR']))
    else:
        mh = [r['Mh'] for r in rows if np.isfinite(r['Mh'])]
        say('  NO n* in [0, 3] for %s: M_h ranges over [%.1f, %.1f] GeV (finite values)' % (variant, min(mh) if mh else
                                                                                          float('nan'), max(mh) if mh else float('nan')))
    rec[variant] = dict(rows=rows, fit=fit)
R.save('ref_05_span15.json', rec)
say('DONE')
