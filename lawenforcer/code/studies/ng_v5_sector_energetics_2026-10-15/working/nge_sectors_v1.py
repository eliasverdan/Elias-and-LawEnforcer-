"""nge_sectors.py -- the 16 sector energies (tree + one loop) at Test S-nu's carriers; the decision of PLAN.txt sec. 3.

Blocks
  K  per-weight one-loop coefficients on L(3,1) (massless, and as functions of the 4D mass)
  R  reference tables at rho = 1/8 (sigma = sigma_hi, 5, 20, 87.3), both orientations
  C  the carriers: 42 L1-consistent strict entries with sigma >= sigma_hi (decisive), and all 116 (recorded);
     every variant: orientation +-1, kappa_L in {0, 1, 2}, tip T1/T2, bidoublet off/on, X_L portal or fixed mass
  S  scan in sigma (1.05-200) at rho = 1/8, 1/4, 3/8
  V  verdict line
Writes nge_sectors_output.txt and nge_sectors_record.json beside this file.
"""
import io
import os
import sys
import json
import math
import time
import hashlib
import nge_common as N                  # inserts SR/scripts/_deps
import numpy as np                      # noqa: E402

OUT = io.StringIO()


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')


SIGMA_HI = 1.0 / (1.0 - 0.3) ** 2
SIGMA_LO = 1.0 / (1.0 + 0.3) ** 2
T_K = 0.632944031532
TSN = os.path.join(N.SR, 'results', 'tsn_run_run1.json')
TSN_SHA = 'see output'          # printed at run time
BII = ('B', 'I', 'I')


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------------------
# carriers
# ----------------------------------------------------------------------------------------------------------------------
def load_carriers():
    d = json.load(open(TSN))
    rows = []
    gpairs = []           # (ln mWR, gR) and (ln mu, g4) pairs for the fixed points' couplings
    dec = d['decisive']['decisive']
    for k, pk in dec['per_k'].items():
        for e in pk['entries']:
            for key in ('row', 'row_L1', 'row_tree', 'row_oneloop'):
                r = e.get(key)
                if r and r.get('mu'):
                    gpairs.append((math.log(r['mWR_eff']), r['gR_mWR'], math.log(r['mu']), r['g4']))
            if e['link']['consistent']:
                r = e['row']
                M = np.sort(np.abs(np.array(r['M'], float)))
                s2 = float(np.sum(M ** 2)); meff = math.sqrt(float(np.sum(M ** 4)) / s2)
                rows.append(dict(kind='cell', k=int(k), card=e['card'], history=e['history'], parities=e['parities'],
                                 M=M.tolist(), meff=meff, s2=s2, sigma=r['sigma'], mWR=r['mWR'], mu=r['mu'],
                                 gR=r['gR_mWR'], g4=r['g4'], flag=r['flag']))
    gp = np.array(gpairs)
    o1 = np.argsort(gp[:, 0]); o2 = np.argsort(gp[:, 2])
    for r in d['fixed_point']['decisive']['rows']:
        if r['status'] != 'converged' or not r.get('strict_star'):
            continue
        M = np.sort(np.abs(np.array(r['M_p'], float)))
        s2 = float(np.sum(M ** 2)); meff = math.sqrt(float(np.sum(M ** 4)) / s2)
        sig = r['sigma_star']
        mu = T_K * meff * math.sqrt(2.0 * sig)         # sigma = mu^2/(2 t_K^2 M_eff^2)
        mstar = r['M_star']
        gR = float(np.interp(math.log(min(mstar, 4.7274825997616e13)), gp[o1, 0], gp[o1, 1]))
        g4 = float(np.interp(math.log(mu), gp[o2, 2], gp[o2, 3]))
        rows.append(dict(kind='fixed point', k=r['k'], card=None, history=None, parities=r['parities'],
                         sources=r['sources'], M=M.tolist(), meff=meff, s2=s2, sigma=sig, mWR=mstar, mu=mu,
                         gR=gR, g4=g4, flag=r['flag_star']))
    for c in rows:
        c['rho'] = c['s2'] / (8.0 * c['meff'] ** 2)
    return d, rows


# ----------------------------------------------------------------------------------------------------------------------
# spectra: coupling-independent parts cached per (sector, point)
# ----------------------------------------------------------------------------------------------------------------------
_RAW = {}
NSAMPLE = 4


def raw_points(sector, nsample=NSAMPLE, seed=11):
    """(rank, [(X0, raw pieces)]) per sector: coordinate matchings plus nsample random points of the degenerate set."""
    if sector not in _RAW:
        r, pts = N.vacuum_points(sector, nsample=nsample, seed=seed)
        _RAW[sector] = (r, [(X0, N.sector_raw(sector, X0)) for X0 in pts])
    return _RAW[sector]


_SPEC = {}


def spectrum(sector, ipt, raw, gR, g4, rho):
    key = (sector, ipt, round(gR, 10), round(g4, 10), round(rho, 12))
    if key not in _SPEC:
        _SPEC[key] = N.assemble_modes(raw, gR, g4, rho)
    return _SPEC[key]


def sector_table(sig, rho, gR, g4, orient=+1, kappaL=1.0, tip='T1', bidoublet=False, xl='portal', detail=False):
    """E(s) for the 16 sectors (min over the sampled vacuum points of rank-two sectors), plus diagnostics."""
    res = {}
    for s in N.SECTORS:
        r, pts = raw_points(s)
        best = None
        vals = []
        for i, (X0, raw) in enumerate(pts):
            modes = spectrum(s, i, raw, gR, g4, rho)
            tot, tree, loop, parts = N.sector_energy(s, modes, r, sig, rho, gR, orient=orient, kappaL=kappaL, tip=tip,
                                                     bidoublet=bidoublet, xl_vev_scaling=xl, return_parts=True)
            vals.append(tot)
            if best is None or tot < best[0]:
                best = (tot, tree, loop, parts, i)
        res[s] = dict(E=best[0], tree=best[1], loop=best[2], parts=best[3], rank=r, spread=max(vals) - min(vals),
                      npts=len(pts))
    return res


_FLAT = {}


def flat_loop(s, sig, rho, gR, kappaL, tip, bidoublet, xl):
    """the same sector's one loop with every mass set to zero (characters kept): the reference for 'vev-dependent'.
    X_R free massless with the sector's characters (as at the tip, T1), X_L massless, whatever the rank."""
    key = (s, round(sig, 12), bidoublet)
    if key not in _FLAT:
        m = N.assemble_modes(N.sector_raw(s, np.zeros((4, 2), complex)), 1.0, 1.0, 1.0)
        tot, tree, loop, parts = N.sector_energy(s, m, 0, sig, rho, gR, orient=+1, kappaL=0.0, tip='T1',
                                                 bidoublet=bidoublet, xl_vev_scaling=xl, return_parts=True)
        _FLAT[key] = loop
    return _FLAT[key]


def analyse(tab, sig, rho, gR, kappaL, tip, bidoublet, xl, orient):
    Es = {s: tab[s]['E'] for s in N.SECTORS}
    order = sorted(N.SECTORS, key=lambda s: Es[s])
    best = order[0]
    others = min(Es[s] for s in N.SECTORS if s != BII)
    margin = Es[BII] - others                      # > 0: B-I-I is not the minimum
    rank_b = order.index(BII) + 1
    delta = Es[BII] - 0.25 * Es[('A', 'I', 'I')] - 0.75 * Es[('D', 'I', 'I')]
    V1 = rho / gR ** 2
    # vev-dependent one-loop sizes (|loop - flat loop|) over the sectors, relative to |V1|
    ctl = 0.0
    for s in N.SECTORS:
        if tab[s]['rank'] == 0:
            continue                               # no vev: the one loop is the flat functional (T1) or T2's content
        fl = flat_loop(s, sig, rho, gR, kappaL, tip, bidoublet, xl)
        vev = tab[s]['loop'] - fl
        ctl = max(ctl, abs(vev) / V1)
    # free tree depth (block T): E(s) = -D rank(s)^2 + L(s) with L the one loop (times the orientation). Any term that
    # is a sum over the singular values of H (a re-tuned c2, brane-family Coleman-Weinberg terms, a6-type terms) is
    # proportional to rank^2 at these vacua and only moves D. B-I-I wins for some D iff it is the lowest rank-one sector
    # in L, and max_{rank 0}(L(B) - L(s')) < min_{rank 2}(L(s) - L(B))/3.
    L = {s: orient * tab[s]['loop'] for s in N.SECTORS}
    rk = {s: tab[s]['rank'] for s in N.SECTORS}
    r1_ok = all(L[BII] < L[s] for s in N.SECTORS if rk[s] == 1 and s != BII)
    lo = max([L[BII] - L[s] for s in N.SECTORS if rk[s] == 0] + [-float('inf')])
    hi = min([(L[s] - L[BII]) / 3.0 for s in N.SECTORS if rk[s] == 2] + [float('inf')])
    dwin = r1_ok and lo < hi
    r1_best = N.sname(min((s for s in N.SECTORS if rk[s] == 1), key=lambda s: L[s]))
    return dict(best=N.sname(best), margin=margin / V1, rank_b=rank_b, delta=delta / V1, ctl=ctl,
                order=[N.sname(s) for s in order[:4]], EB=Es[BII] / V1,
                second=N.sname(min((s for s in N.SECTORS if s != BII), key=lambda s: Es[s])),
                dwin=bool(dwin), dlo=lo / V1, dhi=hi / V1, r1_ok=bool(r1_ok), r1_best=r1_best)


def main():
    t0 = time.time()
    say('nge_sectors.py  (NG-V5-dagger scoping, 15 Oct 2026)')
    say('python', sys.version.split()[0], '| numpy', np.__version__, '| scipy', N.scipy.__version__)
    say('nge_common.py sha256', sha256(os.path.join(N.HERE, 'nge_common.py')))
    say('this script   sha256', sha256(os.path.abspath(__file__)))
    say('Test S-nu record', os.path.relpath(TSN, N.SR), 'sha256', sha256(TSN))
    say('')

    # ------------------------------------------------------------------------------------------------ K
    say('=' * 110)
    say('K. Per-weight one-loop coefficients on L(3,1) (units R^-4; E = -zeta\'(-2)/(64 pi^2) per real tower)')
    say('=' * 110)
    rec = {}
    E = N.Ecached
    dS = E('S', 1, 0.0) - E('S', 0, 0.0)
    dV = (2 * E('S', 1, 0.0) + E('AY', 1, 0.0)) - (2 * E('S', 0, 0.0) + E('AY', 0, 0.0))
    dAY = E('AY', 1, 0.0) - E('AY', 0, 0.0)
    say('  massless, twisted minus untwisted:')
    say('    scalar, per real component          Delta_S = %+.8f' % dS)
    say('    gauge field, per Lie-algebra component (A_mu - ghosts = 2 scalar towers, + exact + co-exact A_y)'
        '  Delta_V = %+.8f' % dV)
    say('      of which A_y alone                Delta_Ay = %+.8f' % dAY)
    say('    ratio Delta_V/Delta_S = %.6f' % (dV / dS))
    say('    absolute values: E_S(untw) %.8f  E_S(tw) %.8f  E_Ay(untw) %.8f  E_Ay(tw) %.8f'
        % (E('S', 0, 0.0), E('S', 1, 0.0), E('AY', 0, 0.0), E('AY', 1, 0.0)))
    say('  in units of the twisted gap (lambda_1 = 3/R^2): Delta_S = %.6f lambda_1^2, Delta_V = %.6f lambda_1^2'
        % (dS / 9.0, dV / 9.0))
    say('  per complex field component (2 real): 2 Delta_S = %.6f' % (2 * dS))
    say('  record comparison: script 232 lens kernels (e_s = 1/18 spinor, e_v = -4/9 transverse vector) belong to the')
    say('  conformal R x S^3/Z3 Casimir sum (1/2) sum omega, a different functional; they are not used here.')
    say('')
    say('  mass dependence (a = m^2 R^2): twisted - untwisted, and the untwisted mass slope')
    say('  %8s %14s %14s %14s %14s %14s' % ('a', 'E_S(0,a)', 'E_S(w,a)', 'dS(a)', 'E_V(0,a)', 'dV(a)'))
    krows = []
    for a in (0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
        s0, s1 = E('S', 0, a), E('S', 1, a)
        v0 = 2 * E('S', 0, a) + E('AY', 0, a)
        v1 = 2 * E('S', 1, a) + E('AY', 1, a)
        krows.append((a, s0, s1, v0, v1))
        say('  %8.3f %+14.8f %+14.8f %+14.8f %+14.8f %+14.8f' % (a, s0, s1, s1 - s0, v0, v1 - v0))
    for a in (-0.5, -1.0, -2.0, -2.9):
        s1 = E('S', 1, a)
        say('  twisted scalar below zero mass (shape tower, lowest level 3 + a): a = %5.2f  E_S(w,a) = %+.8f' % (a, s1))
    rec['K'] = dict(Delta_S=dS, Delta_V=dV, Delta_Ay=dAY, rows=krows)
    say('')

    # ------------------------------------------------------------------------------------------------ R
    say('=' * 110)
    say('R. Reference tables: rho = 1/8, g_R = 0.5435, g4 = 0.5650, kappa_L = 1, tip T1, no bidoublet (units |V1|)')
    say('=' * 110)
    gR0, g40, rho0 = 0.5435, 0.5650, 0.125
    V10 = rho0 / gR0 ** 2
    rec['R'] = {}
    for sig in (SIGMA_HI, 5.0, 20.0, 87.34):
        for orient in (+1, -1):
            tab = sector_table(sig, rho0, gR0, g40, orient=orient, kappaL=1.0)
            an = analyse(tab, sig, rho0, gR0, 1.0, 'T1', False, 'portal', orient)
            say('  sigma = %7.3f  orientation %+d : minimum %s ; B-I-I rank %d ; margin %+.4f ; delta %+.4f ; '
                'vev-dependent one loop max %.3f |V1|' % (sig, orient, an['best'], an['rank_b'], an['margin'],
                                                         an['delta'], an['ctl']))
            say('    free tree depth: lowest rank-one sector in the one loop %s ; window %s (lo %+.4f, hi %+.4f |V1|)'
                % (an['r1_best'], an['dwin'], an['dlo'], an['dhi']))
            say('    %-7s %4s %12s %12s %12s %10s %10s %10s %10s %8s' % ('sector', 'rank', 'E', 'tree', 'loop',
                                                                      'gauge', 'gold', 'X_R', 'X_L', 'spread'))
            for s in sorted(N.SECTORS, key=lambda s: tab[s]['E']):
                t = tab[s]
                p = t['parts']
                say('    %-7s %4d %+12.5f %+12.5f %+12.5f %+10.4f %+10.4f %+10.4f %+10.4f %8.1e'
                    % (N.sname(s), t['rank'], t['E'] / V10, t['tree'] / V10, t['loop'] / V10, p['gauge'] / V10,
                       p['gold'] / V10, p['xr'] / V10, p['xl'] / V10, t['spread'] / V10))
            rec['R']['%g|%+d' % (sig, orient)] = an
    say('')

    # ------------------------------------------------------------------------------------------------ C
    say('=' * 110)
    say('C. The carriers (Test S-nu run 1): every variant')
    say('=' * 110)
    d, carriers = load_carriers()
    dec = [c for c in carriers if c['sigma'] >= SIGMA_HI]
    say('  L1-consistent strict entries loaded: %d (cells %d, fixed points %d); with sigma >= sigma_hi: %d '
        '(cells %d, fixed points %d)' % (len(carriers), sum(c['kind'] == 'cell' for c in carriers),
                                         sum(c['kind'] == 'fixed point' for c in carriers), len(dec),
                                         sum(c['kind'] == 'cell' for c in dec),
                                         sum(c['kind'] == 'fixed point' for c in dec)))
    sig_all = sorted(c['sigma'] for c in dec)
    say('  decisive carriers: sigma %.3f - %.3f ; rho %.4f - %.4f ; g_R %.4f - %.4f ; g4 %.4f - %.4f'
        % (sig_all[0], sig_all[-1], min(c['rho'] for c in dec), max(c['rho'] for c in dec),
           min(c['gR'] for c in dec), max(c['gR'] for c in dec), min(c['g4'] for c in dec), max(c['g4'] for c in dec)))
    variants = []
    for orient in (+1, -1):
        for kL in (0.0, 1.0, 2.0):
            for tip in ('T1', 'T2'):
                for bid in (False, True):
                    for xl in ('portal', 'fixed'):
                        variants.append((orient, kL, tip, bid, xl))
    primary = [(o, k, 'T1', False, 'portal') for o in (+1, -1) for k in (0.0, 1.0, 2.0)]
    results = []
    unstable = []
    for ic, c in enumerate(carriers):
        if c['sigma'] <= 1.0:
            # the twisted shape tower 3/R^2 - 2 M_eff^2 is tachyonic: D5 is not a vacuum of any B sector
            unstable.append(ic)
            continue
        crow = dict(idx=ic, kind=c['kind'], k=c['k'], sigma=c['sigma'], rho=c['rho'], gR=c['gR'], g4=c['g4'],
                    meff=c['meff'], mWR=c['mWR'], M=c['M'], decisive=c['sigma'] >= SIGMA_HI, var={})
        for v in variants:
            orient, kL, tip, bid, xl = v
            tab = sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=orient, kappaL=kL, tip=tip,
                               bidoublet=bid, xl=xl)
            an = analyse(tab, c['sigma'], c['rho'], c['gR'], kL, tip, bid, xl, orient)
            crow['var']['%+d|%g|%s|%s|%s' % v] = an
        results.append(crow)
        if ic % 10 == 0:
            say('    ... carrier %d/%d done (%.0f s)' % (ic + 1, len(carriers), time.time() - t0))
    say('  entries with sigma <= 1 (D5 not a vacuum of any B sector; skipped): %d ; computed: %d (decisive %d)'
        % (len(unstable), len(results), sum(r['decisive'] for r in results)))
    say('')

    def summarise(rows, vlist, label):
        wins = []
        minmargin = (None, float('inf'))
        winners = {}
        dw = 0
        r1b = {}
        for r in rows:
            for v in vlist:
                key = '%+d|%g|%s|%s|%s' % v
                an = r['var'][key]
                winners[an['best']] = winners.get(an['best'], 0) + 1
                dw += an['dwin']
                r1b[an['r1_best']] = r1b.get(an['r1_best'], 0) + 1
                if an['best'] == 'B-I-I':
                    wins.append((r['idx'], key, an))
                if an['margin'] < minmargin[1]:
                    minmargin = ((r['idx'], key, an), an['margin'])
        say('  %s: %d carrier x variant cases ; B-I-I global minimum in %d ; minimum sectors %s'
            % (label, len(rows) * len(vlist), len(wins), dict(sorted(winners.items(), key=lambda kv: -kv[1]))))
        say('    free tree depth (any D): a B-I-I window exists in %d cases ; lowest rank-one sector in the one loop %s'
            % (dw, dict(sorted(r1b.items(), key=lambda kv: -kv[1]))))
        (idx, key, an), m = minmargin
        r = rows[[x['idx'] for x in rows].index(idx)] if rows else None
        say('    smallest margin E(B-I-I) - min_other: %+.4f |V1| (carrier %d, %s, sigma %.3f, rho %.4f; variant %s; '
            'lowest %s; B-I-I rank %d; ctl %.3f)' % (m, idx, r['kind'], r['sigma'], r['rho'], key, an['second'],
                                                   an['rank_b'], an['ctl']))
        return wins, m

    say('  Summary (decisive = sigma >= sigma_hi; margin in units of |V1| = rho/g_R^2 M_eff^4):')
    w_prim, m_prim = summarise([r for r in results if r['decisive']], primary,
                               'PRIMARY (T1, no bidoublet, X_L portal; kappa_L 0, 1, 2; both orientations)')
    for orient in (+1, -1):
        summarise([r for r in results if r['decisive']], [v for v in primary if v[0] == orient],
                  '  primary, orientation %+d' % orient)
    w_all, m_all = summarise([r for r in results if r['decisive']], variants, 'ALL VARIANTS (decisive carriers)')
    w_116, m_116 = summarise(results, variants, 'ALL VARIANTS, every L1-consistent entry with sigma > 1 (recorded)')
    say('')
    say('  per carrier, primary content, kappa_L = 1: margin E(B-I-I) - min_other (|V1|); lowest sector; B-I-I rank;')
    say('  delta = E(B) - E(A)/4 - 3E(D)/4; ctl = max vev-dependent one loop / |V1|; free-depth window [lo, hi] (|V1|)')
    say('  %3s %-12s %2s %8s %7s | %-52s | %-52s' % ('#', 'kind', 'k', 'sigma', 'rho', 'orientation +1',
                                                   'orientation -1'))
    for r in results:
        if not r['decisive']:
            continue
        a = r['var']['+1|1|T1|False|portal']
        b = r['var']['-1|1|T1|False|portal']

        def fmt(x):
            w = ('[%+.2f,%+.2f]' % (x['dlo'], x['dhi'])) if x['r1_ok'] else ('r1:%s' % x['r1_best'])
            return '%+9.2f %-7s r%-2d d%+7.3f c%6.2f %s' % (x['margin'], x['best'], x['rank_b'], x['delta'], x['ctl'], w)
        say('  %3d %-12s %2d %8.3f %7.4f | %s | %s' % (r['idx'], r['kind'], r['k'], r['sigma'], r['rho'], fmt(a), fmt(b)))
    say('')

    # ------------------------------------------------------------------------------------------------ S
    say('=' * 110)
    say('S. Scan in sigma (rho = 1/8, 1/4, 3/8; g_R 0.5435, g4 0.5650): minimum sector, B-I-I margin (|V1|)')
    say('=' * 110)
    sigs = [1.02, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0408, 2.5, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0, 64.0,
            87.34, 120.0, 160.0, 200.0]
    scan = []
    for rho in (0.125, 0.25, 0.375):
        for orient in (+1, -1):
            for kL in (0.0, 1.0, 2.0):
                line = []
                for sig in sigs:
                    tab = sector_table(sig, rho, gR0, g40, orient=orient, kappaL=kL)
                    an = analyse(tab, sig, rho, gR0, kL, 'T1', False, 'portal', orient)
                    line.append((sig, an['best'], an['margin'], an['ctl'], an['delta'], an['dwin']))
                    scan.append(dict(rho=rho, orient=orient, kL=kL, sigma=sig, **an))
                say('  rho %.3f or %+d kL %g:' % (rho, orient, kL))
                say('     ' + ' '.join('%g:%s(%+.2f%s)' % (x[0], x[1], x[2], '*' if x[5] else '') for x in line[:12]))
                say('     ' + ' '.join('%g:%s(%+.2f%s)' % (x[0], x[1], x[2], '*' if x[5] else '') for x in line[12:]))
    nwin_scan = sum(1 for x in scan if x['best'] == 'B-I-I')
    ndw_scan = sum(1 for x in scan if x['dwin'])
    say('  scan cases with B-I-I the minimum: %d of %d ; with a free-depth window (* above): %d'
        % (nwin_scan, len(scan), ndw_scan))
    say('')

    # ------------------------------------------------------------------------------------------------ V
    say('=' * 110)
    say('V. Verdict (PLAN.txt sec. 3)')
    say('=' * 110)
    win_ok = [w for w in w_prim if w[2]['ctl'] < 1.0]
    if win_ok:
        verdict = 'WINDOW'
    else:
        verdict = 'NO WINDOW'
    say('  primary content: B-I-I global minimum in %d carrier x variant cases (%d in control) ; smallest margin %+.4f |V1|'
        % (len(w_prim), len(win_ok), m_prim))
    say('  all variants (decisive carriers): %d cases ; smallest margin %+.4f |V1|' % (len(w_all), m_all))
    say('  every entry with sigma > 1, all variants (recorded): %d cases ; smallest margin %+.4f |V1|' % (len(w_116), m_116))
    say('  sigma scan (recorded): %d cases ; free-depth windows %d' % (nwin_scan, ndw_scan))
    ndw_dec = sum(r['var'][k]['dwin'] for r in results if r['decisive'] for k in r['var'])
    ndw_all = sum(r['var'][k]['dwin'] for r in results for k in r['var'])
    say('  free tree depth (any D, robustness): windows at the decisive carriers %d ; at every entry with sigma > 1 %d'
        % (ndw_dec, ndw_all))
    say('NG-V5-dagger SCOPING VERDICT: %s' % verdict)
    say('elapsed %.0f s' % (time.time() - t0))
    rec.update(dict(carriers=results, scan=scan, verdict=verdict, wins_primary=len(w_prim), wins_all=len(w_all),
                    margin_primary=m_prim, margin_all=m_all, tsn_sha256=sha256(TSN)))
    with open(os.path.join(N.HERE, 'nge_sectors_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())
    with open(os.path.join(N.HERE, 'nge_sectors_record.json'), 'w', newline='\n', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))


if __name__ == '__main__':
    main()
