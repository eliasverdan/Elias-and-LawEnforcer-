"""nge_sectors.py (v2, post-referee) -- the 16 sector energies (tree + one loop) at the carriers; PLAN.txt sec. 3.

v1 (nge_sectors_v1.py, outputs nge_sectors_output_v1.txt and nge_sectors_record_v1.json) ran before the referee.
v2 applies the referee's findings (working/referee.txt), each checked before it was applied (NOTE.md sec. 5):
  F2  Test S-nu-T's carriers (results/tst_run_run1.json, z_tail = 2 decisive, z_tail = 1 recorded) added;
  F3  the pairwise dominances recorded: E(B-I-I) - E(B-w-I) and the orientation-signed loop(B-I-I) - loop(A-I-I);
  F4  kappa_L in {4, 8, 16} recorded; kappa_L = 0 kept as a limit (TS declares kappa_L > 0);
  F5  the free-depth criterion requires a positive depth D;
  F6  the bidoublet (1,2,2) is co-primary (off and on); a massive stand-in (phi_k in {0.5, 1, 4}) recorded;
  F7  B-I-I's rank and the number of sectors below it reported over the variants;
  F8  the defect delta over all T1 variants and the cases with B-I-I below both A-I-I and D-I-I reported;
  F11 the fixed points' couplings interpolated from primary-chain rows only (row, row_L1).
The decision rule (PLAN sec. 3) is unchanged: content T1, kappa_L in {0, 1, 2}, both orientations; the bidoublet is
now part of the primary set (F6).

Blocks: K per-weight coefficients; R reference tables; C carriers; S sigma scan; V verdict.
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
CORNER = 4.7274825997616e13              # Test S's MS-bar corner (records' 'corners'/'primary')
TSN = os.path.join(N.SR, 'results', 'tsn_run_run1.json')
TST = os.path.join(N.SR, 'results', 'tst_run_run1.json')
BII = ('B', 'I', 'I')
BWI = ('B', 'w', 'I')
AII = ('A', 'I', 'I')
DII = ('D', 'I', 'I')


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------------------------------
# carriers
# ----------------------------------------------------------------------------------------------------------------------
def _blocks(d, source):
    if source == 'tsn':
        return d['decisive']['decisive']['per_k'], d['fixed_point']['decisive']['rows']
    z = {'tst_z2': 'z2', 'tst_z1': 'z1'}[source]
    s = d['decisive'][z]['sets']['decisive']
    return s['per_k'], s['fixed_point']['rows']


def load_carriers(source):
    d = json.load(open(TSN if source == 'tsn' else TST))
    per_k, fprows = _blocks(d, source)
    rows = []
    gp = []                       # primary-chain rows only (F11): (ln mWR_eff, gR, ln mu, g4)
    for k, pk in per_k.items():
        for e in pk['entries']:
            for key in ('row', 'row_L1'):
                r = e.get(key)
                if r and r.get('mu'):
                    gp.append((math.log(r['mWR_eff']), r['gR_mWR'], math.log(r['mu']), r['g4']))
            if e['link']['consistent']:
                r = e['row']
                M = np.sort(np.abs(np.array(r['M'], float)))
                s2 = float(np.sum(M ** 2)); meff = math.sqrt(float(np.sum(M ** 4)) / s2)
                rows.append(dict(source=source, kind='cell', k=int(k), M=M.tolist(), meff=meff, s2=s2,
                                 sigma=r['sigma'], mWR=r['mWR'], mu=r['mu'], gR=r['gR_mWR'], g4=r['g4']))
    gp = np.array(gp)
    o1 = np.argsort(gp[:, 0]); o2 = np.argsort(gp[:, 2])
    for r in fprows:
        if r['status'] != 'converged' or not r.get('strict_star'):
            continue
        M = np.sort(np.abs(np.array(r['M_p'], float)))
        s2 = float(np.sum(M ** 2)); meff = math.sqrt(float(np.sum(M ** 4)) / s2)
        sig = r['sigma_star']
        mu = T_K * meff * math.sqrt(2.0 * sig)
        mstar = r['M_star']
        gR = float(np.interp(math.log(min(mstar, CORNER)), gp[o1, 0], gp[o1, 1]))
        g4 = float(np.interp(math.log(mu), gp[o2, 2], gp[o2, 3]))
        rows.append(dict(source=source, kind='fixed point', k=r['k'], M=M.tolist(), meff=meff, s2=s2, sigma=sig,
                         mWR=mstar, mu=mu, gR=gR, g4=g4))
    for c in rows:
        c['rho'] = c['s2'] / (8.0 * c['meff'] ** 2)
    return rows


# ----------------------------------------------------------------------------------------------------------------------
# spectra (coupling-independent parts cached per sector and point)
# ----------------------------------------------------------------------------------------------------------------------
_RAW = {}
NSAMPLE = 4


def raw_points(sector, nsample=NSAMPLE, seed=11):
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


def sector_table(sig, rho, gR, g4, orient=+1, kappaL=1.0, tip='T1', bidoublet=False, xl='portal', phik=0.0):
    res = {}
    for s in N.SECTORS:
        r, pts = raw_points(s)
        best = None
        vals = []
        for i, (X0, raw) in enumerate(pts):
            modes = spectrum(s, i, raw, gR, g4, rho)
            tot, tree, loop, parts = N.sector_energy(s, modes, r, sig, rho, gR, orient=orient, kappaL=kappaL, tip=tip,
                                                     bidoublet=bidoublet, xl_vev_scaling=xl, return_parts=True,
                                                     phi_k=phik)
            vals.append(tot)
            if best is None or tot < best[0]:
                best = (tot, tree, loop, parts, i)
        res[s] = dict(E=best[0], tree=best[1], loop=best[2], parts=best[3], rank=r, spread=max(vals) - min(vals))
    return res


_FLAT = {}


def flat_loop(s, sig, rho, gR, bidoublet):
    key = (s, round(sig, 12), bidoublet)
    if key not in _FLAT:
        m = N.assemble_modes(N.sector_raw(s, np.zeros((4, 2), complex)), 1.0, 1.0, 1.0)
        _FLAT[key] = N.sector_energy(s, m, 0, sig, rho, gR, orient=+1, kappaL=0.0, tip='T1', bidoublet=bidoublet,
                                     return_parts=True)[2]
    return _FLAT[key]


def analyse(tab, sig, rho, gR, bidoublet, orient):
    V1 = rho / gR ** 2
    Es = {s: tab[s]['E'] for s in N.SECTORS}
    order = sorted(N.SECTORS, key=lambda s: Es[s])
    best = order[0]
    margin = Es[BII] - min(Es[s] for s in N.SECTORS if s != BII)
    delta = Es[BII] - 0.25 * Es[AII] - 0.75 * Es[DII]
    ctl = 0.0
    for s in N.SECTORS:
        if tab[s]['rank'] == 0:
            continue
        ctl = max(ctl, abs(tab[s]['loop'] - flat_loop(s, sig, rho, gR, bidoublet)) / V1)
    # free tree depth (F5: D > 0): E(s) = -D r^2 + L(s)
    L = {s: orient * tab[s]['loop'] for s in N.SECTORS}
    rk = {s: tab[s]['rank'] for s in N.SECTORS}
    r1_ok = all(L[BII] < L[s] for s in N.SECTORS if rk[s] == 1 and s != BII)
    lo = max([L[BII] - L[s] for s in N.SECTORS if rk[s] == 0] + [-float('inf')])
    hi = min([(L[s] - L[BII]) / 3.0 for s in N.SECTORS if rk[s] == 2] + [float('inf')])
    dwin = r1_ok and hi > max(lo, 0.0)
    dwin_any = r1_ok and hi > lo                     # v1's criterion (any sign of D), recorded
    return dict(best=N.sname(best), margin=margin / V1, rank_b=order.index(BII) + 1, nbelow=order.index(BII),
                delta=delta / V1, ctl=ctl, dwin=bool(dwin), dwin_any=bool(dwin_any), dlo=lo / V1, dhi=hi / V1,
                r1_ok=bool(r1_ok), r1_best=N.sname(min((s for s in N.SECTORS if rk[s] == 1), key=lambda s: L[s])),
                below_AD=bool(Es[BII] < Es[AII] and Es[BII] < Es[DII]),
                dBw=(Es[BII] - Es[BWI]) / V1, dLA=(L[BII] - L[AII]) / V1,
                EA=Es[AII] / V1, EB=Es[BII] / V1, ED=Es[DII] / V1)


# variants: (orientation, kappa_L, tip, bidoublet, X_L rule, phi_k)
BASE = [(o, k, t, b, x, 0.0) for o in (+1, -1) for k in (0.0, 1.0, 2.0, 4.0, 8.0, 16.0) for t in ('T1', 'T2')
        for b in (False, True) for x in ('portal', 'fixed')]
PHI = [(o, k, 'T1', True, 'portal', p) for o in (+1, -1) for k in (0.0, 1.0, 2.0) for p in (0.5, 1.0, 4.0)]
VARIANTS = BASE + PHI


def vkey(v):
    return '%+d|%g|%s|%s|%s|%g' % v


def is_primary(v):            # PLAN sec. 3 with F6: T1, X_L portal, kappa_L in {0, 1, 2}, bidoublet off or massless on
    return v[2] == 'T1' and v[4] == 'portal' and v[1] <= 2.0 and v[5] == 0.0


def is_kl2(v):                # every variant with kappa_L <= 2 except the massive-bidoublet stand-in (v1's 48)
    return v[1] <= 2.0 and v[5] == 0.0


def is_heavy(v):
    return v[1] > 2.0


def is_phi(v):
    return v[5] > 0.0


def main():
    t0 = time.time()
    say('nge_sectors.py v2 (post-referee)  (NG-V5-dagger scoping, 15 Oct 2026)')
    say('python', sys.version.split()[0], '| numpy', np.__version__, '| scipy', N.scipy.__version__)
    say('nge_common.py sha256', sha256(os.path.join(N.HERE, 'nge_common.py')))
    say('this script   sha256', sha256(os.path.abspath(__file__)))
    say('Test S-nu record   results/tsn_run_run1.json sha256', sha256(TSN))
    say('Test S-nu-T record results/tst_run_run1.json sha256', sha256(TST))
    say('')
    rec = {}

    # ------------------------------------------------------------------------------------------------ K
    say('=' * 110)
    say('K. Per-weight one-loop coefficients on L(3,1) (units R^-4; E = -zeta\'(-2)/(64 pi^2) per real tower)')
    say('=' * 110)
    E = N.Ecached
    dS = E('S', 1, 0.0) - E('S', 0, 0.0)
    dV = (2 * E('S', 1, 0.0) + E('AY', 1, 0.0)) - (2 * E('S', 0, 0.0) + E('AY', 0, 0.0))
    dAY = E('AY', 1, 0.0) - E('AY', 0, 0.0)
    say('  Delta_S = %+.8f (scalar, per real component) ; Delta_V = %+.8f (gauge, per Lie-algebra component) ; '
        'Delta_Ay = %+.8f ; Delta_V/Delta_S = %.6f' % (dS, dV, dAY, dV / dS))
    say('  absolute: E_S(untw) %.8f E_S(tw) %.8f E_Ay(untw) %.8f E_Ay(tw) %.8f' % (E('S', 0, 0.0), E('S', 1, 0.0),
                                                                              E('AY', 0, 0.0), E('AY', 1, 0.0)))
    krows = []
    say('  %8s %14s %14s %14s %14s' % ('a', 'E_S(0,a)', 'E_S(w,a)', 'dS(a)', 'dV(a)'))
    for a in (0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
        s0, s1 = E('S', 0, a), E('S', 1, a)
        v0 = 2 * E('S', 0, a) + E('AY', 0, a)
        v1 = 2 * E('S', 1, a) + E('AY', 1, a)
        krows.append((a, s0, s1, v0, v1))
        say('  %8.3f %+14.8f %+14.8f %+14.8f %+14.8f' % (a, s0, s1, s1 - s0, v1 - v0))
    for a in (-0.5, -1.0, -2.0, -2.9):
        say('  twisted shape tower a = %5.2f: E_S(w,a) = %+.8f' % (a, E('S', 1, a)))
    rec['K'] = dict(Delta_S=dS, Delta_V=dV, Delta_Ay=dAY, rows=krows)
    say('')

    # ------------------------------------------------------------------------------------------------ R
    say('=' * 110)
    say('R. Reference: rho = 1/8, g_R 0.5435, g4 0.5650, kappa_L 1, T1, portal; bidoublet off / on (units |V1|)')
    say('=' * 110)
    gR0, g40, rho0 = 0.5435, 0.5650, 0.125
    V10 = rho0 / gR0 ** 2
    rec['R'] = {}
    for sig in (SIGMA_HI, 5.0, 20.0, 87.34):
        for bid in (False, True):
            for orient in (+1, -1):
                tab = sector_table(sig, rho0, gR0, g40, orient=orient, kappaL=1.0, bidoublet=bid)
                an = analyse(tab, sig, rho0, gR0, bid, orient)
                say('  sigma %7.3f bidoublet %-5s orientation %+d: minimum %s ; B-I-I rank %d ; margin %+.4f ; '
                    'delta %+.4f ; ctl %.3f ; E(B-I-I)-E(B-w-I) %+.4f ; loop(B)-loop(A) %+.4f'
                    % (sig, bid, orient, an['best'], an['rank_b'], an['margin'], an['delta'], an['ctl'], an['dBw'],
                       an['dLA']))
                if not bid:
                    order = sorted(N.SECTORS, key=lambda s: tab[s]['E'])
                    say('      ' + ' '.join('%s %+.3f' % (N.sname(s), tab[s]['E'] / V10) for s in order))
                rec['R']['%g|%s|%+d' % (sig, bid, orient)] = an
    say('')

    # ------------------------------------------------------------------------------------------------ C
    say('=' * 110)
    say('C. The carriers: Test S-nu run 1 (decisive: sigma >= sigma_hi) and Test S-nu-T run 1 (z_tail 2 decisive, '
        'z_tail 1 recorded)')
    say('=' * 110)
    sets = {}
    for src in ('tsn', 'tst_z2', 'tst_z1'):
        cs = load_carriers(src)
        sets[src] = cs
        dec = [c for c in cs if c['sigma'] >= SIGMA_HI]
        say('  %-7s L1-consistent strict entries %3d (cells %d, fixed points %d) ; sigma >= sigma_hi %d (cells %d, fp %d) ;'
            ' sigma %.3f-%.3f ; rho %.4f-%.4f ; g_R %.4f-%.4f ; g4 %.4f-%.4f'
            % (src, len(cs), sum(c['kind'] == 'cell' for c in cs), sum(c['kind'] == 'fixed point' for c in cs),
               len(dec), sum(c['kind'] == 'cell' for c in dec), sum(c['kind'] == 'fixed point' for c in dec),
               min(c['sigma'] for c in dec), max(c['sigma'] for c in dec), min(c['rho'] for c in dec),
               max(c['rho'] for c in dec), min(c['gR'] for c in dec), max(c['gR'] for c in dec),
               min(c['g4'] for c in dec), max(c['g4'] for c in dec)))
    results = []
    nskip = 0
    for src, cs in sets.items():
        for c in cs:
            if c['sigma'] <= 1.0:
                nskip += 1
                continue
            row = dict(source=src, kind=c['kind'], k=c['k'], sigma=c['sigma'], rho=c['rho'], gR=c['gR'], g4=c['g4'],
                       meff=c['meff'], mWR=c['mWR'], M=c['M'], decisive=c['sigma'] >= SIGMA_HI, var={})
            for v in VARIANTS:
                o, kL, tip, bid, xl, pk = v
                tab = sector_table(c['sigma'], c['rho'], c['gR'], c['g4'], orient=o, kappaL=kL, tip=tip, bidoublet=bid,
                                   xl=xl, phik=pk)
                row['var'][vkey(v)] = analyse(tab, c['sigma'], c['rho'], c['gR'], bid, o)
            results.append(row)
        say('    ... %s done (%.0f s)' % (src, time.time() - t0))
    say('  entries with sigma <= 1 skipped (D5 a vacuum of no B sector): %d ; computed %d' % (nskip, len(results)))
    say('')

    def summarise(rows, filt, label, extra=True):
        cases = [(r, v, r['var'][vkey(v)]) for r in rows for v in VARIANTS if filt(v)]
        if not cases:
            say('  %s: no cases' % label)
            return dict(n=0)
        wins = [x for x in cases if x[2]['best'] == 'B-I-I']
        winners = {}
        for _, _, an in cases:
            winners[an['best']] = winners.get(an['best'], 0) + 1
        mm = min(cases, key=lambda x: x[2]['margin'])
        dw = sum(an['dwin'] for _, _, an in cases)
        dwa = sum(an['dwin_any'] for _, _, an in cases)
        say('  %s: %d cases ; B-I-I the global minimum in %d ; minima %s'
            % (label, len(cases), len(wins), dict(sorted(winners.items(), key=lambda kv: -kv[1]))))
        say('    smallest margin %+.4f |V1| (%s %s sigma %.3f rho %.4f ; %s ; lowest %s)'
            % (mm[2]['margin'], mm[0]['source'], mm[0]['kind'], mm[0]['sigma'], mm[0]['rho'], vkey(mm[1]), mm[2]['best']))
        say('    free tree depth: windows with D > 0: %d ; with any sign of D (v1 criterion): %d' % (dw, dwa))
        if extra:
            for o in (+1, -1):
                sub = [x for x in cases if x[1][0] == o]
                if not sub:
                    continue
                rk = [an['rank_b'] for _, _, an in sub]
                nb = [an['nbelow'] for _, _, an in sub]
                t1 = [an['delta'] for _, v, an in sub if v[2] == 'T1']
                bAD = sum(an['below_AD'] for _, _, an in sub)
                say('    orientation %+d: B-I-I rank %d-%d (sectors below it %d-%d) ; delta over T1 cases [%+.3f, %+.3f] ;'
                    ' B-I-I below both A-I-I and D-I-I in %d ; min E(B-I-I)-E(B-w-I) %+.4f ; min loop(B)-loop(A) %+.4f'
                    % (o, min(rk), max(rk), min(nb), max(nb), (min(t1) if t1 else float('nan')),
                       (max(t1) if t1 else float('nan')), bAD, min(an['dBw'] for _, _, an in sub),
                       min(an['dLA'] for _, _, an in sub)))
        return dict(n=len(cases), wins=len(wins), margin=mm[2]['margin'], winners=winners, dwin=dw)

    say('  Summaries (margin = E(B-I-I) - min over the other 15 sectors, units |V1|; positive: B-I-I not the minimum)')
    dec_tsn = [r for r in results if r['source'] == 'tsn' and r['decisive']]
    S = {}
    S['primary'] = summarise(dec_tsn, is_primary, 'PRIMARY, Test S-nu carriers (T1, portal, kappa_L 0/1/2, bidoublet off/on)')
    S['kl2'] = summarise(dec_tsn, is_kl2, 'ALL kappa_L <= 2 VARIANTS, Test S-nu carriers (v1\'s 48 variants)')
    S['heavy'] = summarise(dec_tsn, is_heavy, 'HEAVY X_L (kappa_L 4, 8, 16; recorded), Test S-nu carriers')
    S['phi'] = summarise(dec_tsn, is_phi, 'MASSIVE BIDOUBLET stand-in (phi_k 0.5, 1, 4; recorded), Test S-nu carriers')
    for src in ('tst_z2', 'tst_z1'):
        rows = [r for r in results if r['source'] == src and r['decisive']]
        S[src + '_primary'] = summarise(rows, is_primary, 'PRIMARY, Test S-nu-T %s carriers' % src[-2:])
        S[src + '_all'] = summarise(rows, lambda v: True, 'ALL VARIANTS, Test S-nu-T %s carriers' % src[-2:], extra=False)
    S['all_tsn'] = summarise(dec_tsn, lambda v: True, 'ALL VARIANTS (incl. heavy X_L, massive bidoublet), Test S-nu carriers')
    S['rec_116'] = summarise([r for r in results if r['source'] == 'tsn'], lambda v: True,
                             'ALL VARIANTS, every Test S-nu entry with sigma > 1 (recorded)', extra=False)
    say('')
    say('  per carrier (Test S-nu, kappa_L 1, T1, portal, bidoublet off): margin, minimum, rank, delta, ctl | flipped')
    for r in dec_tsn:
        a = r['var'][vkey((+1, 1.0, 'T1', False, 'portal', 0.0))]
        b = r['var'][vkey((-1, 1.0, 'T1', False, 'portal', 0.0))]
        say('  %-12s %2d %8.3f %7.4f | %+9.2f %-7s r%-2d d%+7.3f c%6.2f | %+9.2f %-7s r%-2d d%+7.3f'
            % (r['kind'], r['k'], r['sigma'], r['rho'], a['margin'], a['best'], a['rank_b'], a['delta'], a['ctl'],
               b['margin'], b['best'], b['rank_b'], b['delta']))
    say('')
    say('  per carrier (Test S-nu-T, kappa_L 1, T1, portal, bidoublet off):')
    for r in [r for r in results if r['source'] != 'tsn' and r['decisive']]:
        a = r['var'][vkey((+1, 1.0, 'T1', False, 'portal', 0.0))]
        b = r['var'][vkey((-1, 1.0, 'T1', False, 'portal', 0.0))]
        say('  %-6s %-12s %2d %8.3f %7.4f | %+9.2f %-7s r%-2d | %+9.2f %-7s r%-2d'
            % (r['source'], r['kind'], r['k'], r['sigma'], r['rho'], a['margin'], a['best'], a['rank_b'], b['margin'],
               b['best'], b['rank_b']))
    say('')

    # ------------------------------------------------------------------------------------------------ S
    say('=' * 110)
    say('S. Scan in sigma (rho 1/8, 1/4, 3/8; g_R 0.5435, g4 0.5650; T1, portal, no bidoublet): minimum, margin')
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
                    an = analyse(tab, sig, rho, gR0, False, orient)
                    line.append((sig, an['best'], an['margin'], an['dwin']))
                    scan.append(dict(rho=rho, orient=orient, kL=kL, sigma=sig, **an))
                say('  rho %.3f or %+d kL %g:' % (rho, orient, kL))
                say('     ' + ' '.join('%g:%s(%+.2f%s)' % (x[0], x[1], x[2], '*' if x[3] else '') for x in line[:12]))
                say('     ' + ' '.join('%g:%s(%+.2f%s)' % (x[0], x[1], x[2], '*' if x[3] else '') for x in line[12:]))
    nwin_scan = sum(1 for x in scan if x['best'] == 'B-I-I')
    ndw_scan = sum(1 for x in scan if x['dwin'])
    bclass = sorted(set((x['rho'], x['orient'], x['kL'], x['sigma'], x['best']) for x in scan if x['best'].startswith('B')))
    say('  scan: B-I-I the minimum in %d of %d ; free-depth windows (D > 0) %d ; B-class minima: %s'
        % (nwin_scan, len(scan), ndw_scan, bclass))
    say('')

    # ------------------------------------------------------------------------------------------------ V
    say('=' * 110)
    say('V. Verdict (PLAN.txt sec. 3; primary set with the bidoublet co-primary, referee F6)')
    say('=' * 110)
    say('  primary content (Test S-nu carriers): %d of %d cases with B-I-I the minimum ; smallest margin %+.4f |V1|'
        % (S['primary']['wins'], S['primary']['n'], S['primary']['margin']))
    say('  primary content (Test S-nu-T z_tail 2 carriers): %d of %d ; smallest margin %+.4f |V1|'
        % (S['tst_z2_primary']['wins'], S['tst_z2_primary']['n'], S['tst_z2_primary']['margin']))
    tot_w = sum(v.get('wins', 0) for k, v in S.items())
    say('  every summary above (all variants, both records, heavy X_L, massive bidoublet): B-I-I the minimum in %d cases'
        % tot_w)
    verdict = 'WINDOW' if (S['primary']['wins'] or S['tst_z2_primary']['wins']) else 'NO WINDOW'
    say('NG-V5-dagger SCOPING VERDICT: %s' % verdict)
    say('elapsed %.0f s' % (time.time() - t0))
    rec.update(dict(summaries=S, carriers=results, scan=scan, verdict=verdict, tsn_sha256=sha256(TSN),
                    tst_sha256=sha256(TST)))
    with open(os.path.join(N.HERE, 'nge_sectors_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
        fh.write(OUT.getvalue())
    with open(os.path.join(N.HERE, 'nge_sectors_record.json'), 'w', newline='\n', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))


if __name__ == '__main__':
    main()
