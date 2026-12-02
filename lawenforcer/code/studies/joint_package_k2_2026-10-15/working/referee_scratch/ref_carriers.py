"""Referee recomputation (independent of jp_carriers.py): the W_B carriers of Tests S-nu and S-nu-T, read from
their own records, and every derived number the note quotes in secs. 0, 4, 5 and 6.

Read-only on the repo; writes only into this folder (ref_carriers_output.txt).

Sources:
  results/tsn_run_run1.json          TSN's own decisive set (cells: per_k entries with link.cell == k, sigma at M_k in
                                     entry['row']; fixed points: rows converged & strict_star) -- used to rebuild the 42
                                     carriers independently of tst['carriers']['list'], and to compare with that list.
  results/tst_run_run1.json          TST's decisive sets at z_tail = 2 and 1, and the carrier list (chart coordinates u).
  results/*_checkpoint.jsonl         the frozen code's exact points (ml, Sigma, mbb, delta, s23, vt, doublet) for the
                                     cross-check of the light-neutrino recomputation.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
RES = os.path.join(SR, 'results')
sys.path.insert(0, os.path.join(SR, 'scripts', '_deps'))
import numpy as np  # noqa: E402

OUT = []


def out(s=''):
    OUT.append(str(s))
    print(s)


# ---- frozen constants (TS sec. 0.4 / 1.1; TSN sec. 1.2, 1.6; NuFIT 6.0 NO best fit as in Test BAU)
SIG_HI = 1.0 / (1 - 0.3) ** 2
SIG_LO = 1.0 / (1 + 0.3) ** 2
TK = 0.632944031532
MR = 4.5179895474961920e13
MK = {k: 45179895474961.92 * 1.25 ** (-k) for k in range(8)}
XK_TSN = {0: 1.090178665471, 1: 1.667654169403, 2: 2.551052769868, 3: 3.902454937829, 4: 5.969819962220,
          5: 9.132492705557, 6: 13.970825940790, 7: 21.372698821782}
S12, S13, S23 = 0.308, 0.02215, 0.470
DEL = math.radians(212.0)
DM21, DM31 = 7.49e-5, 2.513e-3
LML0, LML1 = -7.0, math.log10(0.023)
TAU0 = 3.62e30          # DIP route 1 at M_S = m_R, |yy'| = 1e-2 (DIP sec. 2 D2; Results B4)
TAU_SK, TAU_HK = 2.4e34, 1.0e35


def light(u):
    m1 = 10 ** (LML0 + u[0] * (LML1 - LML0))
    rho, sig = math.pi * u[1], math.pi * u[2]
    m2 = math.sqrt(m1 * m1 + DM21)
    m3 = math.sqrt(m1 * m1 + DM31)
    c12, c13 = 1 - S12, 1 - S13
    mee = (c12 * c13 * m1 * complex(math.cos(2 * rho), math.sin(2 * rho)) + S12 * c13 * m2
           + S13 * m3 * complex(math.cos(2 * (sig - DEL)), math.sin(2 * (sig - DEL))))
    return m1, m1 + m2 + m3, abs(mee)


def meff(M):
    a = np.abs(np.array(M, float))
    return math.sqrt((a ** 4).sum() / (a ** 2).sum())


def derived(sigma, M):
    me = meff(M)
    gap = math.sqrt(2 * sigma) * me                  # sigma = gap^2 / (2 M_eff^2) (TS sec. 1.1, chat4 = 1/2)
    ms2 = gap ** 2 - 2 * me ** 2                     # shape mode: lambda - 2 c2 = gap^2 - 4 chat4 M_eff^2
    ms = math.sqrt(ms2) if ms2 > 0 else float('nan')
    tau = TAU0 * (ms / MR) ** 4
    return me, gap, ms, tau


# ---------------------------------------------------------------- TSN carriers, rebuilt from TSN's own record
tsn = json.load(open(os.path.join(RES, 'tsn_run_run1.json')))
tst = json.load(open(os.path.join(RES, 'tst_run_run1.json')))

out('ref_carriers.py (referee): python %s numpy %s' % (sys.version.split()[0], np.__version__))
out('sigma_hi = %.10f, sigma_lo = %.10f' % (SIG_HI, SIG_LO))

tsn_cells, tsn_fps = [], []
for ks, pk in tsn['decisive']['decisive']['per_k'].items():
    k = int(ks)
    for e in pk['entries']:
        if e['link']['cell'] != k:
            continue
        sig = e['row']['sigma']
        # independent check of the recorded sigma from fact (v)'s x_k
        sig_x = (XK_TSN[k] * MK[k]) ** 2 / (2 * TK ** 2 * meff(e['M']) ** 2)
        tsn_cells.append(dict(kind='cell', k=k, M=e['M'], MWR=MK[k], sigma=sig, sig_x=sig_x, u=e['u'], sgn=e['sgn'],
                              par=e['parities'], card=e['card'], hist=e['history'], sin2=e.get('sin2'),
                              vt=e.get('vt')))
for r in tsn['fixed_point']['decisive']['rows']:
    if r.get('status') == 'converged' and r.get('strict_star'):
        tsn_fps.append(dict(kind='fp', k=r['k'], M=r['M_p'], MWR=r['M_star'], sigma=r['sigma_star'], par=r['parities'],
                            src=r['sources'], u=None))
cell_hi = [c for c in tsn_cells if c['sigma'] >= SIG_HI]
fp_hi = [f for f in tsn_fps if f['sigma'] >= SIG_HI]
out('')
out('TSN own record: L1-consistent cells %d (sigma >= sigma_hi: %d), converged strict fixed points %d (>= sigma_hi: %d)'
    % (len(tsn_cells), len(cell_hi), len(tsn_fps), len(fp_hi)))
out('  max |sigma(x_k) - sigma(record)|/sigma over cells: %.2e'
    % max(abs(c['sig_x'] / c['sigma'] - 1) for c in tsn_cells))

# the TST carrier list (chart coordinates) against TSN's own record
lst = tst['carriers']['list']
out('  tst carriers list: %d entries (cells %d, fp %d)' % (len(lst), sum(1 for c in lst if c['kind'] == 'cell'),
                                                           sum(1 for c in lst if c['kind'] != 'cell')))


def key_spec(M):
    return tuple(round(math.log10(abs(x)), 9) for x in sorted(M, key=abs))


rec_keys = {}
for c in cell_hi:
    rec_keys[('cell', key_spec(c['M']))] = c
for f in fp_hi:
    rec_keys[('fp', key_spec(f['M']))] = f
nm, worst_sig = 0, 0.0
for c in lst:
    kk = ('cell' if c['kind'] == 'cell' else 'fp', key_spec(c['M']))
    if kk in rec_keys:
        nm += 1
        worst_sig = max(worst_sig, abs(rec_keys[kk]['sigma'] / c['sigma'] - 1))
out('  list entries matched to TSN record carriers by spectrum: %d of %d; worst sigma deviation %.2e'
    % (nm, len(lst), worst_sig))

# ---------------------------------------------------------------- checkpoint index (u -> exact point)


def load_ck(path):
    idx = []
    with open(path) as f:
        for line in f:
            o = json.loads(line)
            res = o.get('res') or {}
            for p in res.get('exact', []) or []:
                if 'u' in p:
                    idx.append(p)
    return idx


ck_tsn = load_ck(os.path.join(RES, 'tsn_run_run1_checkpoint.jsonl'))
ck_tst = load_ck(os.path.join(RES, 'tst_run_run1_checkpoint.jsonl'))
out('checkpoint exact points: tsn %d, tst %d' % (len(ck_tsn), len(ck_tst)))


def ck_match(idx, u):
    best, bd = None, 1e9
    ua = np.array(u)
    for p in idx:
        d = float(np.max(np.abs(np.array(p['u']) - ua)))
        if d < bd:
            best, bd = p, d
    return best, bd


# ---------------------------------------------------------------- carrier sets with light-neutrino parameters
def build_set(name, items):
    rows = []
    for it in items:
        m1, S, mbb = light(it['u'])
        me, gap, ms, tau = derived(it['sigma'], it['M'])
        rows.append(dict(name=name, kind=it['kind'], k=it['k'], MWR=it['MWR'], sigma=it['sigma'], M=it['M'],
                         M1=min(abs(x) for x in it['M']), M3=max(abs(x) for x in it['M']), meff=me, gap=gap,
                         ms=ms, tau=tau, m1=m1, S=S, mbb=mbb, sgn=it.get('sgn'), par=it.get('par'),
                         sin2=it.get('sin2'), u=it['u'], card=it.get('card'), hist=it.get('hist')))
    return rows


TSN = build_set('TSN', [dict(kind=('cell' if c['kind'] == 'cell' else 'fp'), k=c['k'], MWR=c['M_eval'],
                             sigma=c['sigma'], M=c['M'], u=c['u'], sgn=c['sgn'], par=c['parities'],
                             card=c['card'], hist=c['hist']) for c in lst])
sets = {'TSN (z_tail 3)': TSN}
for zt in ['z2', 'z1']:
    d = tst['decisive'][zt]['sets']['decisive']
    items = []
    for ks, pk in d['per_k'].items():
        k = int(ks)
        for e in pk['entries']:
            if e['link']['cell'] == k and e['row']['sigma'] >= SIG_HI:
                items.append(dict(kind='cell', k=k, MWR=MK[k], sigma=e['row']['sigma'], M=e['M'], u=e['u'],
                                  sgn=e['sgn'], par=e['parities'], sin2=e.get('sin2'), card=e['card'],
                                  hist=e['history']))
    for r in d['fixed_point']['rows']:
        if r.get('status') == 'converged' and r.get('strict_star') and r['sigma_star'] >= SIG_HI:
            items.append(dict(kind='fp', k=r['k'], MWR=r['M_star'], sigma=r['sigma_star'], M=r['M_p'], u=r['u'],
                              sgn=r['sgn'], par=r['parities'], card=r['card'], hist=r['history']))
    sets['TST %s' % zt] = build_set('TST %s' % zt, items)

# cross-check against the checkpoints
out('')
nmatch, wm1, wS, wmbb = 0, 0.0, 0.0, 0.0
angles = set()
for nm_, rows in sets.items():
    idx = ck_tsn if nm_.startswith('TSN') else ck_tst
    for r in rows:
        p, d = ck_match(idx, r['u'])
        if p is not None and d < 1e-12:
            nmatch += 1
            wm1 = max(wm1, abs(p['ml'] / r['m1'] - 1))
            wS = max(wS, abs(p['Sigma'] / r['S'] - 1))
            wmbb = max(wmbb, abs(p['mbb'] - r['mbb']) / max(p['mbb'], 1e-9))
            angles.add((round(p.get('delta', float('nan')), 6), round(p.get('s23', float('nan')), 6)))
            r['ck'] = p
out('checkpoint cross-check: %d carriers matched on u (to 1e-12); worst rel. dev. m1 %.1e, Sigma %.1e, mbb %.1e'
    % (nmatch, wm1, wS, wmbb))
out('  recorded (delta, s23^2) at matched points: %s ; 212 deg = %.6f rad' % (sorted(angles), DEL))

# ---------------------------------------------------------------- summaries
for nm_, rows in sets.items():
    out('')
    out('=== %s: %d carriers (cells %d, fixed points %d)' % (nm_, len(rows), sum(r['kind'] == 'cell' for r in rows),
                                                            sum(r['kind'] == 'fp' for r in rows)))
    if not rows:
        continue

    def rng(key, sc=1.0):
        v = np.array([r[key] * sc for r in rows])
        return v.min(), float(np.median(v)), v.max()
    for key, sc, unit in [('MWR', 1, 'GeV'), ('sigma', 1, ''), ('m1', 1e3, 'meV'), ('S', 1e3, 'meV'),
                          ('mbb', 1e3, 'meV'), ('M1', 1, 'GeV'), ('M3', 1, 'GeV'), ('meff', 1, 'GeV'),
                          ('gap', 1, 'GeV'), ('ms', 1, 'GeV'), ('tau', 1, 'yr')]:
        lo, me_, hi = rng(key, sc)
        out('  %-6s %.4g .. %.4g (median %.4g) %s' % (key, lo, hi, me_, unit))
    out('  Sigma < 64.2 meV: %d ; Sigma < 64.1: %d ; m_bb >= 9 meV: %d ; m_bb >= 20 meV: %d'
        % (sum(r['S'] < 0.0642 for r in rows), sum(r['S'] < 0.0641 for r in rows),
           sum(r['mbb'] >= 0.009 for r in rows), sum(r['mbb'] >= 0.020 for r in rows)))
    sg = {}
    for r in rows:
        sg[r['sgn']] = sg.get(r['sgn'], 0) + 1
    out('  vt sign counts %s ; parities %s ; cards %s ; histories %s'
        % (sg, sorted(set(tuple(r['par']) for r in rows)), sorted(set(r['card'] for r in rows)),
           sorted(set(r['hist'] for r in rows))))
    # route-1 at |yy'| = 1e-2 against the DIP thresholds; |yy'| for Super-K and Hyper-K
    taus = np.array([r['tau'] for r in rows])
    out('  route 1 at |yy\'| = 1e-2: tau %.3g .. %.3g yr; < 2.4e33 (DIP x10): %d; < 2.4e32 (RV-100): %d; < 1e35: %d'
        % (taus.min(), taus.max(), (taus < 2.4e33).sum(), (taus < 2.4e32).sum(), (taus < 1e35).sum()))
    out('  |yy\'| at the Super-K bound: %.3g .. %.3g ; at Hyper-K reach (1e35 yr): %.3g .. %.3g'
        % (1e-2 * math.sqrt(taus.min() / TAU_SK), 1e-2 * math.sqrt(taus.max() / TAU_SK),
           1e-2 * math.sqrt(taus.min() / TAU_HK), 1e-2 * math.sqrt(taus.max() / TAU_HK)))
    # X_L share
    s2c = [r['sin2'] for r in rows if r.get('sin2') is not None]
    s2k = [r['ck']['doublet']['sin2'] for r in rows if r.get('ck') and isinstance(r['ck'].get('doublet'), dict)
           and r['ck']['doublet'].get('sin2') is not None]
    if s2c:
        out('  sin2 theta (decisive-set entries, at the grid point): %.3f .. %.3f (%d rows)' % (min(s2c), max(s2c),
                                                                                           len(s2c)))
    if s2k:
        out('  sin2 theta (checkpoint exact points matched on u): %.3f .. %.3f (%d rows)' % (min(s2k), max(s2k),
                                                                                         len(s2k)))
    # strings: DIP's G mu scaled by (M_WR/m_R)^2 (M2 convention) and by w^2 with the doublet convention (x2)
    gm = [2.94e-10 * (r['MWR'] / MR) ** 2 for r in rows]
    out('  G mu, DIP 2.94e-10 x (M_WR/m_R)^2: %.3g .. %.3g ; with w = 2 M_WR/g_R (doublet carrier): x2 -> %.3g .. %.3g'
        % (min(gm), max(gm), 2 * min(gm), 2 * max(gm)))

# ---------------------------------------------------------------- X-parity subsets
out('')
out('=== X-parity P o Z2^L subsets')
pz_cells = [c for c in tsn_cells if 'PZ' in c['par']]
out('TSN cells under PZ (L1-consistent): %d ; sigma >= sigma_hi: %s' % (
    len(pz_cells), [(c['k'], round(c['sigma'], 4), c['card'], c['hist']) for c in pz_cells if c['sigma'] >= SIG_HI]))
pz_fp = [f for f in tsn_fps if 'PZ' in f['par']]
out('TSN strict fixed points under PZ: %d ; M* min %.4g ; sigma max %.4f' % (
    len(pz_fp), min(f['MWR'] for f in pz_fp), max(f['sigma'] for f in pz_fp)))
# the PZ cell carrier's own fixed point (same chart point): find its search row in TSN
for c in pz_cells:
    if c['sigma'] >= SIG_HI:
        for r in tsn['fixed_point']['decisive']['rows']:
            if r['k'] == c['k'] and key_spec(r['M']) == key_spec(c['M']):
                out('  its search: status %s, strict_star %s, M* %.4g, sigma* %s' % (
                    r['status'], r.get('strict_star'), r.get('M_star') or float('nan'), r.get('sigma_star')))
for zt in ['z2', 'z1']:
    d = tst['decisive'][zt]['sets']['decisive']
    pzc = [e for ks, pk in d['per_k'].items() for e in pk['entries'] if e['link']['cell'] == int(ks)
           and 'PZ' in e['parities']]
    pzf = [r for r in d['fixed_point']['rows'] if r.get('status') == 'converged' and r.get('strict_star')
           and 'PZ' in r['parities']]
    out('TST %s PZ: cells %d, strict fixed points %d, M* min %.4g, sigma max %.4f' % (
        zt, len(pzc), len(pzf), min(r['M_star'] for r in pzf) if pzf else float('nan'),
        max(r['sigma_star'] for r in pzf) if pzf else float('nan')))

# ---------------------------------------------------------------- B (triplet content) reference numbers
out('')
out('=== B at m_R (DIP): route 1 tau = %.3g yr; |yy\'| at Super-K %.3g, at Hyper-K reach %.3g' % (
    TAU0, 1e-2 * math.sqrt(TAU0 / TAU_SK), 1e-2 * math.sqrt(TAU0 / TAU_HK)))

# ---------------------------------------------------------------- the type-II vertex factor (Test BAU sec. 1.6)


def f_ak(y):
    return 2 * y * (1 - y * math.log1p(1 / y))


y = (13.0 / 6.0) ** 2
out('f(y) Antusch-King at y = (13/6)^2 = %.4f: f = %.4f ; bound 1 - 2/(3y) = %.4f' % (y, f_ak(y), 1 - 2 / (3 * y)))
y1 = (13.0 / 9.0) ** 2
out('  (at z_tail = 3 producers, y = (13/9)^2 = %.4f: f = %.4f)' % (y1, f_ak(y1)))

with open(os.path.join(HERE, 'ref_carriers_output.txt'), 'wb') as fh:
    fh.write(('\n'.join(OUT) + '\n').encode('utf-8'))
