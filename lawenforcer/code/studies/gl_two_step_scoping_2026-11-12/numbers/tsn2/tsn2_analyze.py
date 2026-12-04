"""Test TS-N2: aggregation of the grid records and the frozen decision rule (protocol s.6).
Usage: python tsn2_analyze.py file1.jsonl [file2.jsonl ...] > tsn2_analyze_run1_output.txt
"""
import json
import sys
from collections import defaultdict

import numpy as np

recs = []
for fn in sys.argv[1:]:
    for line in open(fn):
        line = line.strip()
        if line:
            recs.append(json.loads(line))
key = lambda r: (r['mR'], r['lamN'], r['pattern'], r['ynu_mode'], r['f'])
seen = {}
for r in recs:
    seen[key(r)] = r
recs = [seen[k] for k in sorted(seen)]
MR = sorted(set(r['mR'] for r in recs)); LN = sorted(set(r['lamN'] for r in recs)); FS = sorted(set(r['f'] for r in recs))
PAT = ['S', 'D']; YM = ['0', '0.01', 'ht']
print('records: %d (unique grid keys); full grid = 4 x 6 x 6 x 2 x 3 = 864 (f = 0 is one computation for S and D)' % len(recs))
st = defaultdict(int)
for r in recs:
    st[r['status']] += 1
print('status:', dict(st))
ok = [r for r in recs if r['status'] == 'ok' and 'first_flat' in r]
print('solved with a vacuum on NEUTRAL (Lam_b tuned to M_WR = m_R within 0.2 %%): %d' % len(ok))
print('max |M_WR/m_R - 1| over them: %.2e ; max iterations %d' %
      (max(abs(r['MWR_over_mR'] - 1) for r in ok), max(r['n_iter'] for r in ok)))
print('engine d lambda/dt against 2B at mu* (second method), max relative difference: %.1e' %
      max(abs(r['dlam_dt'] - r['twoB']) / abs(r['twoB']) for r in ok))
print('one-loop Hessian: max |n.H.n - 8B|/8B %.1e ; max gradient residual/v^3 %.1e ; Goldstones found: %s' %
      (max(abs(r['vac']['scalon_m2_loop'] - r['vac']['scalon_m2_8B']) / r['vac']['scalon_m2_8B'] for r in ok),
       max(r['vac']['grad_resid'] for r in ok), sorted(set(r['vac']['n_goldstone'] for r in ok))))

# ---------------- first flat direction
print('\n=== first flat direction (multi-start, 11 named + 64 random starts at mu* e^{+0.01} and mu* e^{-0.01}) ===')
neutral = [r for r in ok if r['first_flat'].get('neutral')]
print('NEUTRAL first: %d of %d solved points; tracked-root confirmed by the upper multi-start (min > 0): %d' %
      (len(neutral), len(ok), sum(1 for r in ok if r['first_flat'].get('tracked'))))
low = [r for r in recs if r['f'] <= 0.4]
lown = [r for r in low if r['status'] == 'ok' and r.get('first_flat', {}).get('neutral')]
print('grid points with f <= 0.4: %d ; with a NEUTRAL first flat direction: %d (%.1f %%)' %
      (len(low), len(lown), 100.0 * len(lown) / max(len(low), 1)))
print('  which triplet the minimiser returned (parity images, degenerate): R %d, L %d' %
      (sum(1 for r in neutral if r['first_flat']['which'] == 'R'), sum(1 for r in neutral if r['first_flat']['which'] == 'L')))
print('  at the NEUTRAL minimisers: max |Phi|^2 %.1e, max other-triplet norm^2 %.1e, max |tr D^2|/tr D^dag D %.1e, unbroken %s' %
      (max(r['first_flat']['nPhi'] for r in neutral), max(min(r['first_flat']['nL'], r['first_flat']['nR']) for r in neutral),
       max(r['first_flat']['inv'] for r in neutral), sorted(set(r['first_flat']['unbroken'] for r in neutral))))
print('  multi-start minimum minus the NEUTRAL value at the lower scale: min %.1e max %.1e' %
      (min(r['first_flat']['excess'] for r in neutral if 'excess' in r['first_flat']),
       max(r['first_flat']['excess'] for r in neutral if 'excess' in r['first_flat'])))
notn = [r for r in ok if not r['first_flat'].get('neutral')]
for r in notn:
    ff = r['first_flat']
    print('  NOT NEUTRAL: mR %.3e lamN %.3f %s f %.1f ynu %s: nPhi %.3g nL %.3g nR %.3g inv %.3g unbroken %s, %.3f e-folds'
          ' above the NEUTRAL scale' % (r['mR'], r['lamN'], r['pattern'], r['f'], r['ynu_mode'], ff.get('nPhi', -1),
                                        ff.get('nL', -1), ff.get('nR', -1), ff.get('inv', -1), ff.get('unbroken'),
                                        ff.get('t', r['tstar']) - r['tstar']))
bad = [r for r in recs if r['status'] != 'ok']
for r in bad:
    print('  NOT SOLVED: mR %.3e lamN %.3f %s f %.1f ynu %s: %s %s' %
          (r['mR'], r['lamN'], r['pattern'], r['f'], r['ynu_mode'], r['status'],
           ('B = %.3e (scalar %.2e vector %.2e fermion %.2e)' % (r['B'], r['B_scalar'], r['B_vector'], r['B_fermion'])) if 'B' in r else ''))

# ---------------- control
print('\n=== control and CONTROLLED points (protocol s.6) ===')
ct = [r for r in recs if r.get('controlled_tree')]; cl = [r for r in recs if r.get('controlled_loop')]
print('CONTROLLED with tree masses: %d ; with one-loop masses for the non-doublet states as well: %d ; of %d records' %
      (len(ct), len(cl), len(recs)))
why = defaultdict(int)
for r in recs:
    if not r.get('controlled_tree'):
        for w in r.get('why_not', []):
            why[w] += 1
print('reasons among the others (a point can have several):', dict(why))
print('\n lam_N  unitarity 2 lam_N 22/(16 pi)   Landau pole above Lam_b, e-folds (range over the grid)   max|c| down   CONTROLLED')
for lN in LN:
    rr = [r for r in ok if r['lamN'] == lN]
    if not rr:
        continue
    print(' %.3f   %.4f                       %6.2f .. %6.2f   (%s)                        %.3f .. %.3f   %d of %d' %
          (lN, rr[0]['unitarity'], min(r['pole_efolds'] for r in rr), max(r['pole_efolds'] for r in rr),
           '/'.join(sorted(set(r['pole_kind'].split(' ')[0] for r in rr))), min(r['maxc_down'] for r in rr),
           max(r['maxc_down'] for r in rr), sum(1 for r in rr if r.get('controlled_tree')), len([r for r in recs if r['lamN'] == lN])))

# ---------------- scale
print('\n=== scale: ln(Lam_b/mu*), Lam_b/M_WR, B and its split, v/mu* (ranges over f, pattern, y_nu) ===')
print(' m_R        lam_N  ln(Lb/mu*)        Lam_b/M_WR            Lam_b [GeV]            B x 1e3        scalar%  vector%  fermion%      v/mu*')
for mR in MR:
    for lN in LN:
        rr = [r for r in ok if r['mR'] == mR and r['lamN'] == lN]
        if not rr:
            continue
        B = [r['vac']['B'] for r in rr]
        fs = [100 * r['vac']['B_scalar'] / r['vac']['B'] for r in rr]; fv = [100 * r['vac']['B_vector'] / r['vac']['B'] for r in rr]
        ff = [100 * r['vac']['B_fermion'] / r['vac']['B'] for r in rr]
        print(' %.3e  %.3f  %6.3f..%6.3f  %10.4g..%10.4g  %9.3e..%9.3e  %5.3f..%5.3f  %4.1f..%4.1f  %5.1f..%5.1f  %6.1f..%4.1f  %5.3f..%5.3f' %
              (mR, lN, min(r['lnLb_mustar'] for r in rr), max(r['lnLb_mustar'] for r in rr),
               min(r['Lb_over_MWR'] for r in rr), max(r['Lb_over_MWR'] for r in rr), min(r['Lb_GeV'] for r in rr),
               max(r['Lb_GeV'] for r in rr), 1e3 * min(B), 1e3 * max(B), min(fs), max(fs), min(fv), max(fv), min(ff), max(ff),
               min(r['v_over_mustar'] for r in rr), max(r['v_over_mustar'] for r in rr)))
if ct:
    print('HIERARCHY flag: Lam_b/M_WR over CONTROLLED points: %.4g .. %.4g  (M_WR/Lam_b %.3e .. %.3e)' %
          (min(r['Lb_over_MWR'] for r in ct), max(r['Lb_over_MWR'] for r in ct), min(r['MWR_over_Lb'] for r in ct),
           max(r['MWR_over_Lb'] for r in ct)))
    for mR in MR:
        rr = [r for r in ct if r['mR'] == mR]
        if rr:
            print('   m_R = %.3e: CONTROLLED %d, Lam_b/M_WR %.4g .. %.4g, Lam_b %.3e .. %.3e GeV' %
                  (mR, len(rr), min(r['Lb_over_MWR'] for r in rr), max(r['Lb_over_MWR'] for r in rr),
                   min(r['Lb_GeV'] for r in rr), max(r['Lb_GeV'] for r in rr)))

def dpp_loop(r):
    ev = list(r['vac']['loop']['m2_R']); s_ = r['vac']['scalon_m2_loop']
    ev.remove(min(ev, key=lambda x: abs(x - s_)))
    ev.sort(key=abs)
    return ev[3:]

# literature tree formulas against the Hessian: m_d^2 = alpha1/2, m_u^2 = (alpha1 + alpha3)/2, D_L (rho3 - 2 rho1)/2, dR++ 2 rho2
dev = 0.0
for r in ok:
    c = r['c_star']; t = r['vac']['tree']
    dev = max(dev, abs(np.mean(t['m2_d']) - c.get('al1R', 0) / 2), abs(np.mean(t['m2_u']) - (c.get('al1R', 0) + c.get('al3R', 0)) / 2),
              abs(np.mean(t['m2_L']) - (c.get('rho3', 0) - 2 * c.get('rho1R', 0)) / 2), abs(max(t['m2_R']) - 2 * c.get('rho2R', 0)))
print()
print('tree Hessian against the literature formulas (m_d^2 = alpha_1 v^2/2, m_u^2 = (alpha_1+alpha_3) v^2/2, m^2(D_L) =')
print('(rho_3 - 2 rho_1) v^2/2, m^2(dR++) = 2 rho_2 v^2, with v_R = v): max deviation %.1e over the solved points' % dev)
tl = [r for r in ok if min(dpp_loop(r)) < 0]; tL = [r for r in ok if min(r['vac']['loop']['m2_L']) < 0]
print('one-loop Hessian: delta_R^{++} mass^2 negative at %d solved points; Delta_L mass^2 negative at %d' % (len(tl), len(tL)))
for lN in LN:
    a = [r for r in tl if r['lamN'] == lN]; b = [r for r in tL if r['lamN'] == lN]
    if a or b:
        print('   lam_N = %.3f: dR++ negative at %d points (f >= %.1f; most negative %.2e v^2); D_L negative at %d points%s' %
              (lN, len(a), min(r['f'] for r in a) if a else float('nan'), min(min(dpp_loop(r)) for r in a) if a else 0.0, len(b),
               ''.join(' [mR %.3e %s f %.1f ynu %s: %.2e]' % (r['mR'], r['pattern'], r['f'], r['ynu_mode'], min(r['vac']['loop']['m2_L'])) for r in b)))
for mR in MR:
    for lN in LN:
        rr = [r for r in ok if r['mR'] == mR and r['lamN'] == lN]
        if rr:
            print('   m_R %.3e lam_N %.3f: dR++ one-loop m^2/v^2 %.5f .. %.5f (tree %.5f .. %.5f)' %
                  (mR, lN, min(min(dpp_loop(r)) for r in rr), max(max(dpp_loop(r)) for r in rr),
                   min(max(r['vac']['tree']['m2_R']) for r in rr), max(max(r['vac']['tree']['m2_R']) for r in rr)))

# ---------------- masses
print('\n=== masses at the vacuum in units of v^2 (tree with couplings at mu* | full one-loop Hessian), ranges over the grid ===')
print('  doublet u = the column of Phi that couples to nu^c and t^c; d = the other column. M_WR^2 = g^2 v^2/2; M_ZR^2 = (g^2+gB^2) v^2.')
print(' m_R        lam_N   scalon 8B        dR++ tree        D_L tree | loop                   doublet d tree | loop                 doublet u tree | loop')
for mR in MR:
    for lN in LN:
        rr = [r for r in ok if r['mR'] == mR and r['lamN'] == lN]
        if not rr:
            continue
        def rng(fn):
            v = [fn(r) for r in rr]
            return '%.5f..%.5f' % (min(v), max(v))
        print(' %.3e  %.3f  %s  %s  %s | %s  %s | %s  %s | %s' %
              (mR, lN, rng(lambda r: r['vac']['scalon_m2_8B']), rng(lambda r: max(r['vac']['tree']['m2_R'])),
               rng(lambda r: np.mean(r['vac']['tree']['m2_L'])), rng(lambda r: np.mean(r['vac']['loop']['m2_L'])),
               rng(lambda r: np.mean(r['vac']['tree']['m2_d'])), rng(lambda r: np.mean(r['vac']['loop']['m2_d'])),
               rng(lambda r: np.mean(r['vac']['tree']['m2_u'])), rng(lambda r: np.mean(r['vac']['loop']['m2_u']))))
print(' ratios to M_WR^2 (tree): lighter doublet m^2/M_WR^2 over all solved points: %.4f .. %.4f ; D_L: %.4f .. %.4f' %
      (min(min(np.mean(r['vac']['tree']['m2_d']), np.mean(r['vac']['tree']['m2_u'])) / (r['g_star'] ** 2 / 2) for r in ok),
       max(min(np.mean(r['vac']['tree']['m2_d']), np.mean(r['vac']['tree']['m2_u'])) / (r['g_star'] ** 2 / 2) for r in ok),
       min(np.mean(r['vac']['tree']['m2_L']) / (r['g_star'] ** 2 / 2) for r in ok),
       max(np.mean(r['vac']['tree']['m2_L']) / (r['g_star'] ** 2 / 2) for r in ok)))
print(' tachyons: min over solved points of the smallest mass^2/v^2: D_L tree %.3e loop %.3e ; dR++ tree %.3e loop %.3e ;'
      % (min(min(r['vac']['tree']['m2_L']) for r in ok), min(min(r['vac']['loop']['m2_L']) for r in ok),
         min(max(r['vac']['tree']['m2_R']) for r in ok), min(min(dpp_loop(r)) for r in ok)))
print('           doublets tree %.3e loop %.3e ; up/down mixing (tree) max %.1e' %
      (min(min(r['vac']['tree']['m2_Phi']) for r in ok), min(min(r['vac']['loop']['m2_Phi']) for r in ok),
       max(r['vac']['tree']['ud_mix'] for r in ok)))
print(' DELTA-L flag: sign of m^2(Delta_L): tree %s, one-loop %s over the solved points' %
      ('+' if min(min(r['vac']['tree']['m2_L']) for r in ok) > 0 else 'not all +',
       '+' if min(min(r['vac']['loop']['m2_L']) for r in ok) > 0 else 'not all +'))

# ---------------- sign (ii)
print('\n=== SIGN(ii): m^2(u) - m^2(d) in units of v^2 (u couples to nu^c and top) ===')
for ym in YM:
    rr = [r for r in ok if r['ynu_mode'] == ym]
    if not rr:
        continue
    dt = [np.mean(r['vac']['tree']['m2_u']) - np.mean(r['vac']['tree']['m2_d']) for r in rr]
    dl = [np.mean(r['vac']['loop']['m2_u']) - np.mean(r['vac']['loop']['m2_d']) for r in rr]
    f0 = [np.mean(r['vac']['tree']['m2_u']) - np.mean(r['vac']['tree']['m2_d']) for r in rr if r['f'] == 0.0]
    fp = [(np.mean(r['vac']['tree']['m2_u']) - np.mean(r['vac']['tree']['m2_d'])) for r in rr if r['f'] > 0.0]
    fpl = [(np.mean(r['vac']['loop']['m2_u']) - np.mean(r['vac']['loop']['m2_d'])) for r in rr if r['f'] > 0.0]
    print(' y_nu = %-4s: tree: f = 0: %.2e .. %.2e ; f > 0: %.3e .. %.3e (%d of %d positive, u heavier) ; one-loop, f > 0: %.3e .. %.3e (%d of %d positive)' %
          (ym, min(f0) if f0 else 0, max(f0) if f0 else 0, min(fp), max(fp), sum(1 for x in fp if x > 0), len(fp), min(fpl), max(fpl),
           sum(1 for x in fpl if x > 0), len(fpl)))
    al3 = [r['c_star'].get('al3R', 0.0) for r in rr if r['f'] > 0]
    print('              alpha_3(mu*) for f > 0: %.3e .. %.3e ; relative split (m_u^2 - m_d^2)/m_d^2, tree: %.2e .. %.2e' %
          (min(al3), max(al3), min(x / np.mean(r['vac']['tree']['m2_d']) for x, r in zip(fp, [r for r in rr if r['f'] > 0])),
           max(x / np.mean(r['vac']['tree']['m2_d']) for x, r in zip(fp, [r for r in rr if r['f'] > 0]))))

# ---------------- crossing
print('\n=== crossing search on the grid: sign changes in f of the lighter doublet mass^2 (per m_R, lam_N, pattern, y_nu) ===')
ncross_t = ncross_l = nlines = 0
minrat = []
for mR in MR:
    for lN in LN:
        for p in PAT:
            for ym in YM:
                line = [seen.get((mR, lN, p, ym, f)) for f in FS]
                line = [r for r in line if r is not None and r['status'] == 'ok' and 'vac' in r and 'tree' in r['vac']]
                if len(line) < 2:
                    continue
                nlines += 1
                mt = [min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) for r in line]
                ml = [min(np.mean(r['vac']['loop']['m2_u']), np.mean(r['vac']['loop']['m2_d'])) for r in line]
                ct_ = sum(1 for a, b in zip(mt[:-1], mt[1:]) if a * b < 0); cl_ = sum(1 for a, b in zip(ml[:-1], ml[1:]) if a * b < 0)
                ncross_t += ct_; ncross_l += cl_
                minrat.append((min(mt) / mt[0], mR, lN, p, ym, min(ml) / ml[0]))
                if ct_ or cl_:
                    print('  SIGN CHANGE: mR %.3e lamN %.3f %s ynu %s: tree %s loop %s' % (mR, lN, p, ym, mt, ml))
print(' lines of constant (m_R, lam_N, pattern, y_nu) with at least two solved f values: %d' % nlines)
print(' sign changes of the lighter doublet mass^2 along f: tree %d, one-loop %d' % (ncross_t, ncross_l))
if minrat:
    minrat.sort()
    print(' smallest ratio [min over f of lighter-doublet m^2] / [value at f = 0] (tree): %.4f at mR %.3e lamN %.3f %s ynu %s (one-loop %.4f)' %
          (minrat[0][0], minrat[0][1], minrat[0][2], minrat[0][3], minrat[0][4], minrat[0][5]))
    print(' largest such ratio: %.4f' % minrat[-1][0])
print(' lighter doublet m^2/v^2 over all solved points: tree %.5f .. %.5f ; one-loop %.5f .. %.5f' %
      (min(min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) for r in ok),
       max(min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) for r in ok),
       min(min(np.mean(r['vac']['loop']['m2_u']), np.mean(r['vac']['loop']['m2_d'])) for r in ok),
       max(min(np.mean(r['vac']['loop']['m2_u']), np.mean(r['vac']['loop']['m2_d'])) for r in ok)))
print(' lighter doublet m^2 / (2 lam_N v^2 / 2), i.e. alpha_1-type coupling at mu* over its boundary value: %.4f .. %.4f' %
      (min(min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) / r['lamN'] for r in ok),
       max(min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) / r['lamN'] for r in ok)))
print(' lighter doublet mass / scalon mass (tree doublet, 8B scalon): %.3f .. %.3f' %
      (min(np.sqrt(min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) / r['vac']['scalon_m2_8B']) for r in ok),
       max(np.sqrt(min(np.mean(r['vac']['tree']['m2_u']), np.mean(r['vac']['tree']['m2_d'])) / r['vac']['scalon_m2_8B']) for r in ok)))

# ---------------- effective quartic
print('\n=== item e: Lam_h, K, B and 4 (Lam_h - K^2/4B) for the lighter doublet (formula of a doublet tuned light; here the')
print('    doublet is not light, see the masses) ===')
print(' m_R        lam_N   4 Lam_h = quartic of (H^dag H)^2      K = m^2/(2 v^2)      K^2/(4B)             4(Lam_h - K^2/4B)')
for mR in MR:
    for lN in LN:
        rr = [r for r in ok if r['mR'] == mR and r['lamN'] == lN]
        if not rr:
            continue
        def lowd(r, k):
            t = 'd' if np.mean(r['vac']['tree']['m2_d']) <= np.mean(r['vac']['tree']['m2_u']) else 'u'
            return r[k + t]
        L4 = [4 * lowd(r, 'Lam_h_') for r in rr]; K = [lowd(r, 'K_') for r in rr]
        ex = [lowd(r, 'K_') ** 2 / (4 * r['vac']['B']) for r in rr]; le = [lowd(r, 'lam_eff_') for r in rr]
        print(' %.3e  %.3f   %.4f..%.4f                  %.5f..%.5f   %.4f..%.4f   %+.4f..%+.4f' %
              (mR, lN, min(L4), max(L4), min(K), max(K), min(ex), max(ex), min(le), max(le)))

# ---------------- verdict
print('\n=== frozen decision rule (protocol s.6) ===')
frac = len(lown) / max(len(low), 1)
print('NOT-NEUTRAL test: %d of %d points with f <= 0.4 are NEUTRAL (%.1f %%): %s' %
      (len(lown), len(low), 100 * frac, 'fires' if frac < 0.5 else 'does not fire'))
print('UNCONTROLLED test: CONTROLLED points %d (tree) / %d (one-loop): %s' % (len(ct), len(cl), 'fires' if not ct else 'does not fire'))
print('crossings f* inside the grid: tree %d, one-loop %d' % (ncross_t, ncross_l))
if frac < 0.5:
    word = 'TSN2-NOT-NEUTRAL'
elif not ct:
    word = 'TSN2-UNCONTROLLED'
elif ncross_t == 0 and ncross_l == 0:
    word = 'TSN2-HEAVY-DOUBLET'
else:
    word = 'crossing found: run the f* search (TSN2-UNSTABLE or TSN2-CONTROLLED)'
print('WORD from the grid as it stands:', word)
