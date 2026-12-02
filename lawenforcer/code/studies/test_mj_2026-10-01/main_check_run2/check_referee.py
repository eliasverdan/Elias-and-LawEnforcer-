# Main session's check of the referee's findings on Test M-J, run 2 (12 November 2026).
# Standard library only. Reads the referee's stored job records (notes/test_mj_2026-10-01/referee_run2/out*.jsonl)
# and the run-2 curve records (results/msj_curve_*_run2.json). It recomputes no fit.
# Usage: python -I check_referee.py   (from any folder)
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NOTES = os.path.dirname(HERE)
SR = os.path.dirname(os.path.dirname(NOTES))
REF = os.path.join(NOTES, 'referee_run2')
RES = os.path.join(SR, 'results')
MT0, HALF, KILL, MH0 = 172.57, 0.58, 0.961, 125.20
T33 = 0.03230876735219541
S2 = 0.13169759452656368
KAPPA = {'F1': 0.128, 'F2': 1.0 / 3.0, 'F3': 1.0, 'F4': 3.0, 'F5': 7.9, 'F6': 15.8,
         'Z1': 0.128, 'Z2': 1.0 / 3.0, 'Z3': 1.0, 'Z4': 3.0, 'Z5': 7.9, 'Z6': 15.8}
fails = []
lines = []


def say(s=''):
    lines.append(s)
    print(s)


def check(ok, what):
    say('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        fails.append(what)


def jobs(name):
    out = []
    with open(os.path.join(REF, name), encoding='utf-8') as fh:
        for line in fh:
            line = line.strip()
            if line:
                out.append(json.loads(line))
    return out


def curve(name):
    with open(os.path.join(RES, 'msj_curve_%s_run2.json' % name), encoding='utf-8') as fh:
        return json.load(fh)


def find(js, kind, cur, logk, target=None):
    hit = [j for j in js if j.get('job') == kind and j.get('curve') == cur
           and abs(float(j.get('logk')) - logk) < 1e-9 and j.get('target_override') == target]
    return hit


ALL = {}
for nm in ('A1', 'B1', 'B2', 'A2', 'C1', 'C2', 'C3', 'D1'):
    ALL[nm] = jobs('out%s.jsonl' % nm)

say('1. Headers of the referee\'s jobs: frozen modules, prefix, pins, inputs, no development switch')
for nm, js in ALL.items():
    h = js[0]
    integ = h.get('integrity', {})
    sw = integ.get('switches', {})
    ok = (h.get('job') == 'header' and all(integ.get(k) is True for k in
          ('msj_common.py', 'msj_run.py', 'prefix', 'pins', 'inputs', 'rebindings_ok'))
          and not any(bool(v) for v in sw.values()) and h.get('start_guess_diff') == 0.0)
    check(ok, 'out%s.jsonl header: integrity all true, switches unset, starting guess equal to the stored one' % nm)

say()
say('2. The five replays against the stored records (differences must be exactly zero)')
REPL = [('A1', 'Z5', 16.25), ('B1', 'Z6', 17.00), ('B2', 'Z1', 17.00), ('B2', 'F1', 16.00), ('B2', 'L2', 17.00)]
for nm, cur, lk in REPL:
    hit = find(ALL[nm], 'replay', cur, lk)
    if len(hit) != 1:
        check(False, 'replay %s %.2f found once in out%s' % (cur, lk, nm))
        continue
    j = hit[0]
    st = curve(cur)['points']['%.2f' % lk]
    r = j['rec']
    cons = st['consistency']
    same = (j['n'] == st['n'] and r['Mh'] == st['Mh'] and r['Mt'] == st['Mt']
            and r['lam_s'] == st['mj']['lam_s'] and r['consistent'] == st['consistent']
            and all(r[k] == cons[k] for k in 'abcd'))
    check(same and j['status'] == st['status'], 'replay %s %.2f: n %.12f, M_t %.6f, consistent %s -- equal to the '
          'stored fit' % (cur, lk, j['n'], r['Mt'], r['consistent']))

say()
say('3. Finding M1: consistent roots inside W_exp in f_L = f cells, between grid points')
M1 = [('F3', 15.375, 'C2'), ('F4', 15.625, 'C2'), ('F5', 16.085, 'C1'), ('F6', 16.57, 'C1')]
for cur, lk, nm in M1:
    cd = curve(cur)['curve']
    check(cd['fl'] != 'zero' and abs(cd['kappa_H'] - KAPPA[cur]) < 1e-12 and abs(cd['s2'] - S2) < 1e-15
          and abs(cd['target'] - T33) < 1e-15,
          '%s stored declaration: f_L %r, kappa_H %.4g, s_min, target T_33' % (cur, cd['fl'], cd['kappa_H']))
    sc = find(ALL[nm], 'nscan', cur, lk)
    rp = find(ALL['D1'], 'replay', cur, lk)
    if len(sc) != 1 or len(rp) != 1:
        check(False, '%s %.3f: one scan job and one replay job' % (cur, lk))
        continue
    # The job records hold the job's input ('spec'), not the cell's declaration: the declaration is taken by
    # ref_engine.spec_of from msj_common.curve_spec and compared there with the stored record. What can be checked
    # here: the job asks for no other target, and (below) the outputs carry the cell's kappa_H, target and the
    # sign of the light-direction dip that only f_L = f gives.
    spec_ok = True
    for j in (sc[0], rp[0]):
        sp = j.get('spec') or {}
        if sp.get('curve') != cur or 'target' in sp or j.get('target_override') is not None:
            spec_ok = False
    check(spec_ok, '%s %.3f: both jobs name the cell and ask for no other target' % (cur, lk))
    inw = [r for r in sc[0]['roots'] if abs(r['Mt'] - MT0) <= HALF]
    check(len(inw) == 1, '%s %.3f: exactly one scan root inside W_exp' % (cur, lk))
    if not inw:
        continue
    r = inw[0]
    q = rp[0]['rec']
    check(r.get('valid') is True and r['consistent'] and all(r[k] for k in 'abcd') and r['c_light'],
          '   scan root n %.6f, M_t %.4f (%+.3f): valid, (a)-(d) true, (c) on the light direction true'
          % (r['n'], r['Mt'], r['Mt'] - MT0))
    check(abs(r['Mh'] - MH0) < 1e-3 and abs(q['Mh'] - MH0) < 1e-3, '   M_h within 1e-3 GeV of 125.20 on both routes '
          '(%.6f, %.6f)' % (r['Mh'], q['Mh']))
    check(rp[0]['status'] == 'fit' and q['consistent'] and all(q[k] for k in 'abcd') and q['c_light'],
          '   frozen fit rule: status fit, consistent, (c) on the light direction true')
    check(abs(r['n'] - rp[0]['n']) < 2e-6 and abs(r['Mt'] - q['Mt']) < 1e-3,
          '   the two routes agree: dn %.1e, dM_t %.1e GeV' % (abs(r['n'] - rp[0]['n']), abs(r['Mt'] - q['Mt'])))
    check(abs(q['target_eV'] - T33) < 1e-12 and abs(q['m_nu3_phys_eV'] - T33) < 1e-9,
          '   target and achieved m_nu3 equal T_33 = 0.0323 eV')
    phid = S2 * KAPPA[cur] - 2.0 * q['pi2R'] / q['gR_mR'] ** 2
    check(abs(phid - q['phid']) < 1e-9 and q['phid'] > 0, '   phi_d mass^2 / m_R^2 = %+.4f > 0, equal to '
          's^2 kappa_H - 2 c_pi2R/g_R^2 recomputed here' % q['phid'])
    say('   lambda_s at the matching scale %+.4f ; f(k_tr) %.4f ; f/sqrt(4 pi) %.3f'
        % (q['lam_s'], q['f_ktr'], q['f_ktr'] / 3.5449077018110318))
    others = [x for x in sc[0]['roots'] if x is not r]
    if others:
        side = 'lower-n' if r['n'] < min(x['n'] for x in others) else 'upper-n'
        say('   it is the %s root of the pair at this k (the other: n %.6f, M_t %.4f); the curve follows the upper'
            % (side, others[0]['n'], others[0]['Mt']))
    say('   the replay started from n0 = %s, supplied by the referee (not the stored n* of the neighbour)'
        % rp[0].get('n0'))

say()
say('4. Bounds on those windows from the referee\'s neighbouring points and the stored grid')


def scan_top(nm, cur, lk, target=None):
    j = find(ALL[nm], 'nscan', cur, lk, target)[0]
    return max(r['Mh'] for r in j['rows']), j['roots']


top, roots = scan_top('A2', 'F5', 16.0625)
check(top < MH0 and not roots, 'F5 16.0625: no root (largest M_h on the scan %.2f)' % top)
top, roots = scan_top('C1', 'F5', 16.095)
check(len(roots) == 2 and all(abs(r['Mt'] - MT0) > HALF for r in roots),
      'F5 16.095: two roots, both outside W_exp (%s)' % ', '.join('%.3f' % r['Mt'] for r in roots))
top, roots = scan_top('C1', 'F6', 16.58)
check(all(abs(r['Mt'] - MT0) > HALF for r in roots), 'F6 16.58: root(s) outside W_exp (%s)'
      % ', '.join('%.3f' % r['Mt'] for r in roots))
top, roots = scan_top('C2', 'F4', 15.6875)
check(len(roots) == 2 and all(abs(r['Mt'] - MT0) > HALF for r in roots),
      'F4 15.6875: two roots, both outside W_exp (%s)' % ', '.join('%.3f' % r['Mt'] for r in roots))
top, roots = scan_top('C2', 'F3', 15.4375)
check(all(abs(r['Mt'] - MT0) > HALF for r in roots), 'F3 15.4375: the one root on the scan is outside W_exp (%s)'
      % ', '.join('%.3f' % r['Mt'] for r in roots))
j3 = find(ALL['C2'], 'nscan', 'F3', 15.4375)[0]
r3 = min(j3['rows'], key=lambda x: x['n'])
say('   F3 15.4375: at the lowest scanned n (%.2f) M_h is %.2f, above 125.20, and M_t is %.3f: the lower root lies'
    % (r3['n'], r3['Mh'], r3['Mt']))
say('   below the scanned range and was not computed, so F3\'s window has no computed upper bound.')
for cur, lk in (('F3', '15.25'), ('F4', '15.50'), ('F5', '16.00'), ('F6', '16.50')):
    st = curve(cur)['points'][lk]
    check(st['status'] != 'fit', '%s stored grid point %s: status %r (no fit)' % (cur, lk, st['status']))
say('   so: F4\'s window lies inside (15.50, 15.6875), F5\'s inside (16.0625, 16.095), F6\'s inside (16.50, 16.58);')
say('       F3\'s starts above 15.25. No edge and no width is computed.')

say()
say('5. Finding S1: Z5 and Z6 off the grid')
for nm, cur, lk in (('A2', 'Z5', 16.21), ('A2', 'Z5', 16.28), ('C1', 'Z6', 16.875)):
    j = find(ALL[nm], 'nscan', cur, lk)[0]
    inw = [r for r in j['roots'] if abs(r['Mt'] - MT0) <= HALF]
    ok = len(inw) == 1 and inw[0].get('valid') is True and inw[0]['consistent'] and inw[0]['phid'] > 0 \
        and not inw[0]['c_light']
    check(ok, '%s %.3f: one consistent root in W_exp, M_t %.4f, phi_d mass^2 %+.3f, (c) light false'
          % (cur, lk, inw[0]['Mt'] if inw else float('nan'), inw[0]['phid'] if inw else float('nan')))
top, roots = scan_top('A2', 'Z5', 16.21)
say('   Z5 16.21: largest M_h on the scan %.2f GeV (the fold is just below)' % top)

say()
say('6. Finding S3: the n-corrected target at Z5 and Z6 (post hoc)')
top, roots = scan_top('C2', 'Z5', 16.25, 0.0362)
check(top < MH0 and not roots, 'Z5 16.25 with 0.0362 eV: no root (largest M_h %.2f)' % top)
top, roots = scan_top('C2', 'Z6', 17.00, 0.04)
check(top < MH0 and not roots, 'Z6 17.00 with 0.0400 eV: no root on the scanned n (largest M_h %.2f)' % top)
for cur, lk, tg in (('Z5', 16.45, 0.0362), ('Z6', 17.35, 0.04)):
    j = find(ALL['C3'], 'nscan', cur, lk, tg)[0]
    inw = [r for r in j['roots'] if abs(r['Mt'] - MT0) <= HALF]
    ok = len(inw) == 1 and inw[0].get('valid') is True and inw[0]['consistent'] and inw[0]['phid'] > 0
    check(ok, '%s %.2f with %.4f eV: consistent root in W_exp, M_t %.4f, phi_d mass^2 %+.3f'
          % (cur, lk, tg, inw[0]['Mt'] if inw else float('nan'), inw[0]['phid'] if inw else float('nan')))

say()
say('7. The census-style point (F5 at 16.25)')
j = find(ALL['C3'], 'census', 'F5', 16.25)[0]
cov = j['coverage']
check(cov['explored'] and cov['n_solved'] == cov['n_grid'] == 116 and not j['rejected'],
      'explored, 116 of 116 solved, nothing rejected')
check(len(j['roots']) == 2 and all(r['consistent'] for r in j['roots'])
      and all(abs(r['Mt'] - MT0) > KILL for r in j['roots']),
      'two consistent roots, none within the kill window: %s' % ', '.join('%.4f' % r['Mt'] for r in j['roots']))
st = curve('F5')['points']['16.25']
check(any(abs(r['Mt'] - st['Mt']) < 1e-4 for r in j['roots']), 'one of them is the curve\'s stored fit (%.4f)'
      % st['Mt'])

say()
say('8. Numbers of the write-up the referee corrects (m1, m2, m3, m5, m7) and adds (S4, S5), from the stored records')
z6 = curve('Z6')['points']['17.00']
say('   m1  Z6 miss = |172.57 - %.5f| - 0.58 = %+.4f' % (z6['Mt'], abs(MT0 - z6['Mt']) - HALF))
check(abs(abs(MT0 - z6['Mt']) - HALF + 0.0705) < 5e-5, 'm1: Z6 miss is -0.0705 (rounds to -0.070 or -0.071)')
lo, hi = [], []
for c in ('F1', 'F2', 'F3', 'F4', 'F5', 'F6'):
    ms = [p['Mt'] for p in curve(c)['points'].values() if p.get('status') == 'fit' and p.get('consistent')]
    lo.append(MT0 - max(ms))
    hi.append(MT0 - min(ms))
say('   m2  f_L = f consistent grid fits lie %.2f to %.2f GeV below 172.57;' % (min(lo), max(hi)))
say('       the closest of each curve: %s' % ', '.join('%.2f' % x for x in lo))
check(abs(min(lo) - 1.59) < 0.006 and abs(max(lo) - 3.88) < 0.006 and max(hi) > 6.0,
      'm2: closest 1.59 to 3.88; the whole set reaches beyond 6 GeV')
z1 = curve('Z1')
win = [k for k, p in z1['points'].items() if p.get('status') == 'fit' and p.get('consistent')
       and abs(p['Mt'] - MT0) <= HALF]
xl = [z1['points'][k]['mj']['PS_min_XL'] for k in win]
dip = [z1['points'][k]['mj']['PS_min_lam_light_tree'] for k in win]
rat = [z1['points'][k]['mj']['light_dip_over_XL_min'] for k in win]
efo = [z1['points'][k]['mj']['PS_min_lam_light_tree_ln_ktr_over_mu'] for k in win]
say('   S4  Z1 grid fits inside W_exp: %s' % ', '.join(sorted(win)))
say('       X_L minimum %.4f to %.4f ; light dip %.3e to %.3e' % (max(xl), min(xl), max(dip), min(dip)))
say('       ratio %.4f to %.4f ; the dip sits %.2f to %.2f e-folds below k_tr'
    % (min(rat), max(rat), min(efo), max(efo)))
check(-0.036 < min(xl) and max(xl) < -0.025 and -1.9e-4 < min(dip) and max(dip) < -1.4e-4,
      'S4: X_L minimum -0.026 to -0.035 and light dip -1.5e-4 to -1.8e-4 on B*\'s window')
allxl = []
ncl = 0
nfit = 0
for c in ('Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6'):
    cu = curve(c)
    pts = list(cu['points'].values()) + ([cu['anchor']] if isinstance(cu.get('anchor'), dict) else [])
    for p in pts:
        if p.get('status') == 'fit':
            nfit += 1
            allxl.append(p['mj']['PS_min_XL'])
            if p['consistency'].get('c_light'):
                ncl += 1
say('       all f_L = 0 fits (grid and anchor): %d ; (c) on the light direction true at %d' % (nfit, ncl))
say('       X_L minimum over them %.4f to %.4f' % (max(allxl), min(allxl)))
check(ncl == 0, 'S4: (c) on the light direction fails at every f_L = 0 fit')
for c in ('L2', 'L3', 'L1', 'V050'):
    cu = curve(c)
    fs = [(k, p['consistency']['f_ktr'], p['consistency']['d'], p['Mt'], p['mj']['lam_s'])
          for k, p in sorted(cu['points'].items()) if p.get('status') == 'fit']
    say('   S5  %s: target %.4f eV, sin^2 %.4f ; fits %d ; f(k_tr) %.2f to %.2f ; (d) fails at %d'
        % (c, cu['curve']['target'], cu['curve']['s2'], len(fs), min(f[1] for f in fs), max(f[1] for f in fs),
           sum(1 for f in fs if not f[2])))
l3 = [(k, p) for k, p in curve('L3')['points'].items() if p.get('status') == 'fit']
check(len(l3) == 1 and abs(l3[0][1]['Mt'] - MT0) <= HALF and not l3[0][1]['consistency']['d']
      and all(l3[0][1]['consistency'][k] for k in 'abc'),
      'm7: L3\'s lone fit (%s, %.3f GeV) is inside W_exp and fails (d) alone' % (l3[0][0], l3[0][1]['Mt']))
z5 = curve('Z5')['points']
say('   m5  Z5 at 17.75: M_t %.3f, consistent %s (%.3f GeV outside W_exp) ; at 18.00: %.3f, consistent %s'
    % (z5['17.75']['Mt'], z5['17.75']['consistent'], abs(z5['17.75']['Mt'] - MT0) - HALF,
       z5['18.00']['Mt'], z5['18.00']['consistent']))
check(z5['17.75']['consistent'] and 0 < abs(z5['17.75']['Mt'] - MT0) - HALF < 0.05,
      'm5: Z5\'s consistent fit at 17.75 lies less than 0.05 GeV outside W_exp')
v = curve('V050')
va = v['anchor']
vc = [k for k, p in sorted(v['points'].items()) if p.get('status') == 'fit' and p.get('consistent')]
say('   m3  V050: anchor consistent %s ; consistent grid fits from %s to %s (%d)'
    % (va.get('consistent'), vc[0], vc[-1], len(vc)))
check(bool(va.get('consistent')) and vc[-1] == '19.50', 'm3: V050 is consistent at the anchor and up to 19.50')

say()
if fails:
    say('CHECKS FAILED: %d' % len(fails))
    for f in fails:
        say('  - ' + f)
else:
    say('ALL CHECKS PASS')
with open(os.path.join(HERE, 'check_referee_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
sys.exit(1 if fails else 0)
