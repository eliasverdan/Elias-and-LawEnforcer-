# Check M-J-FW: the main session's check of the referee's findings (12 November 2026). Standard library only.
# It reads the referee's job records (referee_fw/out*.jsonl) and the check's own records; it recomputes no solution.
# Usage: python -I check_referee_fw.py   -> check_referee_fw_output.txt
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, 'referee_fw')
MT0, HALF, MH0 = 172.57, 0.58, 125.20
E_HI, E_LO = MT0 + HALF, MT0 - HALF
T33 = 0.03230876735219541
KAP = {'F1': 0.128, 'F2': 1.0 / 3.0, 'F3': 1.0, 'F4': 3.0, 'F5': 7.9, 'F6': 15.8}
lines, fails = [], []


def say(s=''):
    lines.append(s)
    print(s)


def check(ok, what):
    say('  [%s] %s' % ('ok' if ok else 'FAIL', what))
    if not ok:
        fails.append(what)


def load(path):
    out = []
    with open(path, encoding='ascii') as fh:
        for line in fh:
            if line.strip():
                out.append(json.loads(line))
    return out


def mine():
    out = {}
    for f in ('out_A.jsonl', 'out_B.jsonl'):
        for d in load(os.path.join(HERE, f)):
            if d.get('job') == 'trace':
                out[(d['cell'], d['mode'])] = d
    for d in load(os.path.join(HERE, 'out_C_deviation.jsonl')):
        if d.get('job') == 'trace':
            out[('F3D1', d['mode'])] = d
    return out


def edge(roots, val):
    """log10 k at M_t = val by linear interpolation between neighbouring roots sorted by n."""
    r = sorted(roots, key=lambda s: s['n'])
    for a, b in zip(r[:-1], r[1:]):
        if (a['Mt'] - val) * (b['Mt'] - val) <= 0 and a['Mt'] != b['Mt']:
            t = (val - a['Mt']) / (b['Mt'] - a['Mt'])
            return a['lk'] + t * (b['lk'] - a['lk']), a['n'] + t * (b['n'] - a['n'])
    return None


M = mine()
R = {nm: load(os.path.join(REF, 'out%s.jsonl' % nm)) for nm in 'ABCDEFGH'}

say('1. The referee\'s lanes: integrity headers, no fallback start')
for nm, js in R.items():
    h = js[0]
    it = h['integrity']
    ok = (all(it[k] for k in ('msj_common.py', 'msj_run.py', 'prefix', 'pins', 'inputs', 'rebindings_ok'))
          and not any(bool(v) for v in it['switches'].values()) and all(v == '1' for v in it['threads'].values())
          and it['content'] == 'LRT+S')
    check(ok, 'out%s.jsonl: frozen modules, prefix, pins, inputs, rebindings, switches unset, threads 1 ; '
              'fallback "%s"' % (nm, h.get('fallback')))

say()
say('2. Q2: the referee\'s five recomputed samples against this check\'s (root in n at fixed k_tr and target)')
PAIRS = [('F5', 'T33n', 1.19), ('F5', 'T33', 1.065759), ('F4', 'T33n', 0.76), ('F6', 'T33n', 1.51),
         ('F3D1', 'T33', 0.74)]
scans = [d for d in R['A'] if d.get('job') == 'nscan']
for (cell, mode, n), d in zip(PAIRS, scans):
    s = min([x for x in M[(cell, mode)]['samples'] if x.get('ok')], key=lambda x: abs(x['n'] - n))
    r = d['roots'][0]
    check(d['cell'] == cell.replace('D1', '') and abs(d['lk'] - s['lk']) < 1e-9 and abs(d['target'] - s['target_eV'])
          < 1e-12 and abs(r['n'] - s['n']) < 1e-6 and abs(r['Mt'] - s['Mt']) < 1e-4 and abs(r['lam_s'] - s['lam_s'])
          < 1e-6 and r['valid'] and r['consistent'] and r['c_light'],
          '%s %s n %.4f: the referee\'s root differs by %.1e in n, %.1e GeV in M_t, %.1e in lambda_s'
          % (cell, mode, s['n'], abs(r['n'] - s['n']), abs(r['Mt'] - s['Mt']), abs(r['lam_s'] - s['lam_s'])))

say()
say('3. Finding M1, from this check\'s OWN records (mode T33)')
f2 = M[('F2', 'T33')]
g2 = sorted([s for s in f2['samples'] if s.get('ok')], key=lambda s: s['n'])
fold2 = min(g2, key=lambda s: s['lk'])
check(g2[0]['lk'] > fold2['lk'] and g2[0]['n'] < fold2['n'],
      'F2: the lowest-n solved sample (n %.2f, log10 k %.4f) lies ABOVE the fold (%.4f at n %.4f): k_tr is rising '
      'again' % (g2[0]['n'], g2[0]['lk'], fold2['lk'], fold2['n']))
bad2 = [s for s in f2['samples'] if not s.get('ok')]
allpos = all(v > 0 for s in bad2 for (_, v) in s['evals'])
rng = [v for s in bad2 for (_, v) in s['evals']]
check(len(bad2) == 2 and allpos, 'F2: at its two failed samples M_h - 125.20 is positive at every k_tr tried '
      '(%+.2f to %+.2f GeV, %d evaluations): the driver stepped down in k_tr with no root below'
      % (min(rng), max(rng), len(rng)))
f1 = M[('F1', 'T33')]
g1 = sorted([s for s in f1['samples'] if s.get('ok')], key=lambda s: s['n'])
check(g1[0]['lam_s'] < 0 and g1[0]['Mt'] < g1[1]['Mt'] and not g1[0]['d'],
      'F1: the lowest-n solved sample (n %.2f) has lambda_s %+.5f < 0 and M_t %.3f below its neighbour\'s %.3f'
      % (g1[0]['n'], g1[0]['lam_s'], g1[0]['Mt'], g1[1]['Mt']))
coll = json.load(open(os.path.join(HERE, 'collect.json')))['results']
check(coll['F1:T33']['Mt_monotonic_in_n'] is False and coll['F2:T33']['Mt_monotonic_in_n'] is True,
      'collect.json: Mt_monotonic_in_n is False for F1 mode T33 (the collector had computed it; R3 did not use it)')
others = [k for k, r in coll.items() if r.get('Mt_monotonic_in_n') is False and k != 'F1:T33']
neg = [(k, s['n']) for k, d in M.items() for s in d['samples'] if s.get('ok') and s['lam_s'] <= 0]
check(not others and neg == [(('F1', 'T33'), g1[0]['n'])],
      'no other frozen trace is non-monotonic, and no other solved sample of any trace has lambda_s <= 0')

say()
say('4. Finding M1, the referee\'s roots for F2 and F1 with the frozen target, lambda_s > 0')
res = {}
for cell, nm in (('F2', 'B'), ('F1', 'D')):
    roots = [r for d in R[nm] if d.get('job') == 'ktrace' and d.get('cell') == cell for r in d['roots']]
    roots = sorted(roots, key=lambda r: r['n'])
    okall = all(abs(r['Mh'] - MH0) < 1e-3 and r['valid'] and r['consistent'] and all(r[k] for k in 'abcd')
                and r['c_light'] and r['lam_s'] > 0 and r['fl'] == 'f' and abs(r['kappa_H'] - KAP[cell]) < 1e-12
                and abs(r['target_eV'] - T33) < 1e-12 and abs(r['m_nu3_phys_eV'] / T33 - 1) < 1e-6 for r in roots)
    check(okall, '%s: %d roots, n %.3f-%.3f: M_h on target, valid, (a)-(d), (c) on the light direction, lambda_s > 0, '
          'the cell\'s kappa_H, f_L and target' % (cell, len(roots), roots[0]['n'], roots[-1]['n']))
    ins = [r for r in roots if abs(r['Mt'] - MT0) <= HALF]
    mono = all(b['Mt'] < a['Mt'] for a, b in zip(roots[:-1], roots[1:]))
    hi, lo = edge(roots, E_HI), edge(roots, E_LO)
    check(len(ins) >= 3 and mono and hi is not None and lo is not None,
          '%s: %d roots inside the M_t window (n %.2f-%.2f); M_t falls monotonically with n; both M_t edges bracketed'
          % (cell, len(ins), ins[0]['n'], ins[-1]['n']))
    w = abs(hi[0] - lo[0])
    res[cell] = dict(lo=min(hi[0], lo[0]), hi=max(hi[0], lo[0]), w=w,
                     lam=(min(r['lam_s'] for r in ins), max(r['lam_s'] for r in ins)),
                     phid=(min(r['phid'] for r in ins), max(r['phid'] for r in ins)),
                     above=(min(r['lk'] - r['log10_Lambda'] for r in ins), max(r['lk'] - r['log10_Lambda'] for r in ins)))
    say('      edge to edge (linear interpolation, this script): log10 k %.3f-%.3f, %.3f decades (%.0f %% in k_tr)'
        % (res[cell]['lo'], res[cell]['hi'], w, 100 * (10 ** w - 1)))
    say('      inside: lambda_s %+.6f to %+.6f ; phi_d mass^2 %+.4f to %+.4f ; %.2f to %.2f decades above Lambda'
        % (res[cell]['lam'] + res[cell]['phid'] + res[cell]['above']))
    check(res[cell]['phid'][1] < 0 and res[cell]['lam'][1] < 2e-4,
          '%s: the doublet ordering is outside the declared potential (phi_d mass^2 < 0) and lambda_s < 2e-4'
          % cell)
check(abs(res['F2']['w'] - 0.142) < 0.002 and abs(res['F1']['w'] - 0.144) < 0.002,
      'widths as the referee reports: F2 0.142, F1 0.144 decades')
for cell, d in zip(('F2', 'F1'), [d for d in R['H'] if d.get('job') == 'nscan']):
    r = d['roots'][0]
    kroot = min([x for nm in 'BD' for j in R[nm] if j.get('job') == 'ktrace' and j.get('cell') == cell
                 for x in j['roots']], key=lambda x: abs(x['n'] - r['n']))
    check(d['cell'] == cell and abs(r['n'] - kroot['n']) < 2e-6 and abs(r['Mt'] - kroot['Mt']) < 1e-4
          and abs(d['lk'] - kroot['lk']) < 1e-5 and r['valid'] and r['consistent'],
          '%s second route (root in n at fixed k_tr = 10^%.5f): n %.6f, M_t %.4f -- the k-route root to %.1e in n'
          % (cell, d['lk'], r['n'], r['Mt'], abs(r['n'] - kroot['n'])))
# the check's own lambda_s > 0 samples continue smoothly into the referee's roots
for cell, nm in (('F2', 'B'), ('F1', 'D')):
    roots = sorted([r for d in R[nm] if d.get('job') == 'ktrace' and d.get('cell') == cell for r in d['roots']],
                   key=lambda r: r['n'])
    own = sorted([s for s in M[(cell, 'T33')]['samples'] if s.get('ok') and s['lam_s'] > 0], key=lambda s: s['n'])
    joined = sorted(roots + own, key=lambda s: s['n'])
    check(all(b['Mt'] < a['Mt'] for a, b in zip(joined[:-1], joined[1:])),
          '%s: this check\'s lambda_s > 0 samples and the referee\'s roots together are monotonic in M_t (%d points)'
          % (cell, len(joined)))

say()
say('5. Finding S1: F5 at the fixed target T_33(1.19) (the referee\'s lane E)')
roots = sorted([r for d in R['E'] if d.get('job') == 'ktrace' for r in d['roots']], key=lambda r: r['n'])
tg = set(round(r['target_eV'], 12) for r in roots)
okE = all(r['valid'] and r['consistent'] and abs(r['Mh'] - MH0) < 1e-3 for r in roots) and len(tg) == 1
hi, lo = edge(roots, E_HI), edge(roots, E_LO)
kmin = min(r['lk'] for r in roots)
nmin = min(roots, key=lambda r: r['lk'])['n']
inside_fold = hi[1] < nmin < lo[1]
w = max(hi[0], lo[0]) - kmin
check(okE and inside_fold and 0.006 < w < 0.009,
      '%d roots at the one target %.6f eV, all valid and consistent ; lowest k_tr %.5f at n %.2f, between the M_t '
      'edges (n %.3f, %.3f): a fold inside the window' % (len(roots), list(tg)[0], kmin, nmin, hi[1], lo[1]))
say('      window at this fixed target: log10 k %.4f to %.4f = %.4f decades (%.1f %% in k_tr)'
    % (kmin, max(hi[0], lo[0]), w, 100 * (10 ** w - 1)))
s119 = min([x for x in M[('F5', 'T33n')]['samples'] if x.get('ok')], key=lambda x: abs(x['n'] - 1.19))
check(abs(s119['target_eV'] - list(tg)[0]) < 1e-9 and abs(s119['lk'] - kmin) < 5e-4,
      'the T33n sample at n = 1.19 has this target and sits %.4f decades from that fold' % abs(s119['lk'] - kmin))
f5 = coll['F5:T33']['fold']
slope = (kmin - f5['lk']) / (list(tg)[0] - T33)
say('      the fold moves from %.4f (0.03231 eV) to %.4f (%.5f eV): %.0f decades per eV ; times the %.4f eV that '
    % (f5['lk'], kmin, list(tg)[0], slope, coll['F5:T33n']['target_eV'][1] - coll['F5:T33n']['target_eV'][0]))
say('      T_33(n) changes across the inside samples of F5\'s T33n window = %.3f decades (their inside width %.3f)'
    % (slope * (coll['F5:T33n']['target_eV'][1] - coll['F5:T33n']['target_eV'][0]), coll['F5:T33n']['width_inner']))

say()
say('6. Finding S3: F5 with the target n x T_33 (lane F)')
roots = sorted([r for d in R['F'] if d.get('job') == 'ktrace' for r in d['roots']], key=lambda r: r['n'])
okF = all(abs(r['target_eV'] - r['n'] * T33) < 1e-9 and r['valid'] and r['consistent'] and r['c_light']
          and r['phid'] > 0 for r in roots)
ins = [r for r in roots if abs(r['Mt'] - MT0) <= HALF]
check(okF and len(ins) >= 10 and ins[-1] is roots[-1],
      '%d roots, target = n x T_33 at each, valid, consistent, (c) light, phi_d > 0 ; %d inside the window, from '
      'log10 k %.3f to %.3f (%.2f decades), and the last root traced is still inside (M_t %.3f)'
      % (len(roots), len(ins), ins[0]['lk'], ins[-1]['lk'], ins[-1]['lk'] - ins[0]['lk'], ins[-1]['Mt']))

say()
say('7. Finding S4: the F3 jump (lane C)')
jumps = [d for d in R['C'] if d.get('job') == 'jump']
check('error' in jumps[0]['row'] and jumps[0]['fallback'] is False, 'the jump with no fallback: no solution')
r1, r2 = jumps[1]['row'], jumps[2]['row']
check(jumps[1]['fallback'] is True and abs(r1['Mh'] - 148.427) < 1e-3 and r1['lam_s'] < 0 and not r1['d']
      and max(abs(x) for x in r1['res']) < 1e-12,
      'the jump with the fallback: M_h %.3f, lambda_s %+.6f, (d) false, max residual %.1e -- a solution'
      % (r1['Mh'], r1['lam_s'], max(abs(x) for x in r1['res'])))
check(abs(r2['Mh'] - 125.0138) < 1e-3 and r2['lam_s'] > 0, 'by continuation: M_h %.4f, lambda_s %+.6f'
      % (r2['Mh'], r2['lam_s']))
du = [abs(a - b) / abs(b) for a, b in zip(r1['u'], r2['u'])]
say('      relative differences of the six unknowns: %s' % ', '.join('%.1e' % x for x in du))
st = [s for s in M[('F3', 'T33')]['samples']][0]
check(abs(st['evals'][0][1] + MH0 - r1['Mh']) < 1e-3,
      'the frozen F3 start\'s first evaluation (M_h %.3f at 10^15.375) is this lambda_s < 0 solution'
      % (st['evals'][0][1] + MH0))

say()
say('8. S5 and the minor findings, from this check\'s records')
sl = [k for k, r in coll.items() if r.get('label') == 'WINDOW' and r.get('sliver')]
check(not sl and abs(coll['F5:T33']['width_outer'] - 0.0101) < 5e-5,
      'S5: no window has sliver = true in collect.json ; F5 mode T33 outer bound %.4f' % coll['F5:T33']['width_outer'])
lam = [d['log10_Lambda'] for nm in 'BD' for j in R[nm] for d in (j.get('rows') or []) if 'log10_Lambda' in d]
say('   m1  the fitted Lambda at the referee\'s F1, F2 path samples: 10^%.3f to 10^%.3f' % (min(lam), max(lam)))
far = []
for k, d in M.items():
    for s in d['samples']:
        if s.get('ok') and s['role'] in ('edge_hi', 'edge_lo'):
            dist = abs(s['Mt'] - (E_HI if s['role'] == 'edge_hi' else E_LO))
            if dist > 0.002:
                far.append('%s %s %s %.4f' % (k[0], k[1], s['role'], dist))
check(len(far) == 2, 'm2: edge samples farther than 0.002 GeV from their edge: %s' % '; '.join(far))
for key in (('F3D1', 'T33'), ('F4', 'T33'), ('F5', 'T33'), ('F6', 'T33'), ('F4', 'T33n'), ('F5', 'T33n'),
            ('F6', 'T33n')):
    g = sorted([s for s in M[key]['samples'] if s.get('ok')], key=lambda s: s['n'])
    e = [s for s in g if s['role'] in ('edge_hi', 'edge_lo')]
    seg = [s for s in g if min(x['n'] for x in e) - 1e-9 <= s['n'] <= max(x['n'] for x in e) + 1e-9]
    say('   m4  %s %-4s edge to edge: lambda_s %+.4f to %+.4f ; phi_d mass^2 %+.3f to %+.3f'
        % (key[0], key[1], min(s['lam_s'] for s in seg), max(s['lam_s'] for s in seg),
           min(s['phid'] for s in seg), max(s['phid'] for s in seg)))
dis = []
for c in ('F4', 'F5', 'F6'):
    a, b = coll[c + ':T33']['lk_outer'], coll[c + ':T33n']['lk_outer']
    dis.append(a[1] < b[0] or b[1] < a[0])
check(all(dis), 'm6: the T33 and T33n windows of F4, F5 and F6 are disjoint in k_tr (outer bounds)')
last = {}
for c in ('F1', 'F2'):
    g = sorted([s for s in M[(c, 'T33n')]['samples'] if s.get('ok')], key=lambda s: s['n'])
    last[c] = g[0]
say('   M1(g)  mode T33n, lowest-n samples: F1 log10 k %.4f lambda_s %+.4f ; F2 %.4f %+.4f (Lambda about 15.08)'
    % (last['F1']['lk'], last['F1']['lam_s'], last['F2']['lk'], last['F2']['lam_s']))

say()
say('ALL CHECKS PASS' if not fails else 'CHECKS FAILED: %d' % len(fails))
for f in fails:
    say('  - ' + f)
import textwrap
wrapped = []
for ln in lines:
    wrapped.extend(textwrap.wrap(ln, 118, subsequent_indent='        ') if len(ln) > 118 else [ln])
with open(os.path.join(HERE, 'check_referee_fw_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(wrapped) + '\n')
sys.exit(1 if fails else 0)
