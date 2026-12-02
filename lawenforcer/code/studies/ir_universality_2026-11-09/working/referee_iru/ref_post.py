"""Referee: post-processing of ref_cert_*.json and ref_fair_*.json (no heavy computation)."""
import sys, json, re, glob, collections, math
sys.dont_write_bytecode = True
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
def canon(s):
    """signature with vanishing blocks' ranks set to 0 and the parity images R <-> L identified."""
    s = re.sub(r'([RL])\d+z', r'\g<1>0z', s)
    m = re.match(r'R(\w+?)_L(\w+?)_P(\d)_s(\d+)', s)
    a, b = sorted([m.group(1), m.group(2)], reverse=True)
    return f'{{{a},{b}}}_P{m.group(3)}_s{m.group(4)}'
for f in sorted(glob.glob('ref_cert_*.json')):
    D = json.load(open(f)); n = len(D)
    agree = sum(canon(o.get('cert_sig', 'R0z_L0z_P0_s0')) == canon(o['recorded'][1]) for o in D)
    rat = [o['ratio_xD5_xexit'] for o in D if o['ratio_xD5_xexit'] is not None]
    print(f, 'n', n, '| certified not-D5', sum(o['certified_not_D5'] for o in D), '| signature agrees with the record up to parity image and z-ranks', agree,
          '| early probes negative', sum(o['early_negative'] for o in D))
    print('    x_D5/x_exit over the starts where D5 crosses within 40 x_exit: n %d, min %.3f, median %.2f; no D5 crossing within 40 x_exit: %d' % (
        len(rat), min(rat), float(np.median(rat)), n - len(rat)))
    for o in D:
        if canon(o.get('cert_sig', 'R0z_L0z_P0_s0')) != canon(o['recorded'][1]):
            print('    differs: #%d recorded %s, referee at %.3f x_exit %s (V %.2e)' % (o['i'], o['recorded'][1], o['cert_fac'], o.get('cert_sig'), o['cert_V']))
    print('    recorded signatures, parity images merged:', dict(collections.Counter(canon(o['recorded'][1]) for o in D).most_common()))
for f in sorted(glob.glob('ref_fair_*.json')):
    D = json.load(open(f)); n = len(D)
    cls = collections.Counter(o['cls'] for o in D)
    sig = collections.Counter(canon(o['sig_found']) for o in D if o['cls'] == 'not-D5')
    xs = [o['x_D5'] for o in D if o['cls'] == 'D5-first']
    print(f, 'n', n, dict(cls), '| D5-first at x_D5:', [round(x, 4) for x in xs], '| not-D5 directions:', dict(sig.most_common(5)),
          '| |c0| %.3g-%.3g' % (min(o['cnorm0'] for o in D), max(o['cnorm0'] for o in D)))
