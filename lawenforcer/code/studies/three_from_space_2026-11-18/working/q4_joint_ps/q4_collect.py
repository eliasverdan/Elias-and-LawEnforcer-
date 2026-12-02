# Q4: collect the null distributions and (if present) the real-data values and ranks. Run: py -3.11 q4_collect.py [nullonly]
import sys, os, glob, json, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); nullonly = len(sys.argv) > 1
for case in ('b', 'd', 'b2', 'a'):
    for scale in ('2e16GeV', 'M_Z'):
        v = []
        for f in sorted(glob.glob(os.path.join(here, 'null', f'null_{case}_{scale}_*.txt'))):
            v += [float(l.split()[1]) for l in open(f) if l.startswith('FAKE')]
        if not v: continue
        v = np.sort(v); n = len(v)
        print(f'NULL {case} at {scale}: {n} fake sets. chi^2_min quantiles: min {v[0]:.2f}, 10% {np.quantile(v, .1):.1f}, 25% {np.quantile(v, .25):.1f}, median {np.median(v):.1f}, 75% {np.quantile(v, .75):.1f}, max {v[-1]:.0f}')
        print(f'     below 1: {(v < 1).sum()} ({100 * (v < 1).mean():.0f}%)   below 4: {(v < 4).sum()} ({100 * (v < 4).mean():.0f}%)   below 10: {(v < 10).sum()} ({100 * (v < 10).mean():.0f}%)   below 30: {(v < 30).sum()} ({100 * (v < 30).mean():.0f}%)')
        print('     sorted:', np.array2string(v, precision=1, max_line_width=115, suppress_small=True).replace('\n', '\n            '))
        p = os.path.join(here, 'out', f'best_{case}_{scale}.json')
        if os.path.exists(p) and not nullonly:
            b = json.load(open(p)); c1, c = b['chi2_same_code'], b['chi2']
            print(f'     REAL DATA, same code: {c1:.3f} -> rank {(v < c1).sum() + 1} of {n + 1} (fake sets fitted better: {(v < c1).sum()}, {100 * (v < c1).mean():.0f}%);  best effort {c:.3f} (fake sets below it: {(v < c).sum()})')
if not nullonly:
    print('\nBEST VALUES (out/best_*.json):')
    for f in sorted(glob.glob(os.path.join(here, 'out', 'best_*.json'))):
        b = json.load(open(f)); print(f"  {b['case']:4s} {b['scale']:8s} same-code {b['chi2_same_code']:10.4f}   best effort {b['chi2']:10.4f}")
