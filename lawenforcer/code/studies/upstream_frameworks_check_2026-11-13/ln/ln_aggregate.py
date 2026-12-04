"""Check LN: ranges of dL/L0 (per cent) over the points, from ln_step2_output.json and ln_step2b_output.json.
Usage: python -E ln_aggregate.py > ln_aggregate_run<N>_output.txt"""
import json, collections
for f in ('ln_step2_output.json', 'ln_step2b_output.json'):
    d = json.load(open(f))
    agg = collections.defaultdict(list); none = collections.defaultdict(int)
    for r in d:
        for x in r['runs']:
            k = x['label'].split(' at Lambda_b')[0]
            if x.get('L') is not None:
                agg[k].append(x['pct'])
            else:
                none[k] += 1
    for k, v in agg.items():
        print(f, '|', k, '| %+.2f to %+.2f %% (%d points; no method-1 point at %d)' % (min(v), max(v), len(v), none[k]))
