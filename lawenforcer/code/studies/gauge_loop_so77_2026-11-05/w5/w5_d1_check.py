"""W5 deviation D1 check: run 2's S1 values (C1 and C2) must equal run 1's (w5_window_run1_partial_output.json) to 1e-9."""
import sys, json, pathlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
r1 = json.load(open(HERE / 'w5_window_run1_partial_output.json')); r2 = json.load(open(HERE / 'w5_window_output.json'))
worst = 0.0; n = 0
for k, v in r1['C1'].items():
    if not k.startswith('S1|'):
        continue
    for src, a, b in (('C1', v['MWR'], r2['C1'][k]['MWR']), ('C2', r1['C2'][k]['V2L'], r2['C2'][k]['V2L'])):
        assert (a is None) == (b is None), (k, src)
        if a is None:
            continue
        for mu in a:
            worst = max(worst, abs(b[mu] / a[mu] - 1)); n += 1
print(f'D1 check: {n} S1 values compared; largest relative difference {worst:.2e}; pass: {worst <= 1e-9}')
