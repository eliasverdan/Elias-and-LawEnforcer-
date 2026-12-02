"""Console summary of a driver run (dry): outcomes, timings by phase, deviations, the collect line."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import json
import os
import sys
from collections import Counter

D = str(_REPO / "code/studies/test_mj_2026-10-01/dry")
run = int(sys.argv[1])
s = json.load(open(os.path.join(D, 'msj_drive_run%d.json' % run), encoding='ascii'))
print('run %d resume_of %s exit %s result: %s' % (run, s['resume_of'], s.get('exit_code'), s['result']))
print('started %s finished %s seconds %s' % (s['started'], s['finished'], s['seconds']))
print('outcomes', Counter(j['outcome'] for j in s['jobs']))
st1 = [j for j in s['jobs'] if j['job'].startswith('curve_') and j['job'][6:] in
       ('Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6')]
s2 = [j for j in s['jobs'] if j['job'].startswith('curve_') and j not in st1]
cs = [j for j in s['jobs'] if j['job'].startswith('census_')]
for name, grp in (('stage 1', st1), ('stage 2', s2), ('census', cs)):
    if grp:
        secs = sorted(j['seconds'] for j in grp)
        print('%-8s %2d jobs ; %s s ; sum %.0f s' % (name, len(grp), [(j['job'], j['seconds'], j['outcome'])
                                                                  for j in sorted(grp, key=lambda j: j['seconds'])],
                                                     sum(secs)))
for p in s['plans']:
    print('plan', p['name'], p['path'], p['bstar'], 'stage1', p['stage1_complete'], 'jobs', len(p['jobs'] or []))
print('deviations', s['deviations'])
print('collect', json.dumps(s['collect'])[:1500])
ev = [json.loads(l) for l in open(os.path.join(D, 'msj_drive_run%d_events.jsonl' % run), encoding='ascii')]
print('events', len(ev), 'first', ev[0]['t'], 'last', ev[-1]['t'])
