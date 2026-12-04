"""Scoping SQO: read-only look at the stored H_b point (Test BS stage 2) and at Test PM's finished points.
py -3.11 working/peek_hb.py > working/peek_hb_output.txt"""
import json, pathlib, sys
N = pathlib.Path(__file__).resolve().parents[2]


def show(d, pre='', depth=0, maxdepth=1):
    for k, v in d.items():
        if isinstance(v, dict) and depth < maxdepth:
            print(pre + str(k) + ':')
            show(v, pre + '  ', depth + 1, maxdepth)
        else:
            s = json.dumps(v)
            print(pre + str(k), '=', s[:200] + (' ...' if len(s) > 200 else ''))


p = N / 'benchmark_sextet_bs_2026-11-25' / 'working' / 'out' / 'S2H_H_b.json'
print('==', p.name)
show(json.load(open(p)))
out = N / 'start_map_pm_2026-11-30' / 'working' / 'out'
print('== Test PM out files:', len(list(out.glob('*.json'))))
for f in sorted(out.glob('*.json')):
    d = json.load(open(f))
    spec = d.get('spec')
    print(f.name, '| spec', spec, '| label', d.get('label'), '| M_h', d.get('Mh_dK1', d.get('M_h')),
          '| MWR', d.get('MWR_over_mR'), '| margin', d.get('margin'))
