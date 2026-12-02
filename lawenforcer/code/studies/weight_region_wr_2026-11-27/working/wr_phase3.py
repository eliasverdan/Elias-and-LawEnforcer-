"""Test WR phase 3 (PROTOCOL_WR.txt s.4): for every pair of neighbours on the merged grid (adjacent in pF at equal pS,
or adjacent in pS at equal pF, among the points run so far, H_b included) whose R-STANDING or R-FLAGS outcome
differs, the midpoint (rounded to 0.005) is added; one level; ordered by the distance to H_b. Writes
grid_phase3.json."""
import json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'


def nm(pF, pS):
    return 'f%04d_s%04d' % (round(pF * 1000), round(pS * 1000))


pts = {}
for f in OUT.glob('WR_*.json'):
    d = json.loads(f.read_text(encoding='utf-8'))
    lb = d.get('label', '')
    if lb in ('ERROR', 'NOT-RUN') or not lb:
        continue
    pts[(round(d['pF'], 4), round(d['pS'], 4))] = (lb in ('WORKS-FLAGS', 'WORKS-STANDING'), lb == 'WORKS-STANDING')
pts[(0.3, 0.9)] = (True, True)
r5 = lambda x: round(round(x / 0.005) * 0.005, 4)
new = {}
for axis in (0, 1):
    lines = {}
    for k in pts:
        lines.setdefault(k[1 - axis], []).append(k)
    for _, L in lines.items():
        L.sort(key=lambda k: k[axis])
        for a, b in zip(L, L[1:]):
            if pts[a] != pts[b]:
                m = (r5((a[0] + b[0]) / 2), r5((a[1] + b[1]) / 2))
                if m not in pts and m != a and m != b:
                    new[m] = 1
L = sorted(new, key=lambda k: ((k[0] - 0.3) / 0.1) ** 2 + ((k[1] - 0.9) / 0.35) ** 2)
out = [[nm(pF, pS), pF, pS, ['phase3']] for pF, pS in L]
(HERE / 'grid_phase3.json').write_text(json.dumps(out, indent=0), encoding='utf-8', newline='\n')
print(len(out), 'phase-3 points')
