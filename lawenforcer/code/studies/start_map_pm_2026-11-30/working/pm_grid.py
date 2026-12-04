"""Test PM: the point list (PROTOCOL_PM.txt s.4). Writes grid_pm.json: [name, [lambda_N, pF, pS, sAF, sAS, sFS], tags].
Order: the control point, then the scans interleaved from the centre out, so an early stop leaves every scan covered."""
import json, pathlib, hashlib
HERE = pathlib.Path(__file__).resolve().parent


def nm(s):
    return 'L%04d_f%04d_s%04d_p%04d_%04d_%04d' % tuple(round(1000 * q) for q in s)


pts = []
pts.append([(1.0, 0.3, 1.0, 1, 1, 1), ['control: the tie, compare with WR_f0300_s1000.json']])
scan = {}
# A: lambda_N at fixed ratios pF/lambda_N = 0.3, pS/lambda_N = 0.9 (H_b's)
scan['A lambda_N, ratios held'] = [(L, 0.3 * L, 0.9 * L, 1, 1, 1) for L in (0.7, 1.4, 0.5, 2.0, 0.3, 3.0)]
# B: lambda_N at fixed absolute pF = 0.3, pS = 0.9
scan['B lambda_N, pF and pS held'] = [(L, 0.3, 0.9, 1, 1, 1) for L in (0.7, 1.4, 0.5, 2.0)]
# C, D, E: one portal at a time; F: the three together
vals = (0.95, 1.05, 0.9, 1.1, 0.8, 1.2)
scan['C portal sAF (triplets-bidoublet)'] = [(1.0, 0.3, 0.9, v, 1, 1) for v in vals]
scan['D portal sAS (triplets-Sigma)'] = [(1.0, 0.3, 0.9, 1, v, 1) for v in vals]
scan['E portal sFS (bidoublet-Sigma)'] = [(1.0, 0.3, 0.9, 1, 1, v) for v in vals]
scan['F common portal'] = [(1.0, 0.3, 0.9, v, v, v) for v in vals]
for i in range(6):
    for tag, L in scan.items():
        if i < len(L):
            pts.append([L[i], [tag]])
out = [[nm(s), [float(q) for q in s], t] for s, t in pts]
assert len({o[0] for o in out}) == len(out)
(HERE / 'grid_pm.json').write_text(json.dumps(out, indent=0), encoding='utf-8', newline='\n')
print('grid_pm.json', len(out), hashlib.sha256((HERE / 'grid_pm.json').read_bytes()).hexdigest())
