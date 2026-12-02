"""r5_mdelta.py -- referee item 3: the triplet mass each absolute-band window pass needs.  For every admitted window
pass of classes H2 and H1 (GL-NR's evaluations, the record's Lambda_beta band), the largest M_Delta its P_F size
window allows, M_Delta,max = (m_R/3) sqrt(margin_hi), in units of M_WR = k m_R; compared with the moving band's floor
M_WR/3 and with GL-W's computed scalar floor (spherical-Hessian minimum 0.0595-0.0630 in units of v^2, v = w =
sqrt2 M_WR / g_R, read from glw/glw_windows.json).
No evaluation; reads search_out/ and carry_out/.  Output: r5_mdelta_run1_output.txt."""
import sys
import json
import math
import pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTE = HERE.parent.parent
GLNR = NOTE / 'glnr'
MR = 45179895474961.92
W0 = 118155675007304.02
GR = math.sqrt(2.0) * MR / W0
R_THR = 6.00e-10 / 6.12e-10


class Tee:
    def __init__(self, p):
        self.f = open(p, 'w', encoding='utf-8', newline='\n')
        self.o = sys.stdout

    def write(self, s):
        self.o.write(s)
        self.f.write(s)

    def flush(self):
        self.o.flush()
        self.f.flush()


sys.stdout = Tee(HERE / 'r5_mdelta_run1_output.txt')


def m3max(k):
    return 0.5681 * k * MR / 0.540755


def num(v):
    return float(v) if isinstance(v, str) else v


def strict(o):
    return bool(o.get('accepted') and num(o['R_lo']) >= R_THR and num(o['R_core_lo']) >= R_THR / 2 and not o['DL2']
                and o['hierarchical'] and o['Delta'] <= 10.0)


rows = []
for p in sorted((GLNR / 'search_out').glob('job_*.json')):
    jb = json.loads(p.read_text(encoding='utf-8'))
    j = jb['job']
    for e in jb['res']['exact']:
        if 'M' in e:
            rows.append((('job %d' % j['idx']), j['hist'], j['band'], 'mov', j['k'], j['ang'] == 'BF', e,
                         e['sgn'] * e['avt']))
for p in sorted((GLNR / 'carry_out').glob('*.jsonl')):
    for line in open(p, encoding='utf-8'):
        r = json.loads(line)
        if r.get('error'):
            continue
        o = r['out']
        rows.append((r['src'], r['hist'], r['band'], r['tail'], r['k'], r['bf'], o, o['vt_used']))
out = []
for src, hist, band, tail, k, bf, o, vt in rows:
    if band != 'abs' or tail != 'mov' or not strict(o) or vt <= 0:
        continue
    pf = o.get('pf') or {}
    if not pf.get('pf_consistent'):
        continue
    if not (1.14 - 1e-12 <= k <= 1.70 + 1e-12 and max(o['M']) <= m3max(k)):
        continue
    margin = pf['window_abs_vt'][1] / abs(vt)
    mdmax = (MR / 3.0) * math.sqrt(margin)
    out.append((hist, bf, k, max(o['M']), mdmax / (k * MR), src))
print('admitted window passes, absolute band (record Lambda_beta band): %d evaluations' % len(out))
for hist in ('H2', 'H1'):
    s = [x for x in out if x[0] == hist]
    if not s:
        continue
    lo = min(s, key=lambda x: x[4])
    hi = max(s, key=lambda x: x[4])
    print('  %s: largest allowed M_Delta / M_WR over its window passes: %.4f-%.4f (max at %s k %.2f M_3 %.3e bf %s)'
          % (hist, lo[4], hi[4], hi[5], hi[2], hi[3], hi[1]))
    print('      best fit only: %s' % ', '.join('%.4f (k %.2f)' % (x[4], x[2]) for x in s if x[1]))
print('  moving band floor M_WR/3 = 0.3333 ; every window pass needs M_Delta below it: %s'
      % all(x[4] < 1.0 / 3.0 for x in out))
GLW = json.loads((NOTE / 'glw' / 'glw_windows.json').read_text(encoding='utf-8'))
sph = []
vr = []
for r in GLW['rows']:
    for pt in ('pt_LO', 'pt_Lc', 'pt_HI'):
        q = r['window'].get(pt)
        if q and 'sph_min' in q:
            sph.append(q['sph_min'])
            vr.append(q['v'] / q['MWR'])
s0, s1 = min(sph), max(sph)
print('GL-W window points: spherical-Hessian minimum %.4f-%.4f (units of v^2), v/M_WR %.4f-%.4f (sqrt2/g_R = %.4f)'
      % (s0, s1, min(vr), max(vr), math.sqrt(2) / GR))
print('  -> lightest non-scalon scalar M_min/M_WR = sqrt(sph) v/M_WR = %.3f-%.3f (ESTIMATE: tree level at mu*, '
      'canonical real fields, the declared light-doublet mass aside)' % (math.sqrt(s0) * min(vr), math.sqrt(s1) * max(vr)))
