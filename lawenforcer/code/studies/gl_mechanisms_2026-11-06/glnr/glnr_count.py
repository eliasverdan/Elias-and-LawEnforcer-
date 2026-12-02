"""glnr_count.py -- GL-NR pre-freeze read-out of the record (no evaluation, no decisive quantity): counts of the
recorded exact points that could enter the carry-over, by source, sign of vt, M_3 and R_hi; and GL-N's light-pass
counts with this library's reading.  Output: glnr_count_run<N>_output.txt."""
import sys
sys.dont_write_bytecode = True
import glnr_lib as L

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.GLNR / ('glnr_count_run%d_output.txt' % run))
B, np = L.B, L.np
R3 = B.R_THR / 3


def rows():
    run1 = L.load_json('bau_run_run1.json')
    for card, rec in run1['cards'].items():
        name, hist = card.split('|')
        bf = 'V3' not in name
        if not name.startswith('T0-P') and not name.startswith('V3 delta,s23 free T0-P'):
            continue
        for e in rec['exact']:
            yield 'BAU run1 ' + card, hist, bf, L.numeric(e), False
    edge = L.load_json('bau_edge_run_run1.json')
    for part in ('e1', 'e2'):
        for key, rec in edge.get(part, {}).items():
            if not isinstance(rec, dict) or 'exact' not in rec:
                continue
            hist = key.split('|')[-1]
            for e in rec['exact']:
                yield 'BAU-E %s %s' % (part, key), hist[:2], True, L.numeric(e), False
    sign = L.load_json('bau_sign_run_run1.json')
    for job, rec in sign['jobs'].items():
        name, hist = job.split('|')
        bf = not name.startswith('V3') and not name.startswith('V4')
        if name.startswith('V4'):
            continue
        for e in rec['exact']:
            yield 'BAU-S ' + job, hist, bf, L.numeric(e), True
    for jb in L.bau_d_jobs():
        tag = 'BAU-D %d|D%d M%d|%s' % (jb['stage'], jb['j'], jb['k'], jb['history'])
        for e in jb['res']['exact']:
            yield tag, jb['history'], False, L.numeric(e), True
        for e in jb.get('evals') or []:
            if isinstance(e, dict) and 'R_lo' in e:
                yield tag + ' eval', jb['history'], False, L.numeric(e), True


tot = {}
light_adm = []
cand = {}
for src, hist, bf, e, pfrule in rows():
    key = src.split(' ')[0] + ' ' + src.split(' ')[1]
    if not e.get('accepted') or 'M' not in e:
        continue
    M3 = max(e['M'])
    vt = L.vt_of(e)
    t = tot.setdefault(key, [0, 0, 0, 0])
    t[0] += 1
    if vt > 0 and M3 <= 1.2e14:
        t[1] += 1
        if e.get('R_hi', -1) >= R3:
            t[2] += 1
            cand.setdefault((round(e['ml'], 15), round(vt, 22), round(e['delta'], 12), round(e['s23'], 12),
                             round(e['rho'], 12), round(e['sigma'], 12), round(e['rhoL'], 12), round(e['sigmaL'], 12),
                             int(e['cls'])), []).append((src, hist, bf, M3))
    if L.is_strict(e) and vt > 0 and (e.get('pf') or {}).get('pf_consistent') and M3 < 8.2e13:
        light_adm.append((M3, src, hist, bf, e['R_lo'], np.degrees(e['delta']), e['s23']))
        t[3] += 1
print('source                  accepted | vt>0 & M3<=1.2e14 | ... & R_hi>=R_thr/3 | admitted strict M3<8.2e13')
for k, t in sorted(tot.items()):
    print('  %-22s %8d %10d %10d %6d' % (k, *t))
print('distinct candidate points (vt>0, M3<=1.2e14, R_hi>=R_thr/3, accepted), deduplicated by parameters: %d'
      % len(cand))
nb = sum(1 for v in cand.values() if any(x[2] for x in v))
print('   of which recorded at the best-fit angles: %d' % nb)
light_adm.sort()
print('admitted strict passes with M_3 < 8.2e13 (vt > 0, P_F-consistent, own history): %d' % len(light_adm))
for x in light_adm:
    print('   M3 %.4e  %-28s %s  best-fit %s  R_lo %.3f  delta %.1f deg  s23 %.3f' % x)
print('done %s' % L.utc())
