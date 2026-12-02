"""Referee check r1 (no engine): protocol compliance and every label from the stored files.

- the frozen prefix's sha256 against the pin in bd_common.py and the witness; the code at the freeze; the diffs;
- file times (mtime) of the protocol, scripts, logs and result files, for the order of P1/P2's definition and runs;
- every case-(a) and case-(b) reason code re-derived from bd_run1.json in the frozen order (A6, B3-B6), with the
  arena's n_bad recomputed from its rows, the Hessian counts from the stored eigenvalues, the radial GW conditions;
- the D7b and PHI0 intervals, the bisection rule (2.5e-3) and the decision rules;
- the part-1 JSON and the after-part-2 JSON against the final store;
- P1's labels from its rows; P2's scan and bisection logic and m_glob.
Usage: python r1_protocol.py > r1_protocol_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import re
import json
import glob
import time
import hashlib
import pathlib

W = pathlib.Path(__file__).resolve().parents[1]
SCR = pathlib.Path(str(_REPO / "scratch"))
FAIL = []


def chk(name, ok, detail=''):
    print(('[OK]   ' if ok else '[FAIL] ') + name + (' | ' + str(detail) if detail else ''))
    if not ok:
        FAIL.append(name)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def mt(p):
    return time.strftime('%H:%M:%S', time.localtime(os.path.getmtime(p)))


print('=== 1. hashes ===')
b = (W/'BD_FROZEN.txt').read_bytes()
mk = b'\n=== END OF FROZEN PREFIX ===\n'
j = b.index(mk) + len(mk)
print('marker occurrences:', b.count(b'=== END OF FROZEN PREFIX ==='), '; prefix bytes', j, '; file bytes', len(b),
      '; CR bytes', b.count(b'\r'))
ps = hashlib.sha256(b[:j]).hexdigest()
pin = re.search(r"PREFIX_SHA = '([0-9a-f]+)'", (W/'bd_common.py').read_text(encoding='utf-8')).group(1)
wit = (SCR/'vacuum_gw_bidoublet_FREEZE_WITNESS.txt').read_text(encoding='utf-8')
wsha = re.search(r'sha256 ([0-9a-f]+)', wit).group(1)
wbytes = int(re.search(r'bytes 0\.\.(\d+)', wit).group(1))
chk('prefix sha256 = pin in bd_common.py', ps == pin, ps)
chk('prefix sha256 = witness; prefix length = witness', ps == wsha and j == wbytes, f'{wsha[:16]}..., {wbytes} bytes')
fh = {ln.split()[1].lstrip('*'): ln.split()[0] for ln in (W/'dev/freeze_file_hashes.txt').read_text().splitlines() if ln.strip()}
chk('bd_common.py = dev/bd_common_at_freeze.py = freeze hash', sha(W/'bd_common.py') == sha(W/'dev/bd_common_at_freeze.py')
    == fh['bd_common.py'])
chk('dev/bd_run_at_freeze.py = dev/bd_run_run1_part1.py = freeze hash',
    sha(W/'dev/bd_run_at_freeze.py') == sha(W/'dev/bd_run_run1_part1.py') == fh['bd_run.py'])
chk('freeze_file_hashes.txt BD_FROZEN.txt entry = prefix hash (not the whole file)', fh['BD_FROZEN.txt'] == ps)
print('witness text:', wit.strip().replace('\n', ' / '))

print('\n=== 2. file times (local mtime) ===')
for p in ['BD_FROZEN.txt', 'bd_common.py', 'dev/bd_common_at_freeze.py', 'dev/freeze_file_hashes.txt', 'bd_run.py',
          'dev/bd_run_run1_part1.py', 'dev/driver_subprocess_fix_diff.txt', 'bd_task.py', 'dev/bd_task_mkdir_fix_diff.txt',
          'dev/bd_task_save_states_diff.txt', 'bd_rundev1_output.txt', 'bd_run1_part1_FAILED_brokenprocesspool_output.txt',
          'bd_run1_part2_output.txt', 'bd_run1_part3_output.txt', 'bd_run1.json', 'dev/bd_run1_after_part2.json',
          'dev/p1_valley_as_run_at_kappa_ref.py', 'p1_valley.py', 'p2_glob.py', 'p1_valley_1.07_output.txt',
          'p2_glob_1.07_output.txt', 'p2_glob_1.1_output.txt', 'p2_glob_streamA_output.txt', 'p2_glob_streamB_output.txt',
          'p2_glob_streamC_output.txt', 'p2_glob_streamD_output.txt', 'p1_valley.json', 'p1_valley_B.json',
          'p1_valley_C.json', 'p1_valley_D.json', 'p2_glob.json', 'p2_glob_B.json', 'p2_glob_C.json', 'p2_glob_D.json',
          'note_tables.py', 'note_tables_output.txt', '../NOTE.md']:
    print(f'  {mt(W/p)}  {p}')
print(f'  {mt(SCR/"vacuum_gw_bidoublet_FREEZE_WITNESS.txt")}  scratchpad witness')
for p in sorted((SCR/'bd_tensors').glob('*.npz')):
    print(f'  {mt(p)}  bd_tensors/{p.name}')
for p in ['p1_valley_1.07_output.txt', 'p2_glob_1.07_output.txt', 'p2_glob_1.1_output.txt']:
    s = (W/p).read_text(encoding='utf-8')
    secs = [int(x) for x in re.findall(r'\[(\d+) s\]', s)]
    st = os.path.getmtime(W/p) - max(secs)
    print(f'  {p}: last log stamp {max(secs)} s, so started about {time.strftime("%H:%M:%S", time.localtime(st))}')

print('\n=== 3. reason codes and labels from bd_run1.json ===')
R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
T2 = R['T2']
KS = sorted(T2, key=float)
GLOB_TOL, FLAT_TOL, SHARE = 1e-9, 1e-10, 1e-6


def nneg(e):
    tol = 1e-8*max(max(abs(x) for x in e), 1e-300)
    return sum(1 for x in e if x < -tol)


def nbad_rows(rows):
    return sum(1 for r in rows if r['dV_rel'] < -GLOB_TOL and ((not r['orbit']) or r['wall']))


def vlabel(c):
    if c['H_share'] < SHARE:
        return 'PURE-PHI'
    if c['phi_share'] < SHARE:
        return 'PHI0' if c['H']['D5_orbit'] else 'OTHER'
    return 'MIXED'


def radial_gw(rd, V0=0.0):
    return bool(rd['interior'] and rd['V'] - V0 < 0 and rd['d2_s'] > 0)


mism = 0
for k in KS:
    r = T2[k]
    a = r['a']
    # case (a)
    if r['first_t0']['Rmin'] <= 0:
        ra = 'UV'
    elif 't1' not in a:
        ra = 'NOCROSS'
    elif a['first']['Rmin'] < -FLAT_TOL:
        ra = 'CROSSING-UNRESOLVED'
    elif not radial_gw(a['radial']):
        ra = 'NO-GW'
    elif a['vacuum']['cls']['wall']:
        ra = 'NO-GW'
    else:
        nb = nbad_rows(a['arena']['rows'])
        if nb != a['arena']['n_bad']:
            print(f'  {k}: (a) n_bad from rows {nb} != stored {a["arena"]["n_bad"]}')
            mism += 1
        ra = 'NOT-GLOBAL' if nb else 'VACUUM'
    lab = vlabel(a['vacuum']['cls']) if a.get('vacuum') else None
    if lab is not None and lab != a['vacuum']['label']:
        mism += 1
    phi0 = bool(ra == 'VACUUM' and lab == 'PHI0')
    # node checks before the crossing: F >= -1e-10 at every node before the bracketing one
    nodes = r['nodes']
    first_neg = next((i for i, n in enumerate(nodes) if n['F'] < -FLAT_TOL), None)
    tbr = nodes[first_neg]['t'] if first_neg is not None else None
    ok_br = (first_neg is not None and first_neg > 0 and a.get('t1') is not None
             and nodes[first_neg - 1]['t'] >= a['t1'] >= nodes[first_neg]['t'])
    # case (b)
    bb = r['b']
    if bb['reason'] in ('UV', 'NOCROSS'):
        rb = bb['reason']
    elif not radial_gw(bb['ref']):
        rb = 'NO-REF'
    else:
        def plab(p, glob=True):
            rd = p['radial']
            if not radial_gw(rd, p['V0']):
                return 'NO-GW-b'
            if nneg(p['phi_eig']) > 0:
                return 'PHI-UNSTABLE'
            hn = sum(1 for x in p['H_eig_low'] if x < -p['H_tol'])
            if hn != p['H_neg'] and not (hn == 12 and p['H_neg'] >= 12):
                print(f'  {k}: H_neg from the lowest 12 eigenvalues {hn} != stored {p["H_neg"]}')
            if p['H_neg'] > 0:
                return 'H-UNSTABLE'
            nb_ = nbad_rows(p['arena']['rows'])
            if nb_ != p['arena']['n_bad']:
                print(f'  {k}: (b) n_bad from rows {nb_} != stored {p["arena"]["n_bad"]}')
            return 'D7b' if nb_ == 0 else 'NOT-GLOBAL'
        lt = plab(bb['at_th'])
        if lt != bb['at_th']['label']:
            print(f'  {k}: at_th label {lt} != stored {bb["at_th"]["label"]}')
            mism += 1
        # m_sc scan rule
        sc = bb['sc_scan']
        okscan = all(abs(sc[i + 1]['mphi2']/sc[i]['mphi2'] - 2) < 1e-12 for i in range(len(sc) - 1))
        okscan &= abs(sc[0]['mphi2'] - max(bb['m_th'], 1e-6)/16) < 1e-15
        okscan &= sc[-1]['phi_min'] is not None and sc[-1]['phi_min'] >= 0 and all(s_['phi_min'] < 0 for s_ in sc[:-1])
        okscan &= sc[-2]['mphi2'] <= bb['m_sc'] <= sc[-1]['mphi2']
        if not okscan:
            print(f'  {k}: m_sc scan rule not as frozen')
            mism += 1
        labs = []
        d7 = lt == 'D7b'
        top = bb['window'][1]
        for c, rg in zip((1.05, 2.0, 4.0), bb['rungs']):
            if abs(rg['mphi2'] - c*bb['m_sc']) > 1e-15*rg['mphi2']:
                print(f'  {k}: rung {c} mass {rg["mphi2"]} != {c} m_sc')
                mism += 1
            if rg['mphi2'] > top:
                lr = 'BEYOND-WINDOW'
            else:
                lr = plab(rg)
            if lr != rg['label']:
                print(f'  {k}: rung {c} label {lr} != stored {rg["label"]}')
                mism += 1
            labs.append(lr)
            if lr == 'D7b':
                d7 = True
                break
        if lt == 'D7b':
            rb = 'D7b@th'
        elif d7:
            rb = f'D7b@{bb["rungs"][len(labs) - 1]["c"]}m_sc'
        else:
            rb = 'NOT-RESCUED:' + '/'.join(labs)
    d7b = rb.startswith('D7b')
    okk = (ra == a['reason'] and rb == bb['reason'] and phi0 == r['PHI0'] and d7b == r['D7b'])
    if not okk:
        mism += 1
    print(f'  {k}: (a) {ra:9s} label {str(lab):6s} PHI0 {phi0!s:5s} | (b) {rb:44s} D7b {d7b!s:5s} | stored match {okk}'
          f' | crossing bracketed by nodes {ok_br} (first node with F < -1e-10 at t = {tbr})')
chk('every reason code, vacuum label, PHI0 and D7b flag re-derived (0 mismatches)', mism == 0, f'{mism} mismatches')

print('\n=== 4. intervals, bisection, decision rules ===')
GRID = [1.000, 1.010, 1.020, 1.030, 1.050, 1.070, 1.100, 1.130, 1.1425]
chk('every frozen grid point present', all(f'{x:.6f}' in T2 for x in GRID))
ks = [float(x) for x in KS]
trans = []
for x, y in zip(ks[:-1], ks[1:]):
    ra_, rb_ = T2[f'{x:.6f}'], T2[f'{y:.6f}']
    if ra_['PHI0'] != rb_['PHI0'] or ra_['D7b'] != rb_['D7b']:
        trans.append((x, y, round(y - x, 7)))
print('  transitions (left, right, gap):', trans)
chk('every transition bisected to <= 2.5e-3', all(g <= 2.5e-3 + 1e-12 for _, _, g in trans))
extra = sorted(set(ks) - set(GRID))
print('  bisection points:', extra)


def intervals(flag):
    out, i = [], 0
    while i < len(ks):
        if T2[f'{ks[i]:.6f}'][flag]:
            jj = i
            while jj + 1 < len(ks) and T2[f'{ks[jj + 1]:.6f}'][flag]:
                jj += 1
            out.append((ks[i], ks[jj], ks[jj] - ks[i]))
            i = jj + 1
        else:
            i += 1
    return out


ivA, ivB = intervals('PHI0'), intervals('D7b')
print('  PHI0 intervals', ivA, '; D7b intervals', ivB)
inside = [iv for iv in ivB if iv[0] - 1e-12 <= 1.07 <= iv[1] + 1e-12]
vb = 'RESCUED' if inside and inside[0][2] >= 0.005 else ('RESCUED-ELSEWHERE' if ivB else 'NOT-RESCUED')
va = 'PHI0-KEPT' if any(iv[0] <= 1.07 <= iv[1] and iv[2] >= 0.005 for iv in ivA) else ('PHI0-ELSEWHERE' if ivA else
                                                                                         'PHI0-NOWHERE')
chk('labels re-derived = stored', (va, vb) == (R['verdict']['a'], R['verdict']['b']), f'{va}, {vb}')
# what the label would be on the P1-corrected band (reported, not frozen): D7b at 1.010-1.050 dropped
p1 = {}
for f in sorted(W.glob('p1_valley*.json')):
    p1.update(json.loads(f.read_text(encoding='utf-8')))
corr = {}
for k in KS:
    r = T2[k]
    if not r['D7b']:
        corr[k] = False
        continue
    pas = 'm_th' if r['b']['at_th']['label'] == 'D7b' else next(f"{rg['c']}m_sc" for rg in r['b']['rungs']
                                                                 if rg['label'] == 'D7b')
    corr[k] = (p1.get(k, {}).get('points', {}).get(pas, {}).get('p1') == 'P1-GLOBAL')
print('  D7b with P1 at the passing rung:', {k: v for k, v in corr.items() if T2[k]['D7b']})

print('\n=== 5. part-1 and after-part-2 JSON against the final store ===')
P1J = json.loads((W/'bd_run1_part1_FAILED_brokenprocesspool.json').read_text(encoding='utf-8'))
A2 = json.loads((W/'dev/bd_run1_after_part2.json').read_text(encoding='utf-8'))
chk('part-1 K and KR checks = final', all(P1J['checks'][c] == R['checks'][c] for c in P1J['checks']),
    sorted(P1J['checks'].keys())[:0])
chk('part-1 kappa_ref task = final (all fields)', P1J['T2']['1.070000'] == T2['1.070000'])
print('  part-1 tasks:', sorted(P1J['T2']), '; after-part-2 tasks:', len(A2['T2']), sorted(A2['T2'], key=float)[:3], '...')
same = [k for k in A2['T2'] if A2['T2'][k] == T2[k]]
chk('after-part-2 tasks unchanged in the final store', len(same) == len(A2['T2']), f'{len(same)}/{len(A2["T2"])}')
chk('final store adds exactly 1.000, 1.005, 1.0075 in part 3', sorted(set(T2) - set(A2['T2'])) ==
    ['1.000000', '1.005000', '1.007500'], sorted(set(T2) - set(A2['T2'])))
s2 = (W/'bd_run1_part2_output.txt').read_text(encoding='utf-8')
s3 = (W/'bd_run1_part3_output.txt').read_text(encoding='utf-8')
l2 = [re.sub(r' \[\d+ s\]', '', x) for x in s2.splitlines() if x.startswith('  k=1.0:')]
l3 = [re.sub(r' \[\d+ s\]', '', x) for x in s3.splitlines() if x.startswith('  k=1.0:')]
chk('kappa = 1.000: part-2 log lines = part-3 log lines (time stamps removed)', l2 == l3, f'{len(l2)} vs {len(l3)} lines')
s1 = (W/'bd_run1_part1_FAILED_brokenprocesspool_output.txt').read_text(encoding='utf-8')
l1 = [re.sub(r' \[\d+ s\]', '', x) for x in s1.splitlines() if x.startswith('  k=1.0:')]
chk('kappa = 1.000: part-1 log lines = the first part-3 lines', l1 == l3[:len(l1)], f'{len(l1)} part-1 lines')
gp = R.get('failed_tasks')
print('  failed_tasks in the store:', gp)

print('\n=== 6. P1 and P2 re-derived ===')
for k, e in sorted(p1.items(), key=lambda z: float(z[0])):
    for nm, pt in e['points'].items():
        bad = sum(1 for x in pt['rows'] if x['dV_rel'] < -GLOB_TOL and ((not x['D5_orbit80']) or x['wall']))
        lab = 'P1-NOT-GLOBAL' if bad else 'P1-GLOBAL'
        if lab != pt['p1'] or bad != pt['n_bad']:
            print(f'  P1 {k} {nm}: re-derived {lab} {bad} != stored {pt["p1"]} {pt["n_bad"]}')
            FAIL.append('P1 ' + k)
        r = T2[k]
        want = r['b']['m_th'] if nm == 'm_th' else next(rg['mphi2'] for rg in r['b']['rungs'] if f"{rg['c']}m_sc" == nm)
        if abs(pt['mphi2'] - want) > 1e-15*want:
            print(f'  P1 {k} {nm}: mass {pt["mphi2"]} != the run {want}')
        if abs(e['t_D5'] - r['b']['t_D5']) > 1e-12:
            print(f'  P1 {k}: t_D5 {e["t_D5"]} != stored {r["b"]["t_D5"]}')
    nrows = {len(pt['rows']) for pt in e['points'].values()}
    print(f'  P1 {k} ({e["state"]}): ' + ', '.join(f'{nm} {pt["p1"]} {pt["n_bad"]}/{len(pt["rows"])}'
                                                  for nm, pt in e['points'].items()) + f'; rows {nrows}')
p2 = {}
for f in sorted(W.glob('p2_glob*.json')):
    p2.update(json.loads(f.read_text(encoding='utf-8')))
for k, e in sorted(p2.items(), key=lambda z: float(z[0])):
    r = T2[k]
    ok = abs(e['m_sc'] - r['b']['m_sc']) < 1e-15*e['m_sc'] and abs(e['m_top'] - r['b']['window'][1]) < 1e-15
    sc = e['scan']
    ok &= all(abs(sc[i]['mphi2']/(e['m_sc']*2**i) - 1) < 1e-12 for i in range(len(sc)))
    passed = [x for x in sc if x['GLOBAL']]
    if e['label'] == 'WINDOW':
        mf, mp = e['m_glob_bracket']
        ok &= (mp == e['m_glob']) and (mf is None or mp/mf <= 1.05 + 1e-12)
        allpts = sc + e['bisection']
        ok &= all((not x['GLOBAL']) for x in allpts if x['mphi2'] < e['m_glob']*(1 - 1e-12))
        ok &= all(x['GLOBAL'] for x in allpts if x['mphi2'] >= e['m_glob']*(1 - 1e-12))
    else:
        ok &= not passed
    stop = sc[-1]
    print(f"  P2 {k} ({e['state']}): {e['label']} m_glob {e['m_glob']} ratio {e['m_glob_over_m_sc']} | scan "
          + ', '.join(f"{x['mphi2']/e['m_sc']:.0f}:{x['local']}/{'G' if x['GLOBAL'] else '-'}" for x in sc)
          + f" | m_top {e['m_top']:.4g} | consistent {ok}")
    if not ok:
        FAIL.append('P2 ' + k)
print('\nFAILURES:', FAIL if FAIL else 'none')
