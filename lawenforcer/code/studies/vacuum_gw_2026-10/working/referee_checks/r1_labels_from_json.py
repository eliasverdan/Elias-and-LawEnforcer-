"""Referee r1: protocol compliance from the files alone (no engine).

1. The frozen prefix hash and size (own parse: the marker as a whole line), against the pinned value and the witness.
2. Part-1 JSON against the final JSON: K checks and every T1 entry unchanged (N1's claim).
3. Every T1/T2 entry's reason code re-derived from its stored data in G10's order (UV, NOCROSS, OTHER-FIRST, NO-GW,
   NOT-GLOBAL, D7), and D7 flags.
4. Intervals, bisection tolerances and the label recomputed by the frozen DECISION RULE.
5. Diagnostics read off the stored data: the radial grid end at the NO-GW points (sign of dV/drho there, analytic radius
   against the grid end 0.98/yM), T1's GW identity (one-step slope 4 R1 against 2B), T2's identity (stored B),
   R_E - R_D5 ranges inside the bands, arena counts inside the bands.
Usage: python r1_labels_from_json.py
"""
import json
import hashlib
import pathlib
import math

W = pathlib.Path(__file__).resolve().parents[1]
PIN = '13cb0c2fdda7b98373e940988d52aca0a20ba2b6cc92b0c81d0bcf4d041e55dd'
G = 0.53513
YM = math.sqrt(8)*G
WALL_END = 0.98/YM
FLAT_TOL, GLOB_TOL = 1e-10, 1e-9
P16 = 16*math.pi**2


def say(s=''):
    print(s, flush=True)


# 1. hash
b = (W/'GW_FROZEN.txt').read_bytes()
lines = b.split(b'\n')
end = None
pos = 0
for ln in lines:
    pos_next = pos + len(ln) + 1
    if ln == b'=== END OF FROZEN PREFIX ===':
        end = pos_next
        break
    pos = pos_next
pref = b[:end]
sha = hashlib.sha256(pref).hexdigest()
say(f'[1] prefix bytes {len(pref)} (witness: 13398); CR bytes in file {b.count(b"\r")}; sha256 {sha}')
say(f'    matches pin: {sha == PIN}; first textual occurrence of the marker at byte {b.find(b"=== END OF FROZEN PREFIX ===")} '
    f'(inside the header, as the witness says)')
tail = b[end:].decode('utf-8')
say(f'    appended after the prefix: {len(b) - end} bytes, starting "{tail.splitlines()[1][:60]}..."')

# 2. part 1 vs final
d = json.loads((W/'gw_run1.json').read_text(encoding='utf-8'))
p1 = json.loads((W/'gw_run1_part1_FAILED_q4_summary_keyerror.json').read_text(encoding='utf-8'))
same_checks = p1['checks'] == d['checks']
t1_same = all(p1['T1'][k] == d['T1'][k] for k in p1['T1']) and set(p1['T1']) == set(d['T1'])
say(f'[2] part-1 JSON keys {sorted(p1.keys())}')
say(f'    K checks identical: {same_checks}; T1 entries identical ({len(p1["T1"])} vs {len(d["T1"])}): {t1_same}; '
    f'T1_intervals identical: {p1.get("T1_intervals") == d.get("T1_intervals")}')
say(f'    part-1 Q4 entries: {sorted(p1.get("Q4", {}).keys())} (N1 says kappa 1.000 was stored without a reason and removed)')
if '1.000000' in p1.get('Q4', {}):
    a, c = p1['Q4']['1.000000'], d['Q4']['1.000000']
    keys = [k for k in a if k not in ('seconds',)]
    diff = [k for k in keys if a[k] != c.get(k)]
    say(f'    Q4 kappa 1.000 part 1 vs part 2: differing fields {diff}; reason in part 1: {a.get("reason")}')


# 3. reason codes
def derive(r, tr):
    if r['R0'] <= 0:
        return 'UV'
    if 't_D5' not in r:
        return 'NOCROSS'
    f = r['first']
    if f['Rmin'] < -FLAT_TOL:
        return 'OTHER-FIRST'
    if tr == 'T2' and any(n['Rmin'] < -FLAT_TOL for n in r['nodes']):
        return 'OTHER-FIRST'
    rg = r['radial']
    if not (rg['interior'] and rg['V'] < 0 and rg['d2'] > 0):
        return 'NO-GW'
    a = r['arena']
    # G8 recomputed from the stored summary: n_bad counts V < V_D5 - 1e-9|V_D5| off orbit, or wall
    if a['n_bad'] > 0:
        return 'NOT-GLOBAL'
    bn = a['best_nonD5']
    if bn is not None and bn['V'] < rg['V'] - GLOB_TOL*abs(rg['V']):
        return 'NOT-GLOBAL (inconsistent with n_bad)'
    return 'D7'


say('[3] reason codes re-derived in G10 order')
bad = 0
for tr in ('T1', 'T2'):
    for k in sorted(d[tr], key=float):
        r = d[tr][k]
        der = derive(r, tr)
        ok = der == r['reason'] and r['D7'] == (r['reason'] == 'D7')
        if tr == 'T2' and 'nodes' in r and r['reason'] != 'UV':
            nodes_ok = all(n['Rmin'] >= -FLAT_TOL for n in r['nodes'])
        else:
            nodes_ok = None
        if not ok:
            bad += 1
        say(f'    {tr} {k}: stored {r["reason"]:<12} derived {der:<12} {"ok" if ok else "MISMATCH"}'
            + ('' if nodes_ok is None else f'  (all node Rmin >= -1e-10: {nodes_ok}, {len(r["nodes"])} nodes)'))
say(f'    mismatches: {bad}')


# 4. intervals and label
def intervals(store):
    ks = sorted(float(k) for k in store)
    key = lambda x: f'{x:.6f}'
    out, i = [], 0
    while i < len(ks):
        if store[key(ks[i])]['D7']:
            j = i
            while j + 1 < len(ks) and store[key(ks[j + 1])]['D7']:
                j += 1
            out.append(dict(low=ks[i], high=ks[j], width=ks[j] - ks[i],
                            below=(ks[i - 1] if i > 0 else None), above=(ks[j + 1] if j + 1 < len(ks) else None),
                            r_below=(store[key(ks[i - 1])]['reason'] if i > 0 else None),
                            r_above=(store[key(ks[j + 1])]['reason'] if j + 1 < len(ks) else None)))
            i = j + 1
        else:
            i += 1
    return out


lab = {}
for tr, tol in (('T1', 1e-3), ('T2', 2.5e-3)):
    iv = intervals(d[tr])
    gaps = [(x['low'] - x['below']) if x['below'] else None for x in iv] + [(x['above'] - x['high']) if x['above'] else None for x in iv]
    inside = [x for x in iv if x['low'] <= 1.07 <= x['high']]
    lab[tr] = bool(inside and inside[0]['width'] >= 0.005)
    say(f'[4] {tr} intervals {iv}')
    say(f'    edge gaps {gaps} (tolerance {tol}: {all(g is None or g <= tol + 1e-12 for g in gaps)}); kappa_ref inside a '
        f'width >= 0.005 interval: {lab[tr]}')
n_in = sum(lab.values())
label = 'INSIDE' if n_in == 2 else 'TREATMENT-DEPENDENT' if n_in == 1 else ('OUTSIDE' if any(intervals(d[t]) for t in ('T1', 'T2')) else 'NO-BAND')
say(f'    recomputed label: {label}; stored verdict: {d["verdict"]}; agree: {label == d["verdict"]}')
for tr in ('T1', 'T2'):
    iv = intervals(d[tr])[0]
    say(f'    {tr} margins of kappa_ref: lower {iv["low"] - 1.07:+.4f}, upper {iv["high"] - 1.07:+.4f}')

# grid coverage against the frozen grids
T1_GRID = [0.990, 0.995, 1.000, 1.002, 1.005, 1.010, 1.015, 1.020, 1.025, 1.030, 1.040, 1.050, 1.070, 1.090, 1.110,
           1.120, 1.130, 1.135, 1.140, 1.1425, 1.145]
T2_GRID = [1.000, 1.010, 1.020, 1.030, 1.050, 1.070, 1.100, 1.130, 1.1425]
for tr, gr in (('T1', T1_GRID), ('T2', T2_GRID)):
    have = set(float(k) for k in d[tr])
    say(f'    {tr} frozen grid points present: {all(any(abs(g - h) < 1e-9 for h in have) for g in gr)}; '
        f'extra (bisection) points {sorted(h for h in have if not any(abs(g - h) < 1e-9 for g in gr))}')
q4 = d['Q4']
say(f'    Q4 grid points present: {all(any(abs(g - float(h)) < 1e-9 for h in q4) for g in T1_GRID)}; Q4 reasons: '
    + ', '.join(f'{float(k):.4f}:{q4[k]["reason"]}' for k in sorted(q4, key=float)))

# 5. diagnostics
say('[5a] NO-GW points: is the radial minimum really at/beyond the grid end? (dV/drho at the grid end > 0 means V rises '
    'there, i.e. the minimum is inside the grid)')
for tr in ('T1', 'T2', 'Q4'):
    for k in sorted(d[tr], key=float):
        r = d[tr][k]
        if r['reason'] != 'NO-GW':
            continue
        rg = r['radial']
        an = r.get('analytic', {}).get('rho')
        yMrun = r['M_N']/rg['rho'] if r.get('M_N') else YM
        msg = (f'    {tr} {k}: grid index {rg["grid_index"]}, rho_end {rg["rho"]:.6f} (0.98/yM = {WALL_END:.6f}), '
               f'dV/drho at end {rg["dVdr"]:+.3e}, d2 {rg["d2"]:+.3e}')
        if an is not None:
            msg += (f', analytic GW radius {an:.6f} -> {"INSIDE the grid" if an < WALL_END else "beyond the grid end"}'
                    f' (yM_run*rho_an = {yMrun*an:.4f}, YM*rho_an = {YM*an:.4f})')
        say(msg)

say('[5b] T1 GW identity at the crossing: one-step slope dQ/dt = 4 R1 against 2B (B from the stored spectrum sums)')
for k in sorted(d['T1'], key=float):
    r = d['T1'][k]
    if 'analytic' not in r:
        continue
    B = r['analytic']['B']
    say(f'    T1 {k}: 4 R1 = {4*r["R1"]:.5f}, 2B = {2*B:.5f}, ratio {4*r["R1"]/(2*B):.3f}; '
        f'd ln rho*/dt = 1 - 4R1/(2B) = {1 - 4*r["R1"]/(2*B):+.3f}')
say('[5c] T2 GW identity: secant slope of Q_D5 from the last node to the crossing against 2B')
for k in sorted(d['T2'], key=float):
    r = d['T2'][k]
    if 'analytic' not in r or not r.get('nodes'):
        continue
    n = r['nodes'][-1]
    sec = 4*(n['R_D5'] - r['R_D5_at_t'])/(n['t'] - r['t_D5'])
    say(f'    T2 {k}: secant dQ/dt over [{r["t_D5"]:.4f}, {n["t"]:.2f}] = {sec:.5f}; 2B = {2*r["analytic"]["B"]:.5f}; '
        f'ratio {sec/(2*r["analytic"]["B"]):.4f}')

say('[5d] R_E - R_D5 at the crossing, inside the D7 bands, and arena counts')
for tr in ('T1', 'T2'):
    vals = [(float(k), d[tr][k]['first']['R_E'] - d[tr][k]['first']['R_D5'], d[tr][k]['arena']['n_D5'])
            for k in d[tr] if d[tr][k]['D7']]
    vals.sort()
    say(f'    {tr}: R_E - R_D5 in [{min(v[1] for v in vals):+.4f}, {max(v[1] for v in vals):+.4f}] at D7 points '
        f'{[v[0] for v in vals]}; arena n_D5 {[v[2] for v in vals]}')
    allv = sorted((float(k), d[tr][k]['first']['R_E'] - d[tr][k]['first']['R_D5']) for k in d[tr] if 'first' in d[tr][k])
    say(f'    {tr}: R_E - R_D5 over all entries with a crossing: [{min(v[1] for v in allv):+.4f}, {max(v[1] for v in allv):+.4f}]')

say('[5e] Lower-edge competitors (classification stored)')
for tr, k in (('T1', '1.032500'), ('T1', '1.030000'), ('T2', '1.000000'), ('T2', '1.005000')):
    r = d[tr][k]
    c = r['first']['cls'] if r['reason'] == 'OTHER-FIRST' and tr == 'T1' else (r.get('other_cls') or r['arena']['worst_bad']['cls'])
    say(f'    {tr} {k} {r["reason"]}: sigma {c["sigma_ratios"]}, colour {c["colour_marg"]}, weak {c["weak_marg"]}'
        + (f', own crossing t = {r.get("other_crossing_t")}' if tr == 'T1' else ''))
r = d['T2']['1.005000']
say(f'    T2 1.005: n_bad {r["arena"]["n_bad"]}, n_D5 {r["arena"]["n_D5"]} (stored rows are not kept, so "49 of 54 end on '
    f'the decuplet" is n_bad, not a per-start classification)')
for k in ('1.015000', '1.010000', '1.000000'):
    r = d['Q4'][k]
    c = r['arena']['worst_bad']['cls']
    say(f'    Q4 {k} {r["reason"]}: worst bad sigma {c["sigma_ratios"]}, colour {c["colour_marg"]}, weak {c["weak_marg"]}, '
        f'dV_rel {r["arena"]["worst_bad"]["dV_rel"]:+.3f}, n_bad {r["arena"]["n_bad"]}')

say('[5f] Scale values quoted in the NOTE')
for tr in ('T1', 'T2'):
    r = d[tr]['1.070000']
    say(f'    {tr} 1.07: t_D5 {r["t_D5"]:.4f}, mu* {r["mu_star"]:.4f} ({r["mu_star"]*9.766e14:.3e} GeV), rho* {r["radial"]["rho"]:.4f}, '
        f'V {r["radial"]["V"]:.3e}, M_N {r["M_N_GeV"]:.3e} GeV, M_N/mu0 {r["M_N"]:.4f}, rho*/mu* {r["radial"]["rho"]/r["mu_star"]:.4f}')
q5 = d['Q5']
say(f'    Q5 kappa(M_N = 1.479e14): T1 {q5["kappa_for_M_N_T1"]:.5f}, T2 {q5["kappa_for_M_N_T2"]:.5f}; step check dt {q5["step_check"]["dt"]:.2e}')
for tr in ('T1', 'T2'):
    pts = sorted((float(k), v['M_N_GeV']) for k, v in d[tr].items() if v.get('M_N_GeV') and v['D7'])
    say(f'    {tr} M_N over the D7 band: {pts[0][1]:.2e} .. {pts[-1][1]:.2e} GeV')
    pts_all = sorted((float(k), v['M_N_GeV'], v['reason']) for k, v in d[tr].items() if v.get('M_N_GeV'))
    say(f'    {tr} points used by the M_N interpolation (any reason with a stored M_N): '
        + ', '.join(f'{a:.4f}:{m:.3e}:{rr}' for a, m, rr in pts_all))
say('done')
