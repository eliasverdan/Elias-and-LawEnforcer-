"""Assemble the Task B table from taskB_out/*.json. Usage: py -3.11 taskB_table.py > taskB_table.txt"""
import sys, json, math
import tl_paths
sys.stdout.reconfigure(encoding='utf-8')
OUT = tl_paths.HERE / 'taskB_out'
POINTS = [(Lb, lam, pat, fm) for Lb in (1e16, 1e17) for lam in (1.0, 0.3, 0.1, 0.03)
          for (pat, fm) in (('D', 0.3), ('D', 0.5681), ('S', 1e-5))]
def tag(Lb, lam, pat, fm):
    return f'Lb{Lb:.0e}_lam{lam:g}_{pat}{fm:g}'
def short(desc):
    if desc is None: return '-'
    if 'frac(R,L,Phi)=(0.000,0.000,1.000)' in desc and 'svPhi=[0.5, 0.5]' in desc: return 'Phi~unitary'
    return desc[:60]
print('TABLE B. First flat direction from a norm-only start. 1L = one-loop gauge, Yukawa, quartics; 2L = two-loop gauge + one-loop Yukawa +')
print('two-loop quartics (coupled, started at Lambda_b). V values are V4 on the unit sphere at mu*. "nonD5 min" = lowest non-D5 LOCAL MINIMUM')
print('found by the multistart; "R=L" = V4 along Delta_R = Delta_L rank one (nearest named competitor, not a local minimum); "H+" = smallest')
print('non-zero eigenvalue of the tangent Hessian at D5 (9 zero modes in every case); "%D5" = share of starts ending on the D5 orbit.')
hdr = (f"{'Lambda_b':>8s} {'lamN':>5s} {'pat':>9s} | {'mu*(1L)':>10s} {'first':>5s} {'nonD5 min':>10s} {'R=L':>9s} {'H+':>8s} {'%D5':>4s} | "
       f"{'mu*(2L)':>10s} {'first':>5s} {'nonD5 min':>10s} {'R=L':>9s} {'H+':>8s} {'%D5':>4s} | {'mu*2L/1L':>8s} {'R=L 2L/1L':>9s} {'H+ 2L/1L':>8s} {'mu*(2Lq)':>10s}")
print(hdr)
nD5 = {'1L': 0, '2L': 0}; ntot = 0; issues = []
for (Lb, lam, pat, fm) in POINTS:
    fn = OUT / (tag(Lb, lam, pat, fm) + '.json')
    if not fn.exists():
        print(f'{Lb:8.0e} {lam:5.2f} {pat + " " + format(fm, "g"):>9s} | (not finished)'); continue
    r = json.load(open(fn)); ntot += 1
    cells = []
    for mode in ('1L', '2L'):
        o = r[mode]
        if 'fail' in o:
            cells.append(f"{'FAIL: ' + o['fail']:>52s}"); continue
        d5 = o['first_is_D5'] and o['global_min']['D5'] and o['below']['D5'] and o['hess']['nneg'] == 0
        nD5[mode] += bool(d5)
        if not d5: issues.append((Lb, lam, pat, fm, mode, o['first'], o['global_min'], o['below']))
        if o['hess']['nzero'] != 9: issues.append((Lb, lam, pat, fm, mode, 'zero modes', o['hess']))
        non = o.get('best_nonD5')
        if non and short(non['desc']) != 'Phi~unitary': issues.append((Lb, lam, pat, fm, mode, 'other local minimum', non))
        cells.append(f"{o['mu_star']:10.4e} {'D5' if d5 else 'NOT':>5s} {(non['V'] if non else float('nan')):10.4e} "
                     f"{o['lib_values']['R=L rank-1 same vector']:9.3e} {o['hess']['smallest_pos']:8.2e} {100 * o['frac_D5']:4.0f}")
    o1, o2, oq = r['1L'], r['2L'], r.get('2Lq', {})
    extra = ''
    if 'fail' not in o1 and 'fail' not in o2:
        extra = (f"{o2['mu_star'] / o1['mu_star']:8.4f} {o2['lib_values']['R=L rank-1 same vector'] / o1['lib_values']['R=L rank-1 same vector']:9.4f} "
                 f"{o2['hess']['smallest_pos'] / o1['hess']['smallest_pos']:8.4f} {oq.get('mu_star', float('nan')):10.4e}")
    print(f'{Lb:8.0e} {lam:5.2f} {pat + " " + format(fm, "g"):>9s} | ' + ' | '.join(cells) + ' | ' + extra)
print(f'\npoints finished: {ntot} of {len(POINTS)}; D5 first, global minimum at mu*, lowest just below mu*, no negative Hessian eigenvalue: '
      f'one loop {nD5["1L"]}/{ntot}, two loops {nD5["2L"]}/{ntot}')
print('issues (anything other than the pattern "D5 first; only other local minimum is Phi ~ unitary; 9 zero modes"):')
for i in issues: print('  ', i)
if not issues: print('   none')
# other details: nearest library competitors, M_WR
print('\nfour lowest non-D5 library directions at mu* (two loops), and M_WR from the one-loop CW assembly at D5:')
for (Lb, lam, pat, fm) in POINTS:
    fn = OUT / (tag(Lb, lam, pat, fm) + '.json')
    if not fn.exists(): continue
    r = json.load(open(fn)); o = r['2L']; o1 = r['1L']
    if 'fail' in o: continue
    print(f'  {Lb:.0e} {lam:5.2f} {pat} {fm:g}: ' + '; '.join(f'{k[:34]} {v:.3e}' for v, k in o['lib_best_nonD5'][:3])
          + f' | B(1L) {o1.get("B", float("nan")):.3e} B(2L) {o.get("B", float("nan")):.3e} | M_WR 1L {o1.get("MWR", float("nan")):.4e} 2L {o.get("MWR", float("nan")):.4e}'
          + f' | nonD5 min Hess+ (2L) {(o.get("best_nonD5") or {}).get("hess", {}).get("smallest_pos", float("nan")):.2e}')
