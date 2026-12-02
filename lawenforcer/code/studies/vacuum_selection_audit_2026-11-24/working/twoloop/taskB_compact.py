"""Compact version of the Task B table for the report. Usage: py -3.11 taskB_compact.py > taskB_compact.txt"""
import sys, json
import tl_paths
sys.stdout.reconfigure(encoding='utf-8')
OUT = tl_paths.HERE / 'taskB_out'
POINTS = [(Lb, lam, pat, fm) for Lb in (1e16, 1e17) for lam in (1.0, 0.3, 0.1, 0.03)
          for (pat, fm) in (('D', 0.3), ('D', 0.5681), ('S', 1e-5))]
print(f"{'Lam_b':>5s} {'lamN':>4s} {'pattern':>8s} | {'mu* 1L':>9s} {'mu* 2L':>9s} {'2L/1L':>6s} | {'first 1L/2L':>11s} | {'V(Phi) 1L':>9s} {'2L':>9s} | "
      f"{'V(R=L) 1L':>9s} {'2L':>9s} {'ratio':>5s} | {'H+ 1L':>8s} {'2L':>8s} {'ratio':>5s} | {'%D5 1L/2L':>9s} | {'below 1L/2L':>11s}")
for (Lb, lam, pat, fm) in POINTS:
    r = json.load(open(OUT / f'Lb{Lb:.0e}_lam{lam:g}_{pat}{fm:g}.json'))
    a, b = r['1L'], r['2L']
    ok = lambda o: 'D5' if (o['first_is_D5'] and o['global_min']['D5'] and o['hess']['nneg'] == 0 and o['hess']['nzero'] == 9) else 'NOT'
    assert 'svPhi=[0.5, 0.5]' in a['best_nonD5']['desc'] and 'svPhi=[0.5, 0.5]' in b['best_nonD5']['desc']
    k = 'R=L rank-1 same vector'
    print(f"{Lb:5.0e} {lam:4.2f} {pat + ' ' + format(fm, 'g'):>8s} | {a['mu_star']:9.3e} {b['mu_star']:9.3e} {b['mu_star'] / a['mu_star']:6.3f} | "
          f"{ok(a) + '/' + ok(b):>11s} | {a['best_nonD5']['V']:9.3e} {b['best_nonD5']['V']:9.3e} | {a['lib_values'][k]:9.3e} {b['lib_values'][k]:9.3e} "
          f"{b['lib_values'][k] / a['lib_values'][k]:5.3f} | {a['hess']['smallest_pos']:8.2e} {b['hess']['smallest_pos']:8.2e} "
          f"{b['hess']['smallest_pos'] / a['hess']['smallest_pos']:5.3f} | {100 * a['frac_D5']:4.0f}/{100 * b['frac_D5']:<4.0f} | "
          f"{('D5' if a['below']['D5'] else 'NOT') + '/' + ('D5' if b['below']['D5'] else 'NOT'):>11s}")
