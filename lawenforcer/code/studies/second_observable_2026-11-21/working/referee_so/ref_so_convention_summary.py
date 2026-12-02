"""Referee SO: summary of ref_so_convention_{0,1,2}.json (no engine). Prints the crossing rows, the range of
12 lambda_D5(mu_m)/8B by t0 at the extended rows, mu*/mu_m at the crossing rows and the rho' agreement with the scan.
EXPECTED OUTCOME (written after reading the three run outputs): 8 crossing rows (t0 = 0.8, cases S and H); rho'
identical to the scan at 60/60.
"""
import json
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
rows = []
for i in range(3):
    rows += json.loads((HERE / f'ref_so_convention_{i}.json').read_text(encoding='utf-8'))
print('rows:', len(rows), '; crossing:', sum(r['crossing_re'] for r in rows))
print('max |rho_re/scan - 1|:', max(abs(r['rho_vs_scan']) for r in rows))
for r in rows:
    if r['crossing_re']:
        print('  crossing:', r['case'], r['fit'], r['t0'], 'mu*/mu_m %.4f' % r['mustar_over_mu_m'], "rho' %.4f" % r['rho_re'])
for t0 in (0.0, 0.2, 0.4, 0.6, 0.8):
    ext = [r for r in rows if r['t0'] == t0 and not r['crossing_re']]
    if ext:
        x = [r['twelve_lam_over_8B'] for r in ext]; l = [r['lam_D5_eval'] for r in ext]
        print(f't0 {t0}: extended rows {len(ext)}; lambda_D5(mu_m) {min(l):+.5f} .. {max(l):+.5f}; 12 lambda_D5/8B '
              f'{min(x):.3f} .. {max(x):.3f}; v/mu_m {min(r["v_over_mu_m"] for r in ext):.2f} .. {max(r["v_over_mu_m"] for r in ext):.2f}')
