"""Referee check r11 (second pass; no engine): the ranges behind the NOTE's new S1 wording, read from r7's logs and
JSON, and the reconstructions of N5 against the current scripts.
  1. At the lowest computed mass of each kappa (m_th at kappa_ref, 4 m_sc below): the far valley's depth at mu1 over its
     depth at mu*, its radius at mu* over its radius at mu1, and case (a)'s vacuum radius.
  2. D5's depth on the ray at mu1 over its depth at mu*, at every r7 mass (from the log lines).
  3. The two-scale ratios sqrt(lifting mass)/mu1 and /mu*.
  4. Each N5 reconstruction against the current script (line endings ignored): the differing lines.
Usage: python r11_second_pass.py > r11_second_pass_output.txt
"""
import re
import json
import difflib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
print('1. the far valley at its lowest computed mass: mu1 against mu*')
for kap in ('1.07', '1.0225', '1.0175', '1.01'):
    d = json.loads((HERE/f'r7_two_scale_{kap}.json').read_text(encoding='utf-8'))
    row = d['rows'][0]
    v1, vs = row['valley_mu1'], row['valley_mustar']
    a = R['T2'][f'{float(kap):.6f}']['a']
    xv = a['vacuum']['cls']['norm']
    print(f'  kappa {kap}: mphi2 {row["mphi2"]:.4e}; mu1 valley {v1["type"]} depth {v1["depth"]:+.4e} at |x| {v1["norm"]:.4f}; '
          f'mu* valley {vs["type"]} depth {vs["depth"]:+.4e} at |x| {vs["norm"]:.4f}; depth ratio mu1/mu* '
          f'{v1["depth"]/vs["depth"]:.2f}; radius ratio mu*/mu1 {vs["norm"]/v1["norm"]:.3f}; case (a) |x_vac| {xv:.4f} '
          f'(mu* valley / x_vac {vs["norm"]/xv:.3f})')
print('2. D5 on its ray: depth at mu1 over depth at mu*')
for kap in ('1.07', '1.0225', '1.0175', '1.01'):
    s = (HERE/f'r7_two_scale_{kap}_output.txt').read_text(encoding='utf-8')
    out = []
    for m in re.finditer(r'mphi2 ([0-9.e+-]+): D5 at mu\*: rho [0-9.]+ depth ([0-9.e+-]+) .*?D5 ray at mu1: rho [0-9.]+ depth '
                         r'([0-9.e+-]+)', s):
        mp, d5s, d51 = float(m.group(1)), float(m.group(2)), float(m.group(3))
        out.append(f'{mp:.3e}: {d51/d5s:.2f}')
    print(f'  kappa {kap}: ' + ', '.join(out))
print('3. sqrt(two-scale lifting mass) over mu1 and mu*')
for kap, lo, hi in (('1.070000', 1.40e-2, 1.711e-2), ('1.022500', 2.5e-3, 3.5e-3), ('1.017500', 2.2e-3, 3.0e-3),
                    ('1.010000', 2.0e-3, 2.7e-3)):
    a, b = R['T2'][kap]['a'], R['T2'][kap]['b']
    print(f'  kappa {kap}: /mu1 {lo**0.5/a["mu1"]:.3f}-{hi**0.5/a["mu1"]:.3f}; /mu* {lo**0.5/b["mu_star"]:.1f}-'
          f'{hi**0.5/b["mu_star"]:.1f}')
p2 = {}
for f in sorted(W.glob('p2_glob*.json')):
    p2.update(json.loads(f.read_text(encoding='utf-8')))
for kap in ('1.100000', '1.101875'):
    print(f'  kappa {kap} (P2, m_glob = m_sc): sqrt(m_glob)/mu1 {p2[kap]["m_glob"]**0.5/R["T2"][kap]["a"]["mu1"]:.3f}; '
          f'mu1/mu* {R["T2"][kap]["a"]["mu1"]/R["T2"][kap]["b"]["mu_star"]:.2f}')
print('   D5 rho at the passing rung against the grid end 0.98/yM0 = 0.6475:')
for kap in ('1.100000', '1.101875'):
    rg = [r for r in R['T2'][kap]['b']['rungs'] if r['label'] == 'D7b'][0]
    rho = rg['radial']['rho_eq']
    print(f'  kappa {kap}: rho {rho:.4f}, {100*(1 - rho/0.6475):.1f}% inside the grid end')
print('4. N5 reconstructions against the current scripts (line endings ignored)')
for old, new in (('dev/p1_valley_before_1824_reconstructed.py', 'p1_valley.py'),
                 ('dev/p2_glob_before_1824_reconstructed.py', 'p2_glob.py'),
                 ('dev/bd_task_N2_reconstructed.py', 'dev/bd_task_N3_reconstructed.py'),
                 ('dev/bd_task_N3_reconstructed.py', 'bd_task.py')):
    a = (W/old).read_text(encoding='utf-8').replace('\r\n', '\n').splitlines()
    b = (W/new).read_text(encoding='utf-8').replace('\r\n', '\n').splitlines()
    dl = [ln for ln in difflib.unified_diff(a, b, lineterm='', n=0) if ln[:1] in '+-' and not ln.startswith(('+++', '---'))]
    print(f'  {old} -> {new}: {len(dl)} changed lines')
    for ln in dl:
        print('     ' + ln)
