"""Scoping FNS, F1 (gauge sector), part 1: one loop in closed form, and the two-loop SM matching (fns_sm.py).
No engine. Output: out/f1_run<N>.json and the printed tables.

One loop: every 1/alpha_i falls by (2/3 pi) ln(mu/M_Z) per added family, in the SM and above m_R alike (a family is a
complete 16). The matching relation 1/alpha_1 = (3/5)/alpha_2 + (2/5)/alpha_3 is blind to it, so m_R stays where it
is. Above m_R (engine sign, 16 pi^2 dg/dt = -b g^3): b_a(N) = b_a(3) - (4/3)(N - 3), b(3) = (-2/3, -26/3, -26/3).
"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import fns_sm as FS

HERE = pathlib.Path(__file__).resolve().parent; OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
PI = math.pi
B3 = {'4': -2 / 3, 'L': -26 / 3}
LBS = (1.5e15, 2.5e15)
out = dict(one_loop=[], two_loop_sm=[])

print('F1 one loop (m_R = 4.518e13 GeV for every N; 1/alpha at m_R = the record\'s N = 3 values shifted)')
print(' N | 1/a4(mR) 1/aL(mR) | b4      bL      | 1/a4, 1/aL at 1.5e15 | at 2.5e15      | alpha_L = 1 at   | L pole at')
ai3 = {k: 4 * PI / FS.G0_3[k] ** 2 for k in ('4', 'L')}
for N in range(1, 12):
    sh = -(N - 3) * FS.PER_FAMILY * math.log(FS.MR3 / FS.MZ)
    ai = {k: ai3[k] + sh for k in ai3}
    b = {k: B3[k] - 4 / 3 * (N - 3) for k in B3}
    row = dict(N=N, ainv_mR=ai, b=b)
    if min(ai.values()) <= 0:
        row['status'] = 'pole below m_R'
        print(f'{N:2d} | {ai["4"]:8.2f} {ai["L"]:8.2f} | a gauge coupling has its one-loop pole below m_R')
        out['one_loop'].append(row); continue
    at = {Lb: {k: ai[k] + b[k] / (2 * PI) * math.log(Lb / FS.MR3) for k in ai} for Lb in LBS}

    def scale(k, target):
        # 1/alpha(mu) = target
        if b[k] >= 0:
            return None
        return FS.MR3 * math.exp((ai[k] - target) * 2 * PI / (-b[k]))
    one = {k: scale(k, 1.0) for k in ai}; pole = {k: scale(k, 0.0) for k in ai}
    row.update(ainv_at={str(Lb): at[Lb] for Lb in LBS}, alpha1_at=one, pole_at=pole)
    out['one_loop'].append(row)
    f = lambda x: 'none' if x is None else ('%.2e' % x)
    print(f'{N:2d} | {ai["4"]:8.2f} {ai["L"]:8.2f} | {b["4"]:7.3f} {b["L"]:7.3f} | {at[LBS[0]]["4"]:8.2f} '
          f'{at[LBS[0]]["L"]:8.2f}    | {at[LBS[1]]["4"]:6.2f} {at[LBS[1]]["L"]:6.2f}  | {f(one["L"]):>10s} (4: '
          f'{f(one["4"])}) | {f(pole["L"])}')

print()
print('F1 two loop, SM side (P0.4\'s system with N families; data at M_t; the M_Z-M_t shift at one loop)')
print(' N | m_R(N)      | g4      gL=gR   | 1/a_1   1/a_2   1/a_3  | y_t(m_R) y_b      y_tau    | SM pole (alpha = 1)')
for N in range(1, 12):
    p = FS.point(N)
    if not p['ok']:
        print(f'{N:2d} | no matching scale: a gauge coupling reaches alpha = 1 at {p.get("mu_pole"):.3e} GeV')
        out['two_loop_sm'].append(dict(N=N, ok=False, mu_pole=p.get('mu_pole'))); continue
    out['two_loop_sm'].append({k: p[k] for k in ('N', 'ok', 'mR', 'g0', 'ainv', 'yt', 'yb', 'ytau', 'mu_pole_sm')})
    print(f'{N:2d} | {p["mR"]:.4e} | {p["g0"]["4"]:.5f} {p["g0"]["L"]:.5f} | {p["ainv"][0]:6.2f}  {p["ainv"][1]:6.2f}  '
          f'{p["ainv"][2]:6.2f} | {p["yt"]:.5f}  {p["yb"]:.6f} {p["ytau"]:.6f} | '
          + ('none below 1e19' if p['mu_pole_sm'] is None else '%.2e' % p['mu_pole_sm']))
print()
m1 = {N: FS.matching(N, loops=1) for N in range(1, 10)}
print('one-loop matching scale with the same data (check of "m_R unchanged at one loop"; the residual N-dependence is')
print('the two-loop y_t-free part = 0 and the M_Z-M_t shift, which is family-blind):')
print('  ' + '  '.join(f'N={N}: {m["mR"]:.4e}' if m['ok'] else f'N={N}: none' for N, m in m1.items()))
out['one_loop_matching'] = {N: (m['mR'] if m['ok'] else None) for N, m in m1.items()}
n = 1
while (OUT / f'f1_run{n}.json').exists():
    n += 1
(OUT / f'f1_run{n}.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8', newline='\n')
