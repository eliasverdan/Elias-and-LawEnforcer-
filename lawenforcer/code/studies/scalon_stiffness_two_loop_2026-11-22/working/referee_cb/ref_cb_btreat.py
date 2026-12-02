"""Referee check R5 (CB): treatment (b) done in full instead of at first order around the (a) vacuum.

cb_beta2 stage 2 adds the two-loop running to lambda by
    Delta(lambda) = 4 [Dc - 2 K Db/(4 B) + K^2 Da/(4 B^2)],  D = (a, b, c) ln(mu/mu_m),
with K, B taken at the (a) vacuum and the vacuum held fixed. But a shift Da of the s^4 coefficient moves the scalon
vacuum, and in a Gildener-Weinberg potential B_eff = (1/2) d^2V/d(s^2)^2 at the minimum does not follow Da one for one
(at one loop it is independent of the s^4 coefficient; with a double log C it moves by about -2 C Da / B_eff).
Here, at point k and 2 mu_m, V0's plane coefficients are shifted by (a, b, c) ln 2 (cb_beta2's run-4 values, read from
out/cb_beta2_<k>.json), and the two-loop vacuum, the tuning and formula (b) are redone with cb_run's own routines.
Step 0 reproduces treatment (a) from out/cb_<k>.json's vacuum and m_t^2 (formula (b) only) as a setup check.
Usage: py -3.11 ref_cb_btreat.py <k>    (stdout only)

EXPECTED OUTCOME (written before the first run): step 0 reproduces lambda (a) to 1e-6; the full (b) lambda differs from
cb_beta2's first-order value by an amount of the order of the (K/B)^2 Da term (0.005-0.03), in the negative direction.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cb_run as RUN   # noqa: E402

L = RUN.L
t0 = time.time()
k = int(sys.argv[1]); fac = 2.0
A = json.loads((HERE.parent / 'out' / f'cb_{k}.json').read_text(encoding='utf-8'))
Bj = json.loads((HERE.parent / 'out' / f'cb_beta2_{k}.json').read_text(encoding='utf-8'))
row = [r_ for r_ in A['scales'] if r_['fac'] == fac][0]
tb = [t_ for t_ in Bj['treatment_b'] if t_['fac'] == fac][0]
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
P.state = 0
one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
print(f'R5 point {k}, mu 2 mend: one loop s1 {one["s0"]:.8f} (json {row["one"]["s0"]:.8f}), lambda {one["lam"]:+.6f}'
      f' (json {row["one"]["lam"]:+.6f})  ({time.time() - t0:.0f} s)', flush=True)

# step 0: treatment (a) at the stored two-loop vacuum and tuning
s2a = row['two']['s0']; P.mt2 = row['two']['mt2']
fb_a = RUN.formula_b(P, s2a, True)
lam_a = fb_a['two_field_b'] + dl_mf
print(f'step 0 (a): at s0 {s2a:.8f}, m_t^2 {P.mt2:+.8e}: B {fb_a["B_eff"]:.6f} K {fb_a["K_eff"]:.6f} Lam {fb_a["Lam_eff"]:.6f}'
      f' -> lambda {lam_a:+.6f} (json {row["two"]["lam"]:+.6f}, diff {lam_a - row["two"]["lam"]:+.1e})  ({time.time() - t0:.0f} s)',
      flush=True)

# step 1: shift V0's plane coefficients and redo the vacuum, the tuning and formula (b)
a_, b_, c_ = Bj['beta2_plane']['s4'], Bj['beta2_plane']['s2h2'], Bj['beta2_plane']['h4']
Lg = math.log(fac)
P.v4 = np.array(P.v4, float).copy()
P.v4[0] += a_ * Lg; P.v4[2] += b_ * Lg; P.v4[4] += c_ * Lg
RUN._CACHE.clear(); P.state += 1
print(f'step 1 (b in full): V0 shifted by ({a_ * Lg:+.4e}) s^4 + ({b_ * Lg:+.4e}) s^2h^2 + ({c_ * Lg:+.4e}) h^4', flush=True)
s2b, d2b, hist = RUN.vacuum_and_tuning_2(P, one['s0'])
fb_b = RUN.formula_b(P, s2b, True)
lam_b = fb_b['two_field_b'] + dl_mf
print(f'  vacuum {s2b:.8f} (x{s2b / s2a:.4f} of (a)), m_t^2 {P.mt2:+.6e} ((a) {row["two"]["mt2"]:+.6e}), d2 resid {d2b:.1e};'
      f' tuning rounds {len(hist)}', flush=True)
print(f'  B {fb_b["B_eff"]:.6f} (a: {fb_a["B_eff"]:.6f}; dB {fb_b["B_eff"] - fb_a["B_eff"]:+.2e} vs first-order a L {a_ * Lg:+.2e})'
      f'  K {fb_b["K_eff"]:.6f} (dK {fb_b["K_eff"] - fb_a["K_eff"]:+.2e} vs b L {b_ * Lg:+.2e})'
      f'  Lam {fb_b["Lam_eff"]:.6f} (dLam {fb_b["Lam_eff"] - fb_a["Lam_eff"]:+.2e} vs c L {c_ * Lg:+.2e})', flush=True)
print(f'  lambda (b), full: {lam_b:+.6f}; cb_beta2 first order: {tb["lam_b"]:+.6f}; (a): {lam_a:+.6f}.'
      f' Shift full {lam_b - lam_a:+.6f} vs first order {tb["dlam"]:+.6f}  ({time.time() - t0:.0f} s)', flush=True)
mu1 = A['scales'][0]['two']['lam']
print(f'  two-scale spread under (b): full {abs(lam_b - mu1):.4f}; first order {abs(tb["lam_b"] - mu1):.4f}', flush=True)
