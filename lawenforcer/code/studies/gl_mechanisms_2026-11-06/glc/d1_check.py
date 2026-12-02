"""Deviation D1 check (performance; no M_WR is computed): the two-loop beta from the fit restricted to the PQ-neutral,
parity-even subspace (fit = 'sym', r + 6 sample points) equals the protocol's fit (44 points, 37 terms) at points of a
one-loop limit trajectory ((0.5681, D), Lambda_b = 1e16, lambda_N = 1e4), with two-loop gauge running.
Usage: python d1_check.py > d1_check_run<N>_output.txt"""
import sys, math, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
import glc_common as G

H = G.assert_frozen()
m = G.Model(npts=44, verbose=False)
w = m.w
U = m.sym_basis()
print(f'PQ-neutral parity-even subspace dimension r = {U.shape[1]}; sym fit uses {U.shape[1] + 6} sample points')
su = m.run_up(G.fam0_of(0.5681, 'D'), 2.435e18, loops=2)
sd = m.run_down_1L(su, 1e4 * w.cN, 1e16, math.log(G.MR))
worst = 0.0
for t in (math.log(1e16) - 0.6, math.log(1e15), math.log(1e14)):
    c = sd.sol(t); g, fam = su.unpack(su.sol(t))
    t0 = time.time(); bf, df = m.beta2(c, g, fam, fit="full", return_parts=True); tf = time.time() - t0
    t0 = time.time(); bs, ds = m.beta2(c, g, fam, fit='sym', return_parts=True); ts = time.time() - t0
    d = np.abs(bf - bs).max() / np.abs(bf).max()
    dp = max(np.abs(df['parts'][k] - ds['parts'][k]).max() / max(np.abs(df['parts'][k]).max(), 1e-300) for k in df['parts'])
    worst = max(worst, d, dp)
    print(f't = {t:.3f}: max rel. dev. sym vs full {d:.1e} (parts {dp:.1e}); fit residuals {df["fit_res"]:.1e} / {ds["fit_res"]:.1e}; '
          f'time full {tf:.1f} s, sym {ts:.1f} s')
print('D1 CHECK (run 2: c symmetrised exactly in the sym path)', 'PASS' if worst < 1e-8 else 'FAIL', f'(worst {worst:.1e})')
