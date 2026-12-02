# Q4: closure test of the optimiser, run BEFORE any data. Targets are generated FROM the model at random hierarchical
# points (so chi^2_min = 0 exists); the fit must find it. Gives the recovery rate of the multi-start for each sub-case
# and the time per start. No real data enter except as the scale of the random points.
# PRE-REGISTERED: recovery (chi^2 < 0.01) in at least 80 per cent of trials with 150 starts for b, d, b2; a: 100 per cent.
# Run: py -3.11 q4_closure.py CASE NTRIAL NST > closure_CASE.txt
import sys, time, numpy as np
from q4_engine import CASES, start, target, obs13, fit
name, ntr, nst = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(770 + sum(map(ord, name)))
tg0 = target('2e16GeV'); build = CASES[name][0]; ok = 0; t0 = time.time(); tot = 0
for k in range(ntr):
    while True:
        o = obs13(*build(start(name, tg0, rng, k % 2))[:3]); o[12] = abs(o[12])
        if np.all(o > 1e-12) and o[0] < o[1] < o[2] and np.all(o[:9] > 1e-7): break
    c, x, pool = fit(name, o, rng, nst); ok += c < 0.01; tot += len(pool)
    print(f'trial {k}: chi^2_min {c:.3e} after {len(pool)} starts; target ratios m1/m3 u {o[0]/o[2]:.1e} d {o[3]/o[5]:.1e} e {o[6]/o[8]:.1e} |V| {o[9]:.3f} {o[10]:.4f} {o[11]:.5f}', flush=True)
print(f'{name}: recovered {ok} of {ntr}; {time.time() - t0:.0f} s for {tot} starts ({(time.time() - t0) / max(tot, 1):.2f} s per start)')
