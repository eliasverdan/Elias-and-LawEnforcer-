# Q4 step 5: NULL TEST, run BEFORE the real data are fitted by anything in this folder.
# Design of REPORT_Q3 section 5.4 extended to the leptons: each of the NINE masses (six quarks, three charged leptons) is
# multiplied by an independent log-uniform factor in [1/3, 3]; each of |V_us|, |V_cb|, |V_ub| by a log-uniform factor in
# [1/2, 2]; J = s |V_us||V_cb||V_ub| with s uniform in (0.05, 1). Base point: the 2e16 GeV inputs (or M_Z if asked).
# Same tolerances as the real fit. The fake sets depend only on (SCALE, SEED), so every sub-case sees the SAME fake sets.
# Solver: q4_chart.fit for b and d (384 starts = 6 per discrete branch), q4_engine.fit for the others (NST starts).
# The real data go through exactly the same call in q4_real.py, AFTER this has finished.
# PRE-REGISTERED (engine header, repeated): for b and d fewer than 15 per cent of fake sets reach chi^2 < 4 and fewer
# than 5 per cent chi^2 < 1; for a more than 50 per cent reach chi^2 < 4.
# Run: py -3.11 q4_null.py CASE SCALE SEED NFAKE NST > null/null_CASE_SCALE_SEED.txt
import sys, time, numpy as np
import q4_engine as E, q4_chart as C
case, scale, seed, nfake, nst = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
real = E.target(scale); frng = np.random.default_rng(1000 + seed); rng = np.random.default_rng(9000 + 17 * seed + sum(map(ord, case)))
for k in range(nfake):
    tg, s = E.fake(real, frng); t0 = time.time()
    if case in ('b', 'd'): c, x, br, pool = C.fit(case, tg, rng, nst); n = len(pool)
    else: c, x, pool = E.fit(case, tg, rng, nst); n = len(pool)
    print(f'FAKE {c:.4f}  starts {n}  factors {np.array2string(tg[:12] / real[:12], precision=2, max_line_width=200)}  s = {s:.2f}  ({time.time() - t0:.0f} s)', flush=True)
