"""Referee: the 2L points of Test MP-SC with the scalar sector run on the TWO-loop rematched gauge trajectory (the one on
which the start is defined), for all 12 combos. The fixed point Lambda*_2L does not depend on which trajectory the
scalar sector runs on (the meeting point is found on the two-loop rematched run in both constructions), so the record's
Lambda*_2L is used (ref_fp.py reproduces it to ~2e-7 at two combos). Classified with the frozen rule (u recomputed).
Usage: py -3.11 ref_2Lc_all.py > ref_2Lc_all_output.txt"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as RC
L = RC.L

T0 = time.time()
R = RC.Ref()
REC = RC.read_records(HERE.parent)
R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
cnt = {}
rows = []
for case in R3:
    fm, pat = case
    for flab in FITS:
        t1 = time.time()
        fit = L.fit_by_label(flab)
        su, info = R.up1(fm, pat, fit, RC.LTOP0)
        r2 = REC[(RC.ckey(case), flab, '2L')]; r1 = REC[(RC.ckey(case), flab, '1L')]
        out = R.final(fm, pat, flab, su, r2['Lstar'], 2, need_u=True, second=False)
        a = abs(math.log(out['rho_re']))
        w = 'SC-CONSISTENT' if a <= out['u'] else 'SC-WITHIN-HO' if a <= RC.LN125 else 'SC-OUTSIDE'
        cnt[w] = cnt.get(w, 0) + 1
        rows.append((case, flab, out['rho_re'], a, w))
        g = out['g_at_start']
        print(f"{str(case):16s} {flab:7s}: Lambda*_2L {r2['Lstar']:.6e}; rho' test-2L {r2['rho_re']:.5f} -> consistent "
              f"{out['rho_re']:.5f} (x{out['rho_re'] / r2['rho_re']:.4f}); 1L {r1['rho_re']:.5f}; |ln rho'| {a:.4f} "
              f"(ln1.25 - |ln| {RC.LN125 - a:+.4f}); u {out['u']:.4f}; B' {out['B_re']:.4e}; crossing' "
              f"{out['crossing_re']}; g at start {g[0]:.6f}/{g[1]:.6f}; max coupling {out['max_coupling_below_start']:.3f}"
              f" -> {w} ({time.time() - t1:.0f} s)", flush=True)
print('\ncounts, consistent 2L (K-checks not redone here):', cnt, flush=True)
print(f'done in {time.time() - T0:.0f} s', flush=True)
