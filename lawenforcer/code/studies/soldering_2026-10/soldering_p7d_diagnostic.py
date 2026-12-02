"""Diagnostic for check P7d of soldering_checks.py (NOTE.md section 3.2; written after run 1).

Run 1 reported that, for 1 of the first 100 kept potentials, the interior-minimum type list differed between 40 and
200 starts. The log does not say how. This script replays exactly the same random streams (P7a: draws, then the
40-start analyses in order; P7d: the 200-start analyses) and prints the differing cases in full.
The functions are taken from soldering_checks.py itself (its source up to the P7a block, executed with print
silenced), so there is one source of truth.
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / "soldering_checks.py").read_text(encoding="utf-8")
cut = src.index("# ---------------------------------------------------------------- P7a general quartic potentials")
RECONF = 'sys.stdout.reconfigure(newline="\\n")'
assert src[:cut].count(RECONF) == 1
ns = {"__file__": str(HERE / "soldering_checks.py"), "__name__": "soldering_checks_functions",
      "print": lambda *a, **k: None}
exec(compile(src[:cut].replace(RECONF, "pass"), "soldering_checks.py", "exec"), ns)
sys.stdout.reconfigure(newline="\n")
np = ns["np"]
SEED = ns["SEED"]
analyse_sector, global_unconstrained = ns["analyse_sector"], ns["global_unconstrained"]
sector_type, mult_label, quartic_sphere_min = ns["sector_type"], ns["mult_label"], ns["quartic_sphere_min"]

rg7 = np.random.default_rng(SEED + 7)
draws = [rg7.normal(size=11) for _ in range(3000)]           # run 1 drew all 3000 before any analysis
kept = []
for c in draws:
    cq = c[[6, 7, 8, 9, 10]]
    if quartic_sphere_min(cq) > 1e-6 * np.abs(cq).sum():
        kept.append(c)
        if len(kept) == 100:
            break
rec = []
for c in kept:
    mins, bi, bb, nb = analyse_sector(c, 40, rg7)
    _, gp, gx = global_unconstrained(c, 40, rg7)
    rec.append((mins, mult_label(gp, gx), bi, bb))
rgr = np.random.default_rng(SEED + 10)
n_diff = 0
for i, c in enumerate(kept):
    mins, bi, bb, nb = analyse_sector(c, 200, rgr)
    _, gp, gx = global_unconstrained(c, 200, rgr)
    t40 = sorted(sector_type(p) for _, p in rec[i][0].values())
    t200 = sorted(sector_type(p) for _, p in mins.values())
    if t40 != t200 or mult_label(gp, gx) != rec[i][1]:
        n_diff += 1
        print(f"kept potential #{i}: c4 = {c[6]:+.4f}")
        for lab, mm, b_i, b_b in (("40 starts", rec[i][0], rec[i][2], rec[i][3]), ("200 starts", mins, bi, bb)):
            print(f"  {lab}: best interior V = {b_i:.6g}, best boundary V = {b_b:.6g}")
            for V, pat in sorted(mm.values(), key=lambda t: t[0]):
                print(f"    V = {V:.6g}  type {sector_type(pat)}  values {[(round(v, 5), m) for v, m in pat]}")
        print(f"  unconstrained global pattern: 40 starts {rec[i][1]}, 200 starts {mult_label(gp, gx)}")
print(f"potentials differing: {n_diff} of {len(kept)} (run 1 reported 1)")
