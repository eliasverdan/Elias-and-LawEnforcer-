"""Post-hoc detail for section 3 (12 Oct 2026; reported only): how far the OPEN-ONLY disc minima of the run-2
candidates sit from the closed-string windows (P5), and the closest cases.

For each OPEN-ONLY candidate: per torus the log-distance from u_min to the nearest allowed u
(rectangular: u >= 2; tilted: u <= 1 - sqrt3/2 or u >= 1 + sqrt3/2), the worst torus, and E0 margins at u_min.
"""
import json
import math
import os
import sys

import numpy as np

import t0p_common as T
import t0p_moduli as Mo

sys.stdout.reconfigure(newline="\n")
HERE = os.path.dirname(os.path.abspath(__file__))


def window_deficit(u, b2s):
    out = []
    for uI, b2 in zip(u, b2s):
        if b2 == 0:
            d = max(0.0, math.log(T.U_RECT_LO / uI))
        else:
            if uI <= T.U_TILT_LO or uI >= T.U_TILT_HI:
                d = 0.0
            else:
                d = min(math.log(uI / T.U_TILT_LO), math.log(T.U_TILT_HI / uI))
        out.append(d)
    return out


def main():
    with open(os.path.join(HERE, "t0p_search_run2.json"), encoding="utf-8") as f:
        outs = json.load(f)
    rows = []
    for o in outs:
        b2s = tuple(o["b2s"])
        cands = o["results"]["closed"]["1"]["candidates"]
        for k, cnd in enumerate(cands):
            st = [(4, tuple(map(tuple, cnd["a"]))), (2, tuple(map(tuple, cnd["b"]))), (2, tuple(map(tuple, cnd["c"])))]
            st += [(int(N), tuple(map(tuple, d))) for N, d in cnd["hidden"]]
            r = Mo.analyse(st, b2s, "", verbose=False)
            if r["label"] != "OPEN-ONLY":
                continue
            d = window_deficit(r["u"], b2s)
            rows.append((max(d), b2s, k, st, r, d))
    rows.sort(key=lambda x: x[0])
    print("t0p_moduli_detail.py -- OPEN-ONLY disc minima of the run-2 candidates vs the closed windows (post hoc)")
    print(f"OPEN-ONLY candidates: {len(rows)}")
    if rows:
        worst = [x[0] for x in rows]
        print(f"worst-torus log-deficit: min {min(worst):.3f} (factor {math.exp(min(worst)):.3f}), "
              f"median {sorted(worst)[len(worst) // 2]:.3f}, max {max(worst):.3f}")
        by_class = {}
        for x in rows:
            by_class.setdefault(x[1], []).append(x[0])
        for b2s, v in by_class.items():
            print(f"  class {b2s}: {len(v)} OPEN-ONLY, best worst-torus deficit {min(v):.3f} (factor {math.exp(min(v)):.3f})")
        print("closest five:")
        for dmax, b2s, k, st, r, d in rows[:5]:
            print(f"  class {b2s} #{k}: u_min {[round(x, 4) for x in r['u']]}, per-torus log-deficit "
                  f"{[round(x, 3) for x in d]}, min E0 {min(e for _, _, e in r['pairs']):.4f}, "
                  f"Vol_a/Vol_b {r['vol_a_over_b']:.3f}")
            print(f"     stacks {[(N, [(n, M / 2) for n, M in c]) for N, c in st]}")


if __name__ == "__main__":
    main()
