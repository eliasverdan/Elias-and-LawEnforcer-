"""Test HSM, a supplementary reading (not decisive; GL-HS s.2.4 (i)). Written after hsm_analyze.py's output was read.

From the 'family' records the runs already wrote (the model-G family traced on the interpolant at every tan b), it
prints per setting and branch:
 - the number of family points;
 - how many pass S1 and |E| <= 0.01 on the interpolant;
 - the tan b range of the passing points.
A passing family point off the tan b grid would be a candidate self-consistent solution between grid values, like
GL-HS's exploratory pockets (its D3). These are interpolant readings, not refined solutions.

EXPECTED OUTCOME (not a prediction): passing points at case H across much of the grid; at f = 0.5681, none or a few
narrow tan b windows.
"""
import glob
import json
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
for fn in sorted(glob.glob(str(HERE / 'out' / '*_mpsc_t*.jsonl'))):
    name = pathlib.Path(fn).stem
    for line in open(fn, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') != 'family':
            continue
        tp = r.get('tanb_pass') or []
        rng = f'{min(tp):.4g}-{max(tp):.4g}' if tp else 'none'
        print(f"{name} sig {r['sig']:+d}: family points {r['npts']}, passing S1 and |E| <= 0.01: {r['npass']}, "
              f"passing tan b {rng} ({len(tp)} distinct values); family tan b range {r.get('tanb_range')}")
