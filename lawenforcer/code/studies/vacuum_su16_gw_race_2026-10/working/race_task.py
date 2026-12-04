"""Run one race_common.task_race in its own process (RACE_FROZEN.txt R9; the bidoublet test's bd_task.py pattern):
the driver starts one of these per kappa. The result is written to a temporary file and then renamed into place.
Usage: python race_task.py <kappa> <result.json>
"""
import os
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import race_common as RC  # noqa: E402
import numpy as np  # noqa: E402

np.savez = np.savez_compressed    # compressed state files, as bd_task N4 (the quartic tensor is mostly exact zeros)
kap = float(sys.argv[1])
out = pathlib.Path(sys.argv[2])
r = RC.task_race(kap, save=True)
out.parent.mkdir(parents=True, exist_ok=True)
tmp = out.with_suffix('.tmp')
tmp.write_text(json.dumps(r), encoding='utf-8')
os.replace(tmp, out)
