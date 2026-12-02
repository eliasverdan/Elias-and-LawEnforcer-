"""Run one bd_common.task_bd in its own process (BD_FROZEN.txt post-run note N2): the driver starts one of these per
kappa instead of a process pool. The result is written to a temporary file and then renamed into place.
Usage: python bd_task.py <kappa> <diag 0/1> <save 0/1> <result.json>
"""
import os
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bd_common as BC  # noqa: E402
import numpy as np  # noqa: E402

np.savez = np.savez_compressed    # N4: compressed state files (the quartic tensor is 99% exact zeros)
kap, diag, save = float(sys.argv[1]), sys.argv[2] == '1', sys.argv[3] == '1'
save = True                       # N4: every task saves its states at t1 and t_D5 (for P1 and the referee)
out = pathlib.Path(sys.argv[4])
r = BC.task_bd(kap, diag, save)
out.parent.mkdir(parents=True, exist_ok=True)     # N3: the directory can vanish while the task runs
tmp = out.with_suffix('.tmp')
tmp.write_text(json.dumps(r), encoding='utf-8')
os.replace(tmp, out)
