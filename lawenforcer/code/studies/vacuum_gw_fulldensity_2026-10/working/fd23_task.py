"""Run one fd23_common.task_fd in its own process (S23_FROZEN.txt D11). The result is written to a temporary file and
then renamed into place. Usage: python fd23_task.py <kappa> <save 0/1> <result.json>
"""
import os
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fd23_common as F23  # noqa: E402

kap, save = float(sys.argv[1]), sys.argv[2] == '1'
out = pathlib.Path(sys.argv[3])
F23.SCR.mkdir(parents=True, exist_ok=True)
r = F23.task_fd(kap, save)
out.parent.mkdir(parents=True, exist_ok=True)
tmp = out.with_suffix('.tmp')
tmp.write_text(json.dumps(r), encoding='utf-8')
os.replace(tmp, out)
