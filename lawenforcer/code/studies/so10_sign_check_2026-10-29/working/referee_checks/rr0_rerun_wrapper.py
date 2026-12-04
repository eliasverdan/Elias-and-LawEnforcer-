"""rr0_rerun_wrapper.py -- referee rerun of the authors' UNMODIFIED scripts, with the log destinations redirected.

Why a wrapper: run as-is, so10s_run.py would create out/so10s_run_run2_output.txt (a new "run of record" in the
authors' folder) and so10s_posthoc_c4.py would overwrite posthoc/so10s_posthoc_c4_output.txt. The referee may not
edit or add files there. So this wrapper imports the authors' files from their own folder (byte-identical, hashes
printed below), changes only the three output-directory attributes of so10s_common (OUT, DEV, and HERE for the
post-hoc script) to point into referee_checks/rerun/, and executes the scripts with runpy as __main__.

Run with:  python -B rr0_rerun_wrapper.py {run|dev|posthoc}   (-B: no __pycache__ writes in the authors' folder)
"""
import sys, pathlib, runpy, hashlib

HERE = pathlib.Path(__file__).resolve().parent
AUTH = HERE.parent                                   # the authors' working/ folder
RR = HERE / 'rerun'
RR.mkdir(exist_ok=True)
sys.path.insert(0, str(AUTH))
sys.dont_write_bytecode = True

mode = sys.argv[1] if len(sys.argv) > 1 else 'run'
for name in ('so10s_common.py', 'so10s_chars.py', 'so10s_run.py', 'so10s_posthoc_c4.py'):
    print('[wrapper] sha256', name, hashlib.sha256((AUTH / name).read_bytes()).hexdigest(), flush=True)

import so10s_common as CM                            # the authors' module, unmodified on disk
if mode in ('run', 'dev'):
    CM.OUT = RR / 'out'
    CM.DEV = RR / 'dev'
    CM.OUT.mkdir(exist_ok=True)
    CM.DEV.mkdir(exist_ok=True)
    sys.argv = [str(AUTH / 'so10s_run.py'), mode]
    runpy.run_path(str(AUTH / 'so10s_run.py'), run_name='__main__')
elif mode == 'posthoc':
    CM.HERE = RR                                     # the post-hoc script writes to HERE / 'posthoc'
    sys.argv = [str(AUTH / 'so10s_posthoc_c4.py')]
    runpy.run_path(str(AUTH / 'so10s_posthoc_c4.py'), run_name='__main__')
