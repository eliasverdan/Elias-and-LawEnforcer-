"""Test SP, O3 scoring step at point P (PROTOCOL_SP s.3): inflation/make_inputs.py P (the riders' input assembly, [TL]
where this test's two-loop outputs exist, else the riders' [E] rule), inflation/inf_score.py P (the riders' frozen IH /
IH-R cases, unchanged), then sp_thm.py P TAG; the inputs and score files are kept under the tag (E: before Check LD's
Part R at the point; F: after). Usage: py -3.11 -B sp_inf.py P TAG"""
import sys, os, shutil, subprocess, pathlib
HERE = pathlib.Path(__file__).resolve().parent
INF = HERE / 'inflation'
P, TAG = sys.argv[1], sys.argv[2]
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
for cmd, cwd in (([sys.executable, '-u', '-B', 'make_inputs.py', P], INF), ([sys.executable, '-u', '-B', 'inf_score.py', P], INF)):
    rc = subprocess.call(cmd, cwd=str(cwd), env=env)
    if rc:
        sys.exit(rc)
shutil.copyfile(INF / f'inputs_{P}.json', INF / f'inputs_{P}_{TAG}.json')
shutil.copyfile(INF / 'out' / f'inf_score_{P}.json', INF / 'out' / f'inf_score_{P}_{TAG}.json')
sys.exit(subprocess.call([sys.executable, '-u', '-B', 'sp_thm.py', P, TAG], cwd=str(HERE), env=env))
