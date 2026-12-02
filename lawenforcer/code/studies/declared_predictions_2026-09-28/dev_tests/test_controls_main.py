"""Dev unit test (not a DIP run): dip_controls.main() plumbing with stub controls, RESULTS / SCRATCH redirected to
fake_results_controls/ (nothing is written to SR/results): JSON schema, the rule-12 gate on a passing and on a failed
series, a crashing control recorded as failed."""
import sys, pathlib, json, shutil
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_controls as K  # noqa: E402
C = K.C
import numpy as np  # noqa: E402

FAKE = HERE / 'fake_results_controls'
if FAKE.exists():
    shutil.rmtree(FAKE)
FAKE.mkdir()
C.RESULTS, C.SCRATCH = FAKE, FAKE / 'dip_scratch'
C.import_fst_check2(scratch=HERE / 'scratch', log=lambda *a: None)     # main() then finds it imported
orig = sys.stdout, sys.stderr
real = K.CONTROLS


def stub_ok(ctx):
    return {'pass': True, 'x': np.arange(3)}


def stub_crash(ctx):
    raise RuntimeError('deliberate crash (test)')


K.CONTROLS = tuple((n, stub_ok) for n, _ in real)
ok = K.main(['--run', '5'])
sys.stdout, sys.stderr = orig
rec = json.loads((FAKE / 'dip_controls.json').read_text(encoding='utf-8'))
print('stub main: returned %s ; json run %s all_pass %s controls %s ; keys %s' % (
    ok, rec['run'], rec['all_pass'], sorted(rec['controls']), sorted(rec)))
print('require_controls on run 5:', C.require_controls(5, print)['all_pass'])
K.CONTROLS = tuple((n, (stub_crash if n == 'K8' else stub_ok)) for n, _ in real)
ok = K.main(['--run', '6'])
sys.stdout, sys.stderr = orig
rec = json.loads((FAKE / 'dip_controls_run6.json').read_text(encoding='utf-8'))
print('crash main: returned %s ; all_pass %s ; failed %s ; K8 error recorded: %s' % (
    ok, rec['all_pass'], rec['failed'], 'deliberate crash' in rec['controls']['K8'].get('error', '')))
try:
    C.require_controls(6, print)
    print('ERROR: gate did not abort')
except SystemExit as ex:
    sys.stdout, sys.stderr = orig
    print('gate on the failed series aborts with code', ex.code)
log = (FAKE / 'dip_controls_run6_output.txt').read_text(encoding='utf-8')
print('run-6 log contains the traceback: %s ; summary line: %s' % ('RuntimeError: deliberate crash' in log,
      [l for l in log.splitlines() if l.startswith('all_pass')]))
shutil.rmtree(FAKE, ignore_errors=True)
print('done')
