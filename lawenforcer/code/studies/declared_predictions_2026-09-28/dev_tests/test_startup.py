"""Dev unit test (not a DIP run): startup(), write_json(), require_controls() with RESULTS / SCRATCH redirected to
this folder's fake_results/ (nothing is written to SR/results)."""
import sys, pathlib, json, shutil
HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = HERE.parents[2] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
import dip_common as C  # noqa: E402

FAKE = HERE / 'fake_results'
if FAKE.exists():
    shutil.rmtree(FAKE)
FAKE.mkdir()
C.RESULTS = FAKE
C.SCRATCH = FAKE / 'dip_scratch'
orig_out, orig_err = sys.stdout, sys.stderr


def restore():
    sys.stdout, sys.stderr = orig_out, orig_err


ctx = C.startup('controls', __file__, argv=['--run', '7'])
ctx.record['controls'] = {k: {'pass': True} for k in C.CONTROL_NAMES}
ctx.record['all_pass'] = True
ctx.save()
r = ctx.rng('K11')
restore()
print('controls startup ok; files:', sorted(p.name for p in FAKE.iterdir()))
print('seed line check: first draw of default_rng(20260939) =', r.random())
# a second startup with the same run must abort (log exists)
try:
    C.startup('controls', __file__, argv=['--run', '7'])
    print('ERROR: no abort')
except SystemExit as e:
    restore(); print('same-run relaunch aborts with code', e.code)
# structure gate passes for run 7
ctx2 = C.startup('structure', __file__, argv=['--run', '7'])
restore()
print('structure gate passed:', ctx2.record['control_gate'])
# structure gate for another run aborts
try:
    C.startup('structure', __file__, argv=['--run', '8'])
    print('ERROR: no abort')
except SystemExit as e:
    restore(); print('structure run 8 (controls are run 7) aborts with code', e.code)
# failed control aborts
rec = json.loads((FAKE / 'dip_controls.json').read_text(encoding='utf-8'))
rec['controls']['K8']['pass'] = False
rec['all_pass'] = False
(FAKE / 'dip_controls.json').write_text(json.dumps(rec), encoding='utf-8')
(FAKE / 'dip_controls_run7.json').write_text(json.dumps(rec), encoding='utf-8')
(FAKE / 'dip_run_run7_output.txt').unlink(missing_ok=True)
try:
    C.startup('run', __file__, argv=['--run', '7'])
    print('ERROR: no abort')
except SystemExit as e:
    restore(); print('run with failed K8 aborts with code', e.code)
print('log tail:', (FAKE / 'dip_run_run7_output.txt').read_text(encoding='utf-8').strip().splitlines()[-2:])
print('json keys:', sorted(json.loads((FAKE / 'dip_controls_run7.json').read_text(encoding='utf-8')).keys()))
shutil.rmtree(FAKE)
print('done')
