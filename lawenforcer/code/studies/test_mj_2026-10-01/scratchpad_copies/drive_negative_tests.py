"""The driver's refusals (dry; about a minute): each case runs msj_drive.py with a given environment and arguments and
must exit with code 2 before launching any job.  Output: NOTES/dry/msj_drive_negative_tests_output.txt (overwritten by
each run of this harness; the first version's output, before the one-driver-at-a-time guard, is kept as
msj_drive_negative_tests_v1_output.txt).  Most cases refuse before the driver opens its log (no file is written).
Run numbers taken: 9002 (the first version's no-controls case), 9003 (no controls record: the driver's log opens, then
it stops), 9004 (a driver waiting with --wait-controls, stopped by this harness after the second-driver case)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import os
import pathlib
import subprocess
import sys
import time

SCRIPTS = pathlib.Path(str(_REPO / "code/scripts"))
DRY = SCRIPTS.parent / "studies/test_mj_2026-10-01/dry"
PY = __import__("sys").executable
BASE = {k: v for k, v in os.environ.items() if not k.startswith(('MSJ_', 'MSIG_'))}
BASE['PYTHONIOENCODING'] = 'utf-8'
DRYENV = dict(MSJ_DRY='1', MSJ_NO_SIGMA='1', MSJ_GRID='18.50')
lines = ['msj_drive.py refusals (dry), %s' % time.strftime('%Y-%m-%d %H:%M:%S'), '']
ok_all = True


def case(name, env, args, allow_new=False, expect_in=None):
    global ok_all
    before = set(p.name for p in DRY.iterdir())
    r = subprocess.run([PY, str(SCRIPTS / 'msj_drive.py')] + args, cwd=str(SCRIPTS), env=dict(BASE, **env),
                       capture_output=True, text=True, timeout=300)
    new = sorted(set(p.name for p in DRY.iterdir()) - before)
    out = (r.stdout + r.stderr).strip().splitlines()
    last = out[-1] if out else ''
    ok = (r.returncode == 2 and (allow_new or not new) and (expect_in is None or expect_in in last))
    ok_all &= ok
    lines.append('%-82s exit %d ; new files %s ; %s' % (name, r.returncode, new, 'PASS' if ok else 'FAIL'))
    lines.append('    ' + last)


case('dry switches without --dry', DRYENV, ['--run', '9001'], expect_in='development switches')
case('--dry without MSJ_NO_SIGMA', dict(MSJ_DRY='1'), ['--run', '9001', '--dry'], expect_in='MSJ_NO_SIGMA=1')
case('--dry with MSJ_THETA0_SIGMA', dict(DRYENV, MSJ_THETA0_SIGMA='1'), ['--run', '9001', '--dry'],
     expect_in='MSJ_THETA0_SIGMA')
case('a real run before the freeze (EXPECTED_SHA = TO_BE_FROZEN)', {}, ['--run', '9001'], expect_in='TO_BE_FROZEN')
case('M-Sigma\'s switch MSIG_DRY', dict(DRYENV, MSIG_DRY='1'), ['--run', '9001', '--dry'], expect_in='MSIG_DRY')
case('a run number already used (21)', DRYENV, ['--run', '21', '--dry'], expect_in='is taken')
case('--resume R with N = R', DRYENV, ['--run', '9001', '--resume', '9001', '--dry'], expect_in='new run number')
case('--resume with no latest records to continue', DRYENV, ['--run', '9001', '--resume', '21', '--dry'],
     expect_in='nothing to resume')
case('--selftest-refusal without --dry', {}, ['--run', '9001', '--selftest-refusal'], expect_in='dry-run check')
# a driver alive in the same output directory: run 9004 waits for its (missing) controls record
w = subprocess.Popen([PY, str(SCRIPTS / 'msj_drive.py'), '--run', '9004', '--dry', '--wait-controls'], cwd=str(SCRIPTS),
                     env=dict(BASE, **DRYENV), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
ev = DRY / 'msj_drive_run9004_events.jsonl'
for _ in range(60):
    if ev.exists() and ev.stat().st_size > 0:
        break
    time.sleep(1)
time.sleep(2)
lines.append('(run 9004 started with --wait-controls and no controls record: it waits; pid %d, alive %s)'
             % (w.pid, w.poll() is None))
case('another driver alive in the same directory (run 9005 while 9004 waits)', DRYENV, ['--run', '9005', '--dry'],
     expect_in='another driver')
w.kill()
w.wait(timeout=60)
wout = (w.stdout.read() or '').strip().splitlines()
lines.append('(run 9004 stopped by the harness; its last line: %s)' % (wout[-1] if wout else ''))
case('no controls record of the run (run 9003; its log opens, then it stops; the stopped 9004 does not block it)',
     DRYENV, ['--run', '9003', '--dry'], allow_new=True, expect_in='no controls record')
lines.append('')
lines.append('ALL REFUSALS AS EXPECTED' if ok_all else 'A CASE DID NOT REFUSE AS EXPECTED')
txt = '\n'.join(lines) + '\n'
(DRY / 'msj_drive_negative_tests_output.txt').write_text(txt, encoding='ascii', errors='backslashreplace')
print(txt)
sys.exit(0 if ok_all else 1)
