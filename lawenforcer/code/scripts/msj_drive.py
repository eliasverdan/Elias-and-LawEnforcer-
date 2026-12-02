"""msj_drive.py -- Test M-J, the real-run driver (protocol sec. 6; referee r3's m3).

ORDER.  The author runs `python msj_controls.py --run N` first, then `python msj_drive.py --run N`.  With
--wait-controls the driver may be started first: it waits for the controls record of run N.  Either way it starts
nothing unless that record shows every control passing.

WHAT IT DOES (protocol sec. 6, steps 2-5; step 0's scheduling hint at every launch):
  stage 1   the twelve map curves (msj_run.py curve Z1 ... F6), launched together (at most --maxp at once);
  plan1     msj_run.py plan.  After stage 1 the driver launches only the jobs that a plan lists (its state['jobs'],
            msj_common.plan_jobs): the stage-2 curves, then (FAIL and INCONCLUSIVE paths) the 36 census parts in
            census_queue's order (the closest cells first).  They run as one queue on at most --maxp processes; a new
            job starts whenever one finishes, and every job runs to completion;
  plan2     msj_run.py plan again; with no new job listed, the queue is over;
  collect   msj_run.py collect, once.
Every launch is followed by `qos_set.py <pid>` (power throttling off, below-normal priority; our own processes only).
Each job's console output is kept in msj_drive_runN_<job>_console.txt.  Every launch and exit is written to the
driver log msj_drive_runN_log.txt and to msj_drive_runN_events.jsonl, and the summary goes to msj_drive_runN.json.
All of these files are in the output directory: SR/results, or with --dry SR/notes/test_mj_2026-10-01/dry.

THE RULES IT KEEPS (referee r3's m3; protocol rule 0.2.6):
- It never reuses a run number.  It refuses to start if run N already has any log, record, checkpoint or driver
  file, apart from the controls record of run N.
- It refuses to start while another msj_drive.py is alive in the same output directory, since two drivers would
  overwrite each other's latest records.  A driver is alive if the pid of its start event is still running and its
  events file has no end event.
- A fresh run (no --resume) also refuses to start if the output directory holds latest records of an earlier M-J
  run.  An earlier run is continued with --resume.
- It judges each job by its exit code and its files:
    exit 0 and the job's record exists -> finished;
    a non-zero exit and no log -> REFUSED before its log opened (argument validation, or the schedule's pre-check;
      its run number stays free).  It is reported and dropped from the queue, and never waited on;
    otherwise (a non-zero exit, or exit 0 without a record, with its log kept) -> FAILED after start-up.  It is
      reported and never retried.
  A job is launched at most once by one driver run.
- A job whose record exists is never launched again, whatever code failures the record holds.  Rule 0.2.6 decides
  what those failures mean.
- --resume R, given with a NEW run number N, continues run R.  The plans of run N read the latest records (run R's)
  and list only the jobs whose records are missing; only these are launched, under run N.  A census part that has a
  checkpoint of run R takes over its finished points through msj_run.py's --resume R.  Each launch is a recorded
  deviation (in the driver log and the summary); collect records the mixed run numbers and the census resumes.  The
  driver refuses to resume while a job launched by run R's driver is still running.
- Without --dry it refuses the development switches MSJ_DRY, MSJ_NO_SIGMA, MSJ_GRID, MSJ_THETA0_SIGMA and
  MSJ_FORCE_PATH, and it needs the frozen protocol (EXPECTED_SHA set).  With --dry it needs MSJ_DRY=1 and
  MSJ_NO_SIGMA=1 (blindness) and refuses MSJ_THETA0_SIGMA, which is a switch of the dry controls only.  M-Sigma's
  switches (MSIG_*) are refused in both cases.

USAGE (the Codex CPython 3.12 runtime, from SR/scripts):
  python msj_drive.py --run N [--maxp 12] [--poll 10] [--wait-controls] [--resume R] [--dry]
  python msj_drive.py --run N --dry --selftest-refusal   (dry only, before stage 1: two jobs that msj_run.py refuses
      before its log opens -- a malformed part and a census that is not due -- must come back REFUSED, unwaited)
EXIT CODES: 0 every job finished and the last plan lists no job; 1 the run is incomplete (a job was refused or
failed, or the last plan still lists jobs); 2 the driver refused to start or could not continue (a plan or collect
failed).
"""
import argparse
import ctypes
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
DEVSW = ('MSJ_DRY', 'MSJ_NO_SIGMA', 'MSJ_GRID', 'MSJ_THETA0_SIGMA', 'MSJ_FORCE_PATH')
MSIG = ('MSIG_DRY', 'MSIG_NO_SIGMA', 'MSIG_GRID')


def refuse(msg):
    print('msj_drive: REFUSED: %s' % msg, flush=True)
    sys.exit(2)


ap = argparse.ArgumentParser(description='Test M-J, the real-run driver (protocol sec. 6)')
ap.add_argument('--run', type=int, required=True, help='the run number (fresh: never used before)')
ap.add_argument('--maxp', type=int, default=12, help='at most this many jobs at once (default 12)')
ap.add_argument('--poll', type=float, default=10.0, help='seconds between checks of the running jobs (default 10)')
ap.add_argument('--wait-controls', action='store_true', help='wait for the controls record of run N')
ap.add_argument('--resume', type=int, default=None, metavar='R', help='continue run R under the new run number N')
ap.add_argument('--dry', action='store_true', help='a dry run (pre-freeze; needs MSJ_DRY=1 and MSJ_NO_SIGMA=1)')
ap.add_argument('--selftest-refusal', action='store_true', help='(dry only) the refusal path on two refused jobs')
ARGS = ap.parse_args()
if ARGS.selftest_refusal and (not ARGS.dry or ARGS.resume is not None):
    print('msj_drive: REFUSED: --selftest-refusal is a dry-run check (with --dry, without --resume)', flush=True)
    sys.exit(2)
RUN = int(ARGS.run)
if RUN < 1 or ARGS.maxp < 1 or ARGS.poll <= 0:
    refuse('--run, --maxp and --poll must be positive')
if ARGS.resume is not None and ARGS.resume == RUN:
    refuse('--resume R needs a new run number N != R (a run number is never reused)')
_on = [k for k in DEVSW if os.environ.get(k)]
_msig = [k for k in MSIG if os.environ.get(k)]
if _msig:
    refuse('M-Sigma\'s development switches %s are set' % _msig)
if ARGS.dry:
    if os.environ.get('MSJ_DRY') != '1' or os.environ.get('MSJ_NO_SIGMA') != '1':
        refuse('--dry needs MSJ_DRY=1 and MSJ_NO_SIGMA=1 (blindness: no Q solve with Sigma before the freeze)')
    if os.environ.get('MSJ_THETA0_SIGMA'):
        refuse('MSJ_THETA0_SIGMA is a switch of the dry controls only')
elif _on:
    refuse('the development switches %s are set; a real run refuses them (a dry run needs --dry)' % _on)

import msj_common as MJ                          # noqa: E402  (it reads the switches at import)

if bool(MJ.DRY) != bool(ARGS.dry):
    refuse('the mode of msj_common (dry %s) differs from --dry %s' % (MJ.DRY, ARGS.dry))
if not ARGS.dry and MJ.EXPECTED_SHA == 'TO_BE_FROZEN':
    refuse('EXPECTED_SHA is TO_BE_FROZEN: the protocol is not frozen (a dry run needs --dry)')
OUT = MJ.OUT
OUT.mkdir(parents=True, exist_ok=True)
PY = sys.executable
ENV = dict(os.environ, PYTHONIOENCODING='utf-8')


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def run_files(n):
    """The files of run n in the output directory (logs, records, checkpoints, the driver's own files)."""
    tails = ('_run%d_output.txt' % n, '_run%d.json' % n, '_run%d_checkpoint.jsonl' % n)
    return sorted(p.name for p in OUT.glob('msj_*') if p.name.endswith(tails)
                  or p.name.startswith('msj_drive_run%d_' % n) or p.name == 'msj_drive_run%d.json' % n)


def latest_job_records():
    """The latest records of M-J jobs (msj_<job>.json without a run number), apart from the controls'."""
    return sorted(p.name for p in OUT.glob('msj_*.json') if '_run' not in p.name and p.name != 'msj_controls.json'
                  and p.name.startswith(('msj_curve_', 'msj_census_', 'msj_plan', 'msj_collect')))


def pid_alive(pid):
    """Whether a process with this pid is running (Windows: OpenProcess and GetExitCodeProcess == STILL_ACTIVE)."""
    try:
        if os.name == 'nt':
            k32 = ctypes.WinDLL('kernel32', use_last_error=True)
            k32.OpenProcess.restype = ctypes.c_void_p
            h = k32.OpenProcess(0x1000, False, int(pid))     # PROCESS_QUERY_LIMITED_INFORMATION
            if not h:
                return False
            code = ctypes.c_ulong()
            ok = k32.GetExitCodeProcess(ctypes.c_void_p(h), ctypes.byref(code))
            k32.CloseHandle(ctypes.c_void_p(h))
            return bool(ok and code.value == 259)            # STILL_ACTIVE
        os.kill(int(pid), 0)
        return True
    except Exception:
        return False


def read_events(path):
    out = []
    for ln in path.read_text(encoding='ascii', errors='replace').splitlines():
        try:
            out.append(json.loads(ln))
        except ValueError:
            continue
    return out


def drivers_alive():
    """Other drivers of this output directory that are still running: a start event with a live pid, no end event."""
    alive = []
    for p in sorted(OUT.glob('msj_drive_run*_events.jsonl')):
        ev = read_events(p)
        st = [e for e in ev if e.get('kind') == 'start' and e.get('pid')]
        if st and not any(e.get('kind') == 'end' for e in ev) and pid_alive(st[0]['pid']):
            alive.append((p.name, st[0]['pid']))
    return alive


# ---- one driver at a time; the run number is never reused -----------------------------------------------------------
_alive = drivers_alive()
if _alive:
    refuse('another driver of %s is still running %s: wait for it (or stop it) first' % (OUT, _alive))
_taken = [f for f in run_files(RUN) if f not in ('msj_controls_run%d_output.txt' % RUN, 'msj_controls_run%d.json' % RUN)]
if _taken:
    refuse('run number %d is taken (%d files, e.g. %s): a run number is never reused (rule 0.2.6); use a new one, '
           'after msj_controls.py --run N\'' % (RUN, len(_taken), _taken[:4]))
if ARGS.resume is None and latest_job_records():
    refuse('the output directory holds latest records of an earlier run (%s ...): continue it with --resume R'
           % latest_job_records()[:3])
if ARGS.resume is not None and not latest_job_records():
    refuse('nothing to resume: no latest job records in %s' % OUT)

LOG = open(OUT / ('msj_drive_run%d_log.txt' % RUN), 'x', encoding='ascii', errors='backslashreplace', newline='\n')
EVENTS = open(OUT / ('msj_drive_run%d_events.jsonl' % RUN), 'x', encoding='ascii', newline='\n')
T0 = time.time()


def log(msg):
    line = '%s %s' % (time.strftime('%H:%M:%S'), msg)
    print(line, flush=True)
    LOG.write(line + '\n')
    LOG.flush()


def event(**kw):
    kw['t'] = time.strftime('%Y-%m-%d %H:%M:%S')
    EVENTS.write(json.dumps(kw, sort_keys=True) + '\n')
    EVENTS.flush()


SUMMARY = dict(run=RUN, resume_of=ARGS.resume, dry=bool(ARGS.dry), maxp=ARGS.maxp, out_dir=str(OUT), pid=os.getpid(),
               started=time.strftime('%Y-%m-%d %H:%M:%S'), switches={k: os.environ.get(k) for k in DEVSW},
               python=PY, source_sha256={f: sha_file(HERE / f) for f in ('msj_drive.py', 'msj_run.py', 'msj_common.py',
                                                                         'msj_controls.py', 'qos_set.py')},
               jobs=[], deviations=[], plans=[], collect=None, result=None)
log('Test M-J driver -- run %d%s -- %s -- output %s -- maxp %d'
    % (RUN, (' (resume of run %d)' % ARGS.resume) if ARGS.resume is not None else '',
       'DRY RUN (pre-freeze)' if ARGS.dry else 'REAL RUN', OUT, ARGS.maxp))
log('switches %s ; python %s' % (SUMMARY['switches'], PY))
log('source sha256 %s' % SUMMARY['source_sha256'])
event(kind='start', run=RUN, resume_of=ARGS.resume, dry=bool(ARGS.dry), pid=os.getpid(),
      source_sha256=SUMMARY['source_sha256'])


def finish(code, result):
    SUMMARY.update(result=result, exit_code=code, finished=time.strftime('%Y-%m-%d %H:%M:%S'),
                   seconds=round(time.time() - T0, 1))
    with open(OUT / ('msj_drive_run%d.json' % RUN), 'x', encoding='ascii', newline='\n') as fh:
        fh.write(json.dumps(SUMMARY, indent=1, sort_keys=True))
    log('DRIVER %s (exit code %d): %s' % ('DONE' if code == 0 else 'STOPPED', code, result))
    event(kind='end', exit_code=code, result=result)
    LOG.close()
    EVENTS.close()
    sys.exit(code)


# ---- the controls record of run N ----------------------------------------------------------------------------------
def controls_record():
    p = OUT / ('msj_controls_run%d.json' % RUN)
    if not p.exists():
        return None
    for _ in range(10):
        try:
            return json.loads(p.read_text(encoding='ascii'))
        except ValueError:                           # still being written
            time.sleep(3)
    return json.loads(p.read_text(encoding='ascii'))


ctrl = controls_record()
if ctrl is None and ARGS.wait_controls:
    log('waiting for msj_controls_run%d.json (run msj_controls.py --run %d)' % (RUN, RUN))
    last = time.time()
    while ctrl is None:
        time.sleep(30)
        ctrl = controls_record()
        if ctrl is None and time.time() - last > 600:
            log('still waiting for the controls record of run %d' % RUN)
            last = time.time()
if ctrl is None:
    finish(2, 'no controls record of run %d: run msj_controls.py --run %d first (or start with --wait-controls)'
           % (RUN, RUN))
_ctrl_ok = bool(ctrl.get('all_ok') is True and bool(ctrl.get('dry_run')) == bool(ARGS.dry) and ctrl.get('run') == RUN
                and ctrl.get('source_sha256', {}).get('msj_common.py') == SUMMARY['source_sha256']['msj_common.py'])
log('controls of run %d: all_ok %s ; dry %s ; made by this msj_common.py %s'
    % (RUN, ctrl.get('all_ok'), ctrl.get('dry_run'),
       ctrl.get('source_sha256', {}).get('msj_common.py') == SUMMARY['source_sha256']['msj_common.py']))
if not _ctrl_ok:
    finish(2, 'the controls record of run %d does not show every control passing for this code and mode: nothing is '
              'launched (the run is BROKEN)' % RUN)


# ---- run R still running? (resume) ----------------------------------------------------------------------------------
if ARGS.resume is not None:
    ev = OUT / ('msj_drive_run%d_events.jsonl' % ARGS.resume)
    if ev.exists():
        launched, exited = {}, set()
        for e in read_events(ev):
            if e.get('kind') == 'launch':
                launched[e['job']] = e.get('pid')
            elif e.get('kind') == 'exit':
                exited.add(e['job'])
        alive = [(j, p) for j, p in launched.items() if j not in exited and p and pid_alive(p)]
        if alive:
            finish(2, 'jobs launched by run %d\'s driver are still running %s: wait for them or stop them before '
                      'resuming' % (ARGS.resume, alive))
        log('resume of run %d: its driver launched %d jobs, %d without an exit record (none still running)'
            % (ARGS.resume, len(launched), len([j for j in launched if j not in exited])))
    else:
        log('resume of run %d: no driver events of that run (it was not driven by msj_drive.py); no running check'
            % ARGS.resume)
    dv = ('resume of run %d under run %d (rule 0.2.6): only the jobs whose records are missing are launched, each a '
          'recorded deviation' % (ARGS.resume, RUN))
    SUMMARY['deviations'].append(dv)
    log('DEVIATION: ' + dv)


# ---- the jobs ------------------------------------------------------------------------------------------------------
class Job:
    def __init__(self, args, name=None):
        self.args = list(args)
        if name is None:
            name = '%s_%s' % (args[0], '_'.join(args[1:])) if args[0] in ('curve', 'census') else args[0]
        self.name = name
        self.log = OUT / ('msj_%s_run%d_output.txt' % (name, RUN))
        self.record = OUT / ('msj_%s_run%d.json' % (name, RUN))
        self.console = OUT / ('msj_drive_run%d_%s_console.txt' % (RUN, name))
        self.extra, self.proc, self.fh, self.t_launch, self.code, self.outcome = [], None, None, None, None, None

    def launch(self):
        self.fh = open(self.console, 'xb')
        cmd = [PY, str(HERE / 'msj_run.py')] + self.args + ['--run', str(RUN)] + self.extra
        self.proc = subprocess.Popen(cmd, cwd=str(HERE), env=ENV, stdout=self.fh, stderr=subprocess.STDOUT,
                                     stdin=subprocess.DEVNULL)
        self.t_launch = time.time()
        try:
            q = subprocess.run([PY, str(HERE / 'qos_set.py'), str(self.proc.pid)], cwd=str(HERE), env=ENV,
                               capture_output=True, text=True, timeout=60)
            hint = (q.stdout + q.stderr).strip().replace('\n', ' ')
        except Exception as ex:
            hint = 'qos_set failed: %s' % ex
        log('launched %s%s (pid %d): %s' % (' '.join(self.args), (' ' + ' '.join(self.extra)) if self.extra else '',
                                            self.proc.pid, hint))
        event(kind='launch', job=self.name, args=self.args + self.extra, pid=self.proc.pid, hint=hint)

    def done(self):
        if self.proc is None or self.code is not None:
            return True
        c = self.proc.poll()
        if c is None:
            return False
        self.code = c
        self.fh.close()
        if c == 0 and self.record.exists():
            self.outcome = 'finished'
        elif not self.log.exists():
            self.outcome = 'refused'
        else:
            self.outcome = 'failed'
        secs = round(time.time() - self.t_launch, 1)
        detail = ''
        if self.outcome == 'finished':
            try:
                rec = json.loads(self.record.read_text(encoding='ascii'))
                cf = len(rec.get('code_failures') or []) + sum(1 for cp in rec.get('points') or []
                                                               if isinstance(cp, dict) and cp.get('exception'))
                detail = ' ; code failures recorded %d (never retried; rule 0.2.6)' % cf if cf else ''
            except Exception as ex:
                detail = ' ; record unreadable (%s)' % ex
        elif self.outcome == 'refused':
            detail = (' ; REFUSED before its log opened (the run number stays free): %s'
                      % self.console_tail().replace('\n', ' | '))
        else:
            detail = ' ; FAILED after start-up (its log is kept; not retried): %s' % self.log_tail()
        log('exit %s: code %d, %s in %.0f s%s' % (' '.join(self.args), c, self.outcome, secs, detail))
        event(kind='exit', job=self.name, code=c, outcome=self.outcome, seconds=secs)
        SUMMARY['jobs'].append(dict(job=self.name, args=self.args + self.extra, pid=self.proc.pid, code=c,
                                    outcome=self.outcome, seconds=secs))
        return True

    def console_tail(self, n=4):
        try:
            return '\n'.join(self.console.read_text(encoding='utf-8', errors='replace').strip().splitlines()[-n:])
        except Exception:
            return ''

    def log_tail(self):
        try:
            lines = self.log.read_text(encoding='ascii', errors='replace').strip().splitlines()
            hit = [ln for ln in lines if ln.startswith(('ABORT', 'Traceback')) or 'Error' in ln]
            return (hit[-1] if hit else (lines[-1] if lines else ''))[:300]
        except Exception:
            return ''


ATTEMPTED = set()


def run_queue(jobs):
    """Launch the jobs in order, at most --maxp at once; wait until every launched job has exited."""
    running, queue = [], list(jobs)
    while queue or running:
        running = [j for j in running if not j.done()]
        while queue and len(running) < ARGS.maxp:
            j = queue.pop(0)
            ATTEMPTED.add(j.name)
            j.launch()
            running.append(j)
        if running:
            time.sleep(ARGS.poll)
            running = [j for j in running if not j.done()]
    return jobs


def run_plan():
    """msj_run.py plan (plan1, plan2, ... of this run): its record's state, or stop."""
    i = 1
    while (OUT / ('msj_plan%d_run%d_output.txt' % (i, RUN))).exists():
        i += 1
    j = Job(['plan'], name='plan%d' % i)
    run_queue([j])
    if j.outcome != 'finished':
        finish(2, 'the plan job plan%d %s (code %s): the driver cannot continue' % (i, j.outcome, j.code))
    st = json.loads(j.record.read_text(encoding='ascii'))['state']
    SUMMARY['plans'].append(dict(name='plan%d' % i, path=st.get('path'), bstar=st.get('bstar'),
                                 stage1_complete=st.get('stage1_complete'), jobs=st.get('jobs')))
    log('plan%d: stage 1 complete %s ; path %s%s ; B* %s ; jobs listed %d'
        % (i, st.get('stage1_complete'), st.get('path'), (' [forced %s]' % st['forced']) if st.get('forced') else '',
           st.get('bstar'), len(st.get('jobs') or [])))
    return st


def jobs_from(st):
    """The plan's jobs that this driver run has not launched yet (a job is launched at most once), with --resume R
    the census checkpoint of run R taken over."""
    out = []
    for a in st.get('jobs') or []:
        j = Job(a)
        if j.name in ATTEMPTED:
            log('  %s listed again: not relaunched (a job is launched at most once by a driver run; rule 0.2.6)'
                % ' '.join(a))
            continue
        if ARGS.resume is not None:
            ck = OUT / ('msj_%s_run%d_checkpoint.jsonl' % (j.name, ARGS.resume))
            if a[0] == 'census' and ck.exists():
                j.extra = ['--resume', str(ARGS.resume)]
            dv = 'relaunched under run %d: %s%s' % (RUN, ' '.join(a), (' ' + ' '.join(j.extra)) if j.extra else '')
            SUMMARY['deviations'].append(dv)
            log('DEVIATION: ' + dv)
        out.append(j)
    return out


# ---- (dry only) the refusal path: two jobs refused before their logs open, never waited on ----------------------------
if ARGS.selftest_refusal:
    tests = [Job(['census', 'Z1', 'p4']), Job(['census', 'Z1', 'p1'])]
    log('self-test of the refusal path: %s (a malformed part; a census before stage 1, not due)'
        % ' ; '.join(' '.join(j.args) for j in tests))
    t_st = time.time()
    run_queue(tests)
    ok = all(j.outcome == 'refused' and j.code != 0 and not j.log.exists() and not j.record.exists() for j in tests)
    finish(0 if ok else 1, 'self-test of the refusal path %s: outcomes %s, exit codes %s, logs opened %s ; %.0f s'
           % ('PASSED' if ok else 'FAILED', [j.outcome for j in tests], [j.code for j in tests],
              [j.log.exists() for j in tests], time.time() - t_st))

# ---- stage 1, the plans and the queue, collect ---------------------------------------------------------------------
if ARGS.resume is None:
    log('stage 1: the twelve map curves (protocol sec. 6, step 2)')
    run_queue([Job(['curve', k]) for k in MJ.MAP_KEYS])
for _round in range(4):                              # stage 1 (resume only), stage 2 and the census, the final check
    st = run_plan()
    todo = jobs_from(st)
    if not todo:
        break
    log('the queue: %d jobs, at most %d at once: %s' % (len(todo), ARGS.maxp, ' ; '.join(' '.join(j.args)
                                                                                     for j in todo)))
    run_queue(todo)
else:
    st = run_plan()                                  # the last action before collect is always a plan
left = st.get('jobs') or []
cj = Job(['collect'])
run_queue([cj])
if cj.outcome != 'finished':
    finish(2, 'collect %s (code %s)' % (cj.outcome, cj.code))
crec = json.loads(cj.record.read_text(encoding='ascii'))
SUMMARY['collect'] = dict(label_shown=crec.get('label_shown'), reason=crec.get('reason'), via=crec.get('via'),
                          incomplete=crec.get('incomplete'), deviations=crec.get('deviations'))
log('collect: %s -- %s%s' % (crec.get('label_shown'), crec.get('reason'),
                             (' [%s]' % crec['via']) if crec.get('via') else ''))
bad = [j for j in SUMMARY['jobs'] if j['outcome'] != 'finished']
if bad or left or crec.get('incomplete'):
    finish(1, 'INCOMPLETE: jobs refused or failed %s ; the last plan lists %s ; collect incomplete %s'
           % ([(j['job'], j['outcome']) for j in bad], left, crec.get('incomplete')))
finish(0, 'every job finished; the last plan lists no job; verdict: %s' % crec.get('label_shown'))
