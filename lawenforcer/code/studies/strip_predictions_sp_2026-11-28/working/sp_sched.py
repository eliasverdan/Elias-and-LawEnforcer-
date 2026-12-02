"""Test SP job runner (PROTOCOL_SP s.5). Jobs (jobs.json, written by `gen`) are single driver runs with dependencies; up
to 4 workers share the list through exclusive lock files out/jobs/<id>.lock; a finished job writes out/jobs/<id>.done
(rc, seconds). A failed job (rc != 0) is retried once; its dependents are then skipped. Non-control jobs wait for the
freeze (FREEZE_SP.txt matching PROTOCOL_SP.txt). Each child process is opted out of Windows' power throttling (as Test
WR's no_throttle.py, our own processes only). Resumable: done jobs are skipped; after an interruption run `clearlocks`.

Usage: py -3.11 -B sp_sched.py gen | worker [K] | status | clearlocks"""
import os, sys, json, time, pathlib, subprocess, ctypes
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sp_common as SC     # noqa: E402
JF = HERE / 'jobs.json'
JD = SC.JOBS; JD.mkdir(parents=True, exist_ok=True)
SC.LOGS.mkdir(exist_ok=True)
PY = sys.executable
# memory: Check RI's fast plane holds about 6.5-7 GB per process (measured); at most MAX_HEAVY at once (overridable
# live through max_heavy.txt; DEVIATIONS_SP D1)
HEAVY = ('tl_ri_run.py', 'tl_ri_dir.py', 'tl_ld_ri.py')
MAX_HEAVY = 2


def is_heavy(j):
    """Check RI's RG-improved potential (its fast plane caches couplings at every scanned scale; 6-7 GB) is run by
    tl_ri_run / tl_ri_dir / tl_ld_ri. tl_ld_dir's kappa evaluates the fast plane at four scales only (light; DEVIATIONS
    D3 corrected). The set can be overridden live by heavy.txt (one script name per line)."""
    try:
        hv = tuple(x.strip() for x in (HERE / 'heavy.txt').read_text().splitlines() if x.strip())
    except Exception:
        hv = HEAVY
    return j['args'][0] in hv

ORDER = ['f0300_s1000', 'f0200_s1400', 'f0270_s0900', 'f0330_s1250', 'f0200_s1000', 'f0250_s1250', 'f0250_s1000',
         'f0330_s1000', 'f0230_s0850', 'f0400_s1000', 'f0575_s0575']


def J(id_, point, cwd, args, deps=(), tier=1, control=False, env=None):
    return dict(id=id_, point=point, cwd=cwd, args=list(args), deps=list(deps), tier=tier, control=control,
                env=dict(env or {}))


def gen():
    jobs = []
    # ---- control at H_b (PROTOCOL_SP s.4): the WR path reproduces the riders' stored numbers
    P = 'Hb'; e = dict(TL_POINT=P, INF_POINT=P); c = dict(tier=0, control=True, env=e)
    jobs += [J(f'{P}.rec', P, '.', ['sp_record.py', P], **c),
             J(f'{P}.nu', P, '.', ['sp_nu.py', P], deps=[f'{P}.rec'], **c),
             J(f'{P}.bv1', P, 'twoloop', ['tl_bv_run.py', '1'], **c),
             J(f'{P}.ri1', P, 'twoloop', ['tl_ri_run.py', '1'], **c),
             J(f'{P}.lddir_bv1', P, 'twoloop', ['tl_ld_dir.py', 'bv1'], deps=[f'{P}.bv1'], **c),
             J(f'{P}.ldbv1', P, 'twoloop', ['tl_ld_bv.py', '1'], deps=[f'{P}.lddir_bv1'], **c),
             J(f'{P}.ridir1', P, 'twoloop', ['tl_ri_dir.py', '1'], deps=[f'{P}.ri1'], **c),
             J(f'{P}.xi1', P, 'inflation', ['inf_xi.py', '1'], deps=[f'{P}.lddir_bv1'], **c)]
    t1, t2 = [], []
    for P in ORDER:
        e = dict(TL_POINT=P, INF_POINT=P)
        a = dict(tier=1, env=e); b = dict(tier=2, env=e)
        t1 += [J(f'{P}.rec', P, '.', ['sp_record.py', P], **a),
               J(f'{P}.nu', P, '.', ['sp_nu.py', P], deps=[f'{P}.rec'], **a),
               J(f'{P}.bv1', P, 'twoloop', ['tl_bv_run.py', '1'], **a),
               J(f'{P}.ri1', P, 'twoloop', ['tl_ri_run.py', '1'], **a),
               J(f'{P}.btreat', P, 'twoloop', ['tl_bv_btreat.py', '2', '0.5'], deps=[f'{P}.bv1'], **a),
               J(f'{P}.ri2', P, 'twoloop', ['tl_ri_run.py', '2'], **a),
               J(f'{P}.ri0.5', P, 'twoloop', ['tl_ri_run.py', '0.5'], **a),
               J(f'{P}.lddir_bv', P, 'twoloop', ['tl_ld_dir.py', 'bv1', 'bv2', 'bv0.5'], deps=[f'{P}.bv1', f'{P}.btreat'], **a),
               J(f'{P}.ldbv1', P, 'twoloop', ['tl_ld_bv.py', '1'], deps=[f'{P}.lddir_bv'], **a),
               J(f'{P}.ldbt', P, 'twoloop', ['tl_ld_btreat.py', '2', '0.5'], deps=[f'{P}.lddir_bv'], **a),
               J(f'{P}.xi1', P, 'inflation', ['inf_xi.py', '1'], deps=[f'{P}.lddir_bv'], **a),
               J(f'{P}.xi052', P, 'inflation', ['inf_xi.py', '0.5,2', 'noC1'], deps=[f'{P}.lddir_bv'], **a),
               J(f'{P}.infE', P, '.', ['sp_inf.py', P, 'E'],
                 deps=[f'{P}.ri0.5', f'{P}.ri1', f'{P}.ri2', f'{P}.xi1', f'{P}.xi052', f'{P}.ldbv1', f'{P}.ldbt'], **a)]
        for k in ('1', '2', '0.5'):
            t2 += [J(f'{P}.ridir{k}', P, 'twoloop', ['tl_ri_dir.py', k], deps=[f'{P}.ri{k}'], **b),
                   J(f'{P}.lddir_ri{k}', P, 'twoloop', ['tl_ld_dir.py', f'ri{k}'], deps=[f'{P}.ri{k}'], **b),
                   J(f'{P}.ldri{k}', P, 'twoloop', ['tl_ld_ri.py', k], deps=[f'{P}.lddir_ri{k}'], **b)]
        t2 += [J(f'{P}.infF', P, '.', ['sp_inf.py', P, 'F'],
                 deps=[f'{P}.infE'] + [f'{P}.ldri{k}' for k in ('1', '2', '0.5')], **b)]
    jobs += t1 + t2
    JF.write_text(json.dumps(jobs, indent=1), encoding='utf-8')
    print(f'{len(jobs)} jobs written to {JF.name}')


def state(j):
    d = JD / f'{j["id"]}.done'
    if d.exists():
        return json.loads(d.read_text(encoding='utf-8'))
    return None


def no_throttle(pid):
    try:
        class PPTS(ctypes.Structure):
            _fields_ = [('Version', ctypes.c_ulong), ('ControlMask', ctypes.c_ulong), ('StateMask', ctypes.c_ulong)]
        k32 = ctypes.WinDLL('kernel32', use_last_error=True)
        k32.OpenProcess.restype = ctypes.c_void_p
        h = k32.OpenProcess(0x0200, False, pid)
        if not h:
            return False
        st = PPTS(1, 1, 0)
        ok = k32.SetProcessInformation(ctypes.c_void_p(h), 4, ctypes.byref(st), ctypes.sizeof(st))
        k32.CloseHandle(ctypes.c_void_p(h))
        return bool(ok)
    except Exception:
        return False


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


def worker(k=0):
    no_throttle(os.getpid())
    log(f'worker {k} pid {os.getpid()} start')
    while True:
        jobs = json.loads(JF.read_text(encoding='utf-8'))
        frozen = SC.prefix() not in (None, 'MISMATCH')
        st = {j['id']: state(j) for j in jobs}
        pick = None; waiting = False
        for j in sorted(jobs, key=lambda q: q['tier']):
            if st[j['id']] is not None:
                continue
            ds = [st.get(d) for d in j['deps']]
            if any(s is not None and (s.get('rc') != 0) for s in ds):
                (JD / f'{j["id"]}.done').write_text(json.dumps(dict(rc=-9, skipped=True, reason='a dependency failed')),
                                                    encoding='utf-8')
                continue
            if any(s is None for s in ds) or (not j['control'] and not frozen):
                waiting = True
                continue
            if is_heavy(j):
                running = [q for q in jobs if is_heavy(q) and (JD / f'{q["id"]}.lock').exists()
                           and st[q['id']] is None]
                try:
                    mh = int((HERE / 'max_heavy.txt').read_text().strip())
                except Exception:
                    mh = MAX_HEAVY
                if len(running) >= mh:
                    waiting = True
                    continue
            lk = JD / f'{j["id"]}.lock'
            try:
                fd = os.open(str(lk), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(fd, f'{os.getpid()} {time.time()}\n'.encode()); os.close(fd)
            except FileExistsError:
                waiting = True
                continue
            pick = j
            break
        if pick is None:
            if not waiting:
                log(f'worker {k}: nothing left'); return
            time.sleep(20)
            continue
        j = pick
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', **j['env'])
        rc = None
        for attempt in (1, 2):
            lf = SC.LOGS / f'{j["id"]}{"" if attempt == 1 else "_retry"}.txt'
            t0 = time.time()
            log(f'worker {k}: start {j["id"]} (attempt {attempt}) {j["args"]}')
            with open(lf, 'w', encoding='utf-8') as f:
                p = subprocess.Popen([PY, '-u', '-B'] + j['args'], cwd=str(HERE / j['cwd']), env=env, stdout=f,
                                     stderr=subprocess.STDOUT)
                no_throttle(p.pid)
                rc = p.wait()
            sec = round(time.time() - t0, 1)
            log(f'worker {k}: end {j["id"]} rc {rc} ({sec} s)')
            if rc == 0:
                break
        (JD / f'{j["id"]}.done').write_text(json.dumps(dict(rc=rc, sec=sec, attempts=attempt, utc=time.strftime(
            '%Y-%m-%dT%H:%M:%SZ', time.gmtime()), worker=k)), encoding='utf-8')
        try:
            (JD / f'{j["id"]}.lock').unlink()
        except FileNotFoundError:
            pass


def status():
    jobs = json.loads(JF.read_text(encoding='utf-8'))
    n = dict(done=0, failed=0, running=0, pending=0); tot = 0.0
    for j in jobs:
        s = state(j)
        if s is not None:
            if s.get('rc') == 0:
                n['done'] += 1; tot += s.get('sec') or 0
            else:
                n['failed'] += 1; print('FAILED/SKIPPED', j['id'], s)
        elif (JD / f'{j["id"]}.lock').exists():
            n['running'] += 1; print('running', j['id'])
        else:
            n['pending'] += 1
    print(n, f'worker-hours done {tot / 3600:.2f}')


def clearlocks():
    for lk in JD.glob('*.lock'):
        if not (JD / (lk.stem + '.done')).exists():
            print('removing', lk.name); lk.unlink()


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'gen':
        gen()
    elif cmd == 'worker':
        worker(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    elif cmd == 'status':
        status()
    elif cmd == 'clearlocks':
        clearlocks()
