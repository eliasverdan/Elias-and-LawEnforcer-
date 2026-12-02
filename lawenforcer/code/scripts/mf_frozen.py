"""mf_frozen.py -- freeze gate, logging and output for Test MF4 (protocol sec. 0.3, 8)."""
import json
import time
import hashlib
import pathlib
import ty_common as T

SR = pathlib.Path(__file__).resolve().parent.parent
PROTO = SR / 'RESULTS_2026-11-30_testMF4_modular_weight4.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'TO_BE_FROZEN'
N_WORKERS = 11
SCRIPTS = ('mf_common.py', 'mf_frozen.py', 'mf_controls.py', 'mf_run.py', 'ty_common.py')
INPUTS = ('studies/strip_predictions_sp_2026-11-28/working/out/rec_Hb.json',)   # sha256 recorded (referee S5)


def prefix_sha():
    if not PROTO.exists():
        return None
    b = PROTO.read_bytes()
    if b.count(MARKER) != 1:
        return None
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def startup(name, run, script_file, dry=False):
    h = prefix_sha()
    if not dry and (EXPECTED_SHA == 'TO_BE_FROZEN' or h != EXPECTED_SHA):
        raise SystemExit('ABORT: protocol prefix %s != EXPECTED_SHA %s (real runs need the frozen protocol)'
                         % (h, EXPECTED_SHA))
    out = (SR / "studies/test_mf4_2026-11-30/dry") if dry else (SR / 'results')
    out.mkdir(parents=True, exist_ok=True)
    log = out / ('%s_run%d_output.txt' % (name, run))
    if log.exists():
        raise SystemExit('ABORT: %s exists; use a new --run' % log)
    fh = open(log, 'w', encoding='utf-8', newline='\n', buffering=1)
    here = pathlib.Path(__file__).resolve().parent
    shas = {f: T.sha_file(here / f) for f in SCRIPTS}
    for f in INPUTS:
        shas[f] = T.sha_file(SR / f)
    rt = T.runtime_check()
    if not dry and not rt['pass']:
        raise SystemExit('ABORT: runtime pins fail (python/numpy/scipy/BLAS threads)')

    def say(s):
        print(s, flush=True)
        fh.write(s + '\n')
    say('Test MF4 -- %s -- run %d -- %s%s' % (name, run, time.strftime('%Y-%m-%d %H:%M:%S'),
                                               ' -- DRY RUN (synthetic only)' if dry else ''))
    say('frozen_prefix_sha256 %s ; EXPECTED_SHA %s ; check %s' % (h, EXPECTED_SHA,
                                                                  'PASS' if h == EXPECTED_SHA else 'NOT FROZEN'))
    for f, v in shas.items():
        say('sha256 %s = %s' % (f, v))
    say('runtime: python %s numpy %s scipy %s threads %s -> %s' % (rt['python']['version'],
        rt['numpy']['version'], rt['scipy']['version'], rt['env']['value'], 'PASS' if rt['pass'] else 'FAIL'))
    return dict(name=name, run=run, out=out, say=say, fh=fh, prefix=h, shas=shas, t0=time.time(), dry=dry)


def save(ctx, obj):
    obj = dict(obj, prefix=ctx['prefix'], source_sha256=ctx['shas'], elapsed_s=time.time() - ctx['t0'], dry=ctx['dry'])
    p = ctx['out'] / ('%s_run%d.json' % (ctx['name'], ctx['run']))
    p.write_text(json.dumps(T._jsonable(obj), indent=1), encoding='utf-8', newline='\n')
    ctx['say']('written: %s' % p)
    ctx['fh'].close()
