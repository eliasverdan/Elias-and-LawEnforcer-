# Referee of Test M-J run 2 (Q12, Q1): hashes and record integrity. Standard library only; reads, writes nothing.
import hashlib, json, os, re, glob

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
RES = os.path.join(SR, 'results')
SCR = os.path.join(SR, 'scripts')
PROTO = os.path.join(SR, 'RESULTS_2026-10-01_testMJ_joint_option1.md')
FREEZE = os.path.join(SR, "studies/test_mj_2026-10-01/freeze_record.txt")
MARK = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = '77c5efda31ad44d8ccc2ba67e56b2f7366536bcdc575444315abbf75473b7d00'
CURVES = ['Z1', 'Z2', 'Z3', 'Z4', 'Z5', 'Z6', 'F1', 'F2', 'F3', 'F4', 'F5', 'F6',
          'G0', 'V050', 'VM3', 'Vmix', 'VMPP-light', 'L1', 'L2', 'L3']
bad = []


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def chk(name, cond, detail=''):
    print('  [%s] %s %s' % ('ok' if cond else 'MISMATCH', name, detail))
    if not cond:
        bad.append(name)


b = open(PROTO, 'rb').read()
i = b.find(MARK)
n_pre = i + len(MARK)
print('protocol: bytes %d ; marker occurrences %d ; prefix bytes %d' % (len(b), b.count(MARK), n_pre))
chk('prefix sha256', hashlib.sha256(b[:n_pre]).hexdigest() == EXPECTED, hashlib.sha256(b[:n_pre]).hexdigest())
fr = open(FREEZE, encoding='utf-8').read()
m = re.search(r'prefix bytes (\d+)', fr)
chk('prefix bytes equal the freeze record', int(m.group(1)) == n_pre, '%s vs %d' % (m.group(1), n_pre))
chk('freeze record prefix sha', ('prefix sha256 ' + EXPECTED) in fr)
frozen = dict((mm.group(2), mm.group(1)) for mm in re.finditer(r'([0-9a-f]{64}) \*scripts/(\S+)', fr))
print('scripts against the freeze record:')
now = {}
for f, h in sorted(frozen.items()):
    now[f] = sha(os.path.join(SCR, f))
    chk(f, now[f] == h, now[f][:16])
# the protocol's own pins (rule 0.2.3)
txt = b[:n_pre].decode('utf-8')
print('pinned modules named in the protocol (rule 0.2.3):')
for mm in re.finditer(r'`(\w+\.py)` ([0-9a-f]{64})', txt):
    p = os.path.join(SCR, mm.group(1))
    chk(mm.group(1), os.path.exists(p) and sha(p) == mm.group(2))
print('input records named in the protocol (sec. 0.4):')
for mm in re.finditer(r'\| `(results/[^`]+)` \| ([0-9a-f]{64}) \|', txt):
    p = os.path.join(SR, mm.group(1))
    chk(mm.group(1), os.path.exists(p) and sha(p) == mm.group(2))

print('records of run 2:')
ctrl = json.load(open(os.path.join(RES, 'msj_controls_run2.json')))
print('  controls keys:', sorted(ctrl.keys())[:40])
for k in ('all_ok', 'run', 'dry_run', 'frozen_prefix_sha256'):
    print('   controls %s = %r' % (k, ctrl.get(k)))
print('   controls source_sha256 = %r' % ctrl.get('source_sha256'))
for name in CURVES:
    p = os.path.join(RES, 'msj_curve_%s_run2.json' % name)
    d = json.load(open(p))
    ok = (d['frozen_prefix_sha256'] == EXPECTED and d['expected_sha'] == EXPECTED and d['run'] == 2
          and d['dry_run'] is False and not any(d['dev_switches'].values()) and d['code_failures'] == []
          and all(v['ok'] for v in d['pins'].values()) and all(v['ok'] for v in d['inputs'].values())
          and d['source_sha256']['msj_run.py'] == frozen['msj_run.py']
          and d['source_sha256']['msj_common.py'] == frozen['msj_common.py']
          and d['counts']['exception'] == 0)
    same_latest = sha(p) == sha(os.path.join(RES, 'msj_curve_%s.json' % name))
    exc = [k for k, r in d['points'].items() if r.get('status') == 'exception' or (r.get('wrapper') or {}).get(
        'code_failed_solves')]
    if (d['anchor'].get('wrapper') or {}).get('code_failed_solves') or d['anchor'].get('status') == 'exception':
        exc.append('anchor')
    cfs = sum((r.get('wrapper') or {}).get('code_failed_solves') or 0 for r in list(d['points'].values()) + [d['anchor']])
    cer = sum((r.get('wrapper') or {}).get('code_errors_recovered') or 0 for r in list(d['points'].values()) + [d['anchor']])
    chk('curve %-10s prefix/run/mode/pins/inputs/sources/no exception' % name, ok,
        '; latest copy identical %s ; bstar %s ; points %d ; written %s ; code_failed_solves %d ; '
        'code_errors_recovered %d ; points flagged %s' % (same_latest, d['curve'].get('bstar'), len(d['points']),
                                                         d.get('written'), cfs, cer, exc))
for nm in ('collect', 'plan1', 'plan2', 'controls'):
    p2 = os.path.join(RES, 'msj_%s_run2.json' % nm)
    p1 = os.path.join(RES, 'msj_%s.json' % nm)
    chk('latest copy of %s identical to its run-2 record' % nm, sha(p1) == sha(p2))
col = json.load(open(os.path.join(RES, 'msj_collect_run2.json')))
print('  collect keys:', sorted(col.keys()))
for k in ('label', 'verdict', 'deviations', 'incomplete', 'controls_ok', 'controls_run', 'run', 'dry_run'):
    if k in col:
        print('   collect %s = %r' % (k, col[k] if not isinstance(col[k], (dict, list)) or len(str(col[k])) < 300
                                       else str(col[k])[:300]))
drv = json.load(open(os.path.join(RES, 'msj_drive_run2.json')))
print('  drive keys:', sorted(drv.keys()))
for k, v in drv.items():
    s = json.dumps(v)
    print('   drive %s = %s' % (k, s if len(s) < 400 else s[:400] + ' ...'))
print('run-1 files present:', len(glob.glob(os.path.join(RES, 'msj_*run1*'))))
print('census files present:', glob.glob(os.path.join(RES, 'msj_census*')))
print('MISMATCHES:', bad or 'none')
