# Referee of Check M-J-FW: the freeze record against the files (standard library; reads only).
# usage: python -I hashes_check.py -> hashes_check_output.txt
import hashlib
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.dirname(HERE)
SR = os.path.normpath(os.path.join(FW, '..', '..'))
lines = []


def say(s=''):
    lines.append(s)
    print(s)


def sha(b):
    return hashlib.sha256(b).hexdigest()


rec = open(os.path.join(FW, 'freeze_record.txt'), encoding='ascii').read()
want = {}
for ln in rec.splitlines():
    p = ln.split()
    if len(p) == 2 and len(p[1]) == 64:
        want[p[0]] = p[1]
    if len(p) == 2 and p[0] == 'sha256':
        want['PREFIX'] = p[1]
say('freeze record: %d file hashes and the prefix hash' % (len(want) - 1))
MARK = b'(Results follow below; nothing above this line was edited after the tracing started.)'
raw = open(os.path.join(FW, 'CHECK_MJ_FW.txt'), 'rb').read()
i = raw.find(MARK)
say('marker found at byte %d ; occurrences %d ; CR bytes in the file %d' % (i, raw.count(MARK), raw.count(b'\r')))
pre = raw[:i + len(MARK)]
say('prefix ending with the marker text: %d bytes ; sha256 %s ; equals the record: %s ; record says 10081 bytes: %s'
    % (len(pre), sha(pre), sha(pre) == want['PREFIX'], len(pre) == 10081))
for alt, b in (('with the newline after the marker', raw[:i + len(MARK) + 1]), ('before the marker', raw[:i])):
    say('  (prefix %s: %d bytes, sha256 %s, equals %s)' % (alt, len(b), sha(b)[:16], sha(b) == want['PREFIX']))
for f in ('fold_trace.py', 'collect.py', 't33n.py', 't33n_table.json', 'jobs_A.json', 'jobs_B.json'):
    p = os.path.join(FW, f)
    h = sha(open(p, 'rb').read())
    say('%-16s sha256 %s ; equals the record: %s ; mtime %s'
        % (f, h, h == want.get(f), time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(os.path.getmtime(p)))))
say('')
say('mtimes of the other files of the folder:')
for f in sorted(os.listdir(FW)):
    p = os.path.join(FW, f)
    if os.path.isfile(p):
        say('  %-34s %s  %8d bytes' % (f, time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(os.path.getmtime(p))),
                                       os.path.getsize(p)))
say('')
say('headers of the tracing records:')
for name in ('out_smoke.jsonl', 'out_A.jsonl', 'out_B.jsonl', 'out_C_deviation.jsonl'):
    d = json.loads(open(os.path.join(FW, name), encoding='ascii').readline())
    it = d['integrity']
    say('  %s: started %s ; driver %s (record %s) ; table %s (record %s) ; msj_common %s msj_run %s prefix %s pins %s '
        'inputs %s rebindings %s ; switches all off %s ; threads %s ; start_guess_diff %r'
        % (name, d.get('started'), it['this_script'][:12], it['this_script'] == want['fold_trace.py'],
           it['t33n_table'][:12], it['t33n_table'] == want['t33n_table.json'], it['msj_common.py'], it['msj_run.py'],
           it['prefix'], it['pins'], it['inputs'], it['rebindings_ok'], not any(bool(v) for v in it['switches'].values()),
           sorted(set(it['threads'].values())), d.get('start_guess_diff')))
# the frozen scripts of Test M-J named in the freeze record
for f, h8 in (('msj_common.py', 'f4c6676c'), ('msj_run.py', '997e398a')):
    h = sha(open(os.path.join(SR, 'scripts', f), 'rb').read())
    say('scripts/%s sha256 %s ; starts with %s: %s' % (f, h, h8, h.startswith(h8)))
# the job counts of R4
tot = solved = qs = 0
secs = {}
for name in ('out_A.jsonl', 'out_B.jsonl', 'out_C_deviation.jsonl'):
    t = s_ = q = 0
    sec = 0.0
    for line in open(os.path.join(FW, name), encoding='ascii'):
        d = json.loads(line)
        if d.get('job') != 'trace':
            continue
        t += len(d['samples'])
        s_ += sum(1 for x in d['samples'] if x.get('ok'))
        q += d.get('q_solves') or 0
        sec += d.get('seconds') or 0
    say('%s: samples %d, solved %d, Q solves %d, seconds in jobs %.0f' % (name, t, s_, q, sec))
    if 'deviation' not in name:
        tot += t
        solved += s_
        qs += q
say('lanes A + B: samples %d, solved %d, Q solves %d' % (tot, solved, qs))
with open(os.path.join(HERE, 'hashes_check_output.txt'), 'w', encoding='ascii', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
