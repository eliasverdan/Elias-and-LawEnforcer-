"""Referee r1: protocol compliance of the full-density exchange test (S1, S23, TV). Pure file checks, no numerics.

- The frozen prefixes' sha256 (my own computation) against the pinned constants in the code, the witnesses and the
  freeze hash files; byte counts; ASCII and the 120-character convention inside each prefix.
- Every code file hashed at a freeze, now and in its dev/*_at_freeze copy.
- Timestamps: pre-freeze tests before each freeze, runs after it, the run order of tv_run_all.sh.
- The post-run notes present after each marker.
- Files modified anywhere in the repository's notes/record after the test began (20 Oct 23:30), outside this folder.
- The size of the saved node states (TV N3: 421 MB).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import re
import hashlib
import pathlib
import datetime as dt

W = pathlib.Path(__file__).resolve().parents[1]           # working/
F = W.parent                                              # the test folder
REPO = F.parents[2]                                       # v94
SCR = pathlib.Path(str(_REPO / "scratch"))
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'
out = []


def say(s=''):
    print(s, flush=True)


def sha_file(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def prefix(p):
    b = pathlib.Path(p).read_bytes()
    j = b.index(MARKER) + len(MARKER)
    return b[:j], b[j:]


def mtime(p):
    return dt.datetime.fromtimestamp(os.path.getmtime(p))


def pinned(pyfile, name):
    m = re.search(name + r"\s*=\s*'([0-9a-f]{64})'", pathlib.Path(pyfile).read_text(encoding='utf-8'))
    return m.group(1) if m else None


def parse_hashfile(p):
    d = {}
    first = None
    for line in pathlib.Path(p).read_text(encoding='utf-8').splitlines():
        if first is None:
            first = line
            m = re.search(r'prefix sha256 ([0-9a-f]{64}) \(bytes 0\.\.(\d+)\), frozen (.*)$', line)
            d['_prefix'] = (m.group(1), int(m.group(2)), m.group(3)) if m else None
            continue
        m = re.match(r'(.+?): sha256 ([0-9a-f]{64})$', line.strip())
        if m:
            d[m.group(1)] = m.group(2)
    return d


fails = []
say('=== 1. Frozen prefixes ===')
spec = [('S1', W/'S1_FROZEN.txt', W/'fd_common.py', 'S1_SHA'),
        ('S23', W/'S23_FROZEN.txt', W/'fd23_common.py', 'S23_SHA'),
        ('TV', W/'TV_FROZEN.txt', W/'tv_check.py', 'TV_SHA')]
freeze_time = {}
for tag, txt, py, nm in spec:
    pre, tail = prefix(txt)
    h = hashlib.sha256(pre).hexdigest()
    pin = pinned(py, nm)
    hf = parse_hashfile(W/'dev'/f'freeze_file_hashes_{tag}.txt')
    wit = parse_hashfile(SCR/f'vacuum_gw_fulldensity_{tag}_FREEZE_WITNESS.txt')
    same_files = (W/'dev'/f'freeze_file_hashes_{tag}.txt').read_bytes() == \
        (SCR/f'vacuum_gw_fulldensity_{tag}_FREEZE_WITNESS.txt').read_bytes()
    ok = (h == pin == hf['_prefix'][0] == wit['_prefix'][0])
    nbytes_ok = (len(pre) == hf['_prefix'][1])      # "bytes 0..N" is the half-open range [0, N) (run 1 assumed [0, N])
    freeze_time[tag] = dt.datetime.strptime(hf['_prefix'][2], '%Y-%m-%d %H:%M:%S')
    nonascii = sum(1 for c in pre if c > 127)
    long_lines = [i + 1 for i, ln in enumerate(pre.decode('ascii', 'replace').split('\n')) if len(ln.rstrip('\r')) > 120]
    crlf = pre.count(b'\r\n')
    say(f'{tag}: my prefix sha {h}')
    say(f'    pinned in {py.name}: {pin}; freeze file: {hf["_prefix"][0]}; witness: {wit["_prefix"][0]}')
    say(f'    all equal: {ok}; prefix bytes {len(pre)} (freeze file says 0..{hf["_prefix"][1]}: {nbytes_ok}); '
        f'witness file identical to dev freeze file: {same_files}; frozen at {freeze_time[tag]}; '
        f'witness mtime {mtime(SCR/f"vacuum_gw_fulldensity_{tag}_FREEZE_WITNESS.txt")}')
    say(f'    non-ASCII bytes in prefix: {nonascii}; lines > 120 chars: {long_lines}; CRLF pairs: {crlf}')
    notes = re.findall(rb'\n  (N\d+) \(', tail)
    say(f'    post-run notes after the marker: {[n.decode() for n in notes]}; tail bytes {len(tail)}')
    if not (ok and nbytes_ok):
        fails.append(f'{tag} prefix')

say()
say('=== 2. Code hashed at each freeze: now and the dev/*_at_freeze copy ===')
copies = {'fd_common.py': 'dev/fd_common_at_freeze.py', 'fd_step1.py': 'dev/fd_step1_at_freeze.py',
          'fd23_common.py': 'dev/fd23_common_at_freeze.py', 'fd23_run.py': 'dev/fd23_run_at_freeze.py',
          'fd23_task.py': 'dev/fd23_task_at_freeze.py', 'tv_check.py': 'dev/tv_check_at_freeze.py',
          'tv_run_all.sh': 'dev/tv_run_all_at_freeze.sh'}
for tag in ('S1', 'S23', 'TV'):
    hf = parse_hashfile(W/'dev'/f'freeze_file_hashes_{tag}.txt')
    for name, hsh in hf.items():
        if name.startswith('_') or name.endswith('FROZEN.txt'):
            continue
        now = sha_file(W/name)
        cp = copies.get(name)
        cph = sha_file(W/cp) if cp else None
        st = 'OK' if now == hsh and (cph is None or cph == hsh) else 'MISMATCH'
        if st != 'OK':
            fails.append(f'{tag} {name}')
        say(f'{tag:4s} {name:22s} frozen {hsh[:16]} now {now[:16]} copy {(cph or "-")[:16]} mtime {mtime(W/name)} {st}')

say()
say('=== 3. Code files present in working/ but not hashed at any freeze ===')
hashed = set()
for tag in ('S1', 'S23', 'TV'):
    hashed |= {k for k in parse_hashfile(W/'dev'/f'freeze_file_hashes_{tag}.txt') if not k.startswith('_')}
for p in sorted(list(W.glob('*.py')) + list(W.glob('*.sh')) + list((W/'dev').glob('*.py'))):
    rel = p.relative_to(W).as_posix()
    if rel not in hashed and not rel.endswith('_at_freeze.py') and 'referee_checks' not in rel:
        say(f'  not hashed: {rel:28s} mtime {mtime(p)}')

say()
say('=== 4. Timestamps: pre-freeze tests, runs and their order ===')
rows = []
for p in sorted(list(W.glob('*_output.txt')) + list(W.glob('*.json')) + list((W/'dev').glob('*_output.txt'))
                + list((W/'dev').glob('*.json'))):
    rows.append((mtime(p), p.relative_to(W).as_posix()))
for t, n in sorted(rows):
    tag = ''
    for k, ft in freeze_time.items():
        if abs((t - ft).total_seconds()) < 1:
            tag += f' (= {k} freeze)'
    say(f'  {t}  {n}{tag}')
for k, ft in freeze_time.items():
    say(f'  {k} frozen at {ft}')
pre_tests = {'S1': ['dev/fd_unit_run1_output.txt'],
             'S23': ['dev/fd23_smoke_rk4_run1_output.txt', 'dev/fd23_smoke_a_run1_output.txt',
                     'dev/fd23_smoke_t_run1_output.txt', 'dev/fd23_smoke_tgw_run1_output.txt'],
             'TV': ['dev/tv_smoke_plane_run1_output.txt', 'dev/tv_smoke_plane_run2_output.txt',
                    'dev/tv_smoke_AB_run1_output.txt', 'dev/tv_smoke_C_run1_FAILED_negative_du_not_handled_output.txt',
                    'dev/tv_smoke_C_run2_output.txt']}
runs = {'S1': ['fd_step1_run1_output.txt', 'fd_step1_run1.json'],
        'S23': ['fd23_run1_STOPPED_by_redirect.json', 'fd23_run1_STOPPED_by_redirect_output.txt'],
        'TV': ['tv_K_run1_output.txt', 'tv_A_run1_output.txt', 'tv_B_run1_output.txt', 'tv_C_FD_1.07_run1_output.txt',
               'tv_C_Honly_1.07_run1_output.txt', 'tv_C_FD_1.10_run1_output.txt', 'tv_C_Honly_1.10_run1_output.txt',
               'tv_C_FD_1.00_run1_output.txt', 'tv_C_Honly_1.00_run1_output.txt']}
for k in pre_tests:
    b = all(mtime(W/p) < freeze_time[k] for p in pre_tests[k])
    a = all(mtime(W/p) > freeze_time[k] for p in runs[k])
    say(f'  {k}: every pre-freeze test output before the freeze: {b}; every run file after it: {a}')
    if not (a and b):
        fails.append(f'{k} timestamps')
order = [mtime(W/p) for p in runs['TV']]
say(f'  TV run order as frozen (K, A, B, C FD1.07, H1.07, FD1.10, H1.10, FD1.00, H1.00): '
    f'{all(order[i] < order[i + 1] for i in range(len(order) - 1))}')
say(f'  S23 stopped run: json {mtime(W/runs["S23"][0])}, log {mtime(W/runs["S23"][1])}; last log line: '
    f'{(W/runs["S23"][1]).read_text(encoding="utf-8").strip().splitlines()[-1]!r}')

say()
say('=== 5. Files under the repository modified after 2026-10-20 23:30 outside this folder ===')
t0 = dt.datetime(2026, 10, 20, 23, 30)
n_out = 0
for root, dirs, files in os.walk(REPO):
    if '.git' in root.split(os.sep):
        continue
    for f in files:
        p = pathlib.Path(root)/f
        try:
            if mtime(p) > t0 and F not in p.parents and p != F:
                if '__pycache__' in p.parts:
                    continue
                n_out += 1
                say(f'  {mtime(p)}  {p.relative_to(REPO)}')
        except OSError:
            pass
say(f'  count: {n_out}')

say()
say('=== 6. Saved node states (TV N2/N3) ===')
tot = 0
for d in sorted((SCR/'fd_tensors'/'tv_nodes').iterdir()):
    fs_ = sorted(d.glob('*.npz'))
    s = sum(f.stat().st_size for f in fs_)
    say(f'  {d.name:24s} {len(fs_):3d} files {s/1e6:8.1f} MB (nodes {len([f for f in fs_ if f.name.startswith("node")])})')
    if not d.name.startswith('smoke'):
        tot += s
say(f'  total of the six run flows: {tot} bytes = {tot/1e6:.1f} MB = {tot/2**20:.1f} MiB')
allb = sum(f.stat().st_size for f in (SCR/'fd_tensors'/'tv_nodes').rglob('*') if f.is_file())
say(f'  everything under tv_nodes/ (smoke folder included): {allb} bytes = {allb/1e6:.1f} MB = {allb/2**20:.1f} MiB')

say()
say('=== 7. What tv_check.py takes from steps 2-3 ===')
src = (W/'tv_check.py').read_text(encoding='utf-8')
used = sorted(set(re.findall(r'F23\.([A-Za-z_0-9]+)', src)))
say(f'  F23 names used: {used}')
for bad in ('fd23_run', 'fd23_task', 'STOPPED', 'fd_state_t1', 'fd_state_tD5'):
    say(f'  mentions {bad!r}: {bad in src}')
say(f'  files tv_check.py reads: {sorted(set(re.findall(r"[A-Za-z_0-9]+[.]json", src)))}')

say()
say('=== RESULT ===')
say('all hash and timestamp checks pass' if not fails else f'FAILURES: {fails}')
