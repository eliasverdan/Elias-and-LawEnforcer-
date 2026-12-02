"""verify_hashes.py -- agent "verifier", 28 Sep 2026 (pre-freeze check of protocol_v2.txt; not a frozen test).

Independent of edit_hashes.py: parses every (path, sha256) pair that protocol_v2.txt states in its text (rules 3-4 and
anywhere else), resolves the path against the repository root (SR/, NOTES/ and restatement_paper/ prefixes), recomputes
the sha256 of the file bytes, and reports MATCH / MISMATCH / MISSING. Also checks: the marker line occurs exactly once
and is the last line; line endings of protocol_v2.txt; .gitattributes "* -text"; the numpy/scipy/sympy versions that
rule 5 names (importing pt_engine FIRST, as rule 3 requires) and which numpy is picked up when numpy is imported before
pt_engine (the order used by edit_numbers.py). Read-only: nothing is written except stdout.
"""
import hashlib, pathlib, re, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
SR = REPO / 'code'
PROTO = HERE / 'protocol_v2.txt'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'

raw = PROTO.read_bytes()
txt = raw.decode('utf-8')
print('protocol_v2.txt: bytes = %d ; LF = %d ; CRLF = %d' % (len(raw), raw.count(b'\n'), raw.count(b'\r\n')))
print('marker occurrences = %d' % raw.count(MARKER))
lines = txt.split('\n')
nonempty = [l for l in lines if l.strip()]
print('last non-empty line is the marker, exactly: %s' % (nonempty[-1].encode('utf-8') == MARKER))
print('first line starts with "# Test DIP": %s' % lines[0].startswith('# Test DIP'))
i = raw.index(MARKER)
print('prefix sha256 (drafting) = %s' % hashlib.sha256(raw[:i + len(MARKER)]).hexdigest())

# ---------------------------------------------------------------- every (path, hash) pair stated in the text
PATHRE = re.compile(r'((?:SR|NOTES|restatement_paper)/[A-Za-z0-9_./-]+\.(?:py|json|txt|npy|md))')
HASHRE = re.compile(r'\b([0-9a-f]{64})\b')
flat = re.sub(r'\s+', ' ', txt)
pairs = []
for m in HASHRE.finditer(flat):
    before = flat[:m.start()]
    ps = PATHRE.findall(before)
    pairs.append((ps[-1] if ps else None, m.group(1)))


def resolve(p):
    if p.startswith('SR/'):
        return SR / p[3:]
    if p.startswith('NOTES/'):
        return HERE / p[6:]
    return REPO / p


print('\n%-78s %-8s %s' % ('path (as stated)', 'status', 'recomputed sha256'))
bad = 0
for p, h in pairs:
    if p is None:
        print('%-78s %-8s %s' % ('<no path found before hash ' + h[:12] + '>', 'UNPARSED', ''))
        bad += 1
        continue
    f = resolve(p)
    if not f.exists():
        print('%-78s %-8s' % (p, 'MISSING'))
        bad += 1
        continue
    hh = hashlib.sha256(f.read_bytes()).hexdigest()
    st = 'MATCH' if hh == h else 'MISMATCH'
    bad += st != 'MATCH'
    print('%-78s %-8s %s' % (p, st, hh))
print('pairs stated = %d ; not matching = %d' % (len(pairs), bad))

# ---------------------------------------------------------------- truncated hashes (xxxxxxxx...yyyy) anywhere in the prefix
trunc = re.findall(r'\b[0-9a-f]{6,12}\.\.\.[0-9a-f]{4,12}\b', txt)
print('truncated hash strings in the prefix: %s' % (trunc if trunc else 'none'))

# ---------------------------------------------------------------- files imported by the re-implemented / imported modules
for mod in ('fst_check2.py', 'fst_check.py'):
    src = (SR / 'scripts' / mod).read_text(encoding='utf-8')
    imps = sorted(set(re.findall(r'^\s*(?:from\s+(\S+)\s+import|import\s+([A-Za-z0-9_., ]+))', src, re.M)))
    print('%s imports: %s' % (mod, [a or b for a, b in imps]))
    print('%s writes/reads files: %s' % (mod, re.findall(r'np\.(?:save|load)\([^)]*\)|open\([^)]*\)', src)))

# ---------------------------------------------------------------- .gitattributes
ga = (REPO / '.gitattributes').read_text(encoding='utf-8')
print('\n.gitattributes contains "* -text": %s' % ('* -text' in ga))
try:
    r = subprocess.run(['git', '-C', str(REPO), 'check-attr', 'text', '--', 'code/scripts/pt_engine.py'],
                       capture_output=True, text=True, timeout=30)
    print('git check-attr text pt_engine.py ->', r.stdout.strip())
except Exception as e:
    print('git check-attr failed:', e)

# ---------------------------------------------------------------- versions: import order matters
code_first = ("import sys; sys.path.insert(0, r'%s'); import pt_engine; import numpy, scipy, sympy, mpmath; "
              "print('pt_engine first: numpy', numpy.__version__, numpy.__file__); print('  scipy', scipy.__version__, "
              "'sympy', sympy.__version__, 'mpmath', mpmath.__version__)" % str(SR / 'scripts'))
code_np_first = ("import sys; sys.path.insert(0, r'%s'); import numpy; import pt_engine; import scipy; "
                 "print('numpy first: numpy', numpy.__version__, numpy.__file__, '; scipy', scipy.__version__)"
                 % str(SR / 'scripts'))
for code in (code_first, code_np_first):
    r = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, timeout=300)
    print(r.stdout.strip() or r.stderr.strip()[-400:])
print('python', sys.version.split()[0], sys.executable)
print('done')
