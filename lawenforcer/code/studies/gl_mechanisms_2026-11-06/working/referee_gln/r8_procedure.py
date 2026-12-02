"""Referee GL-N, item 5: the frozen prefix hash, its byte length, and the file times (UTC). Read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import datetime as dt, hashlib, os, pathlib, sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
G = pathlib.Path(str(_REPO / "code/studies/gl_mechanisms_2026-11-06"))
OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)
b = (G / 'working' / 'GLN_PROTOCOL.txt').read_bytes()
mk = b'----- marker: everything above this line is frozen -----'
say('marker occurrences: %d' % b.count(mk))
end = b.index(mk) + len(mk)
say('prefix bytes 0..%d (length %d); sha256 %s' % (end - 1, end, hashlib.sha256(b[:end]).hexdigest()))
say('witness claims 917f05c9abafc5281bdc2ec12e9fae313275fe23db3886d1e44938bce5eb1e56, bytes 0..3589')
say('CRLF in prefix: %s ; non-ASCII bytes in prefix: %d' % (b'\r\n' in b[:end], sum(1 for x in b[:end] if x > 127)))
src = (G / 'nu' / 'gln_check.py').read_text(encoding='utf-8')
say('gln_check.py asserts the hash: %s' % ("917f05c9abafc5281bdc2ec12e9fae313275fe23db3886d1e44938bce5eb1e56" in src and 'assert hashlib.sha256' in src))
for p in ('working/GLN_PROTOCOL.txt', 'working/GLN_FREEZE_WITNESS.txt', 'nu/gln_check.py', 'nu/gln_check_run1_output.txt'):
    st = os.stat(G / p)
    say('%-34s mtime %s UTC' % (p, dt.datetime.fromtimestamp(st.st_mtime, dt.timezone.utc).isoformat(timespec='seconds')))
say('output text verdict line: %s' % [l for l in (G / 'nu' / 'gln_check_run1_output.txt').read_text(encoding='utf-8').splitlines() if 'Verdict' in l])
(pathlib.Path(__file__).with_name('r8_procedure_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
