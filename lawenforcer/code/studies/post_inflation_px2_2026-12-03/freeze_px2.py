"""Freeze helper for Scoping PX2: sha256 of PROTOCOL_PX2.txt's bytes before the marker line, written into px2.py's
FROZEN_PREFIX; then prints the sha256 of px2.py (for PX2_FREEZE_WITNESS.txt). Checks LF-only prefix."""
import hashlib
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
MARK = b'---- END OF FROZEN PREFIX ----'
b = (HERE / 'PROTOCOL_PX2.txt').read_bytes()
assert b.count(MARK) == 1 and b'\r' not in b, 'marker once, LF only'
pre = b[:b.index(MARK)]
h = hashlib.sha256(pre).hexdigest()
p = HERE / 'px2.py'
s = p.read_text(encoding='utf-8')
s2, n = re.subn(r"^FROZEN_PREFIX = None(.*)$", f"FROZEN_PREFIX = '{h}'\\1", s, count=1, flags=re.M)
assert n == 1
p.write_text(s2, encoding='utf-8', newline='\n')
print('prefix bytes', len(pre), 'sha256', h)
print('px2.py sha256', hashlib.sha256(p.read_bytes()).hexdigest())
