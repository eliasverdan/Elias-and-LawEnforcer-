"""Freeze Scoping PIX: hash PROTOCOL_PIX.txt's bytes before the marker, write the hash into pix.py's FROZEN_PREFIX line,
hash pix.py, and append both (with UTC time) to PIX_FREEZE_WITNESS.txt (whose disclosure text is written beforehand)."""
import datetime
import hashlib
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
MARK = b'---- END OF FROZEN PREFIX ----'
b = (HERE / 'PROTOCOL_PIX.txt').read_bytes()
assert b'\r' not in b, 'CR in protocol'
i = b.index(MARK)
assert b[i - 1:i] == b'\n' and b[i + len(MARK):] in (b'\n', b'')
hp = hashlib.sha256(b[:i]).hexdigest()
src = (HERE / 'pix.py').read_text(encoding='utf-8')
src2, n = re.subn(r"^FROZEN_PREFIX = None ", f"FROZEN_PREFIX = '{hp}'", src, count=1, flags=re.M)
assert n == 1
(HERE / 'pix.py').write_bytes(src2.encode('utf-8'))
hs = hashlib.sha256((HERE / 'pix.py').read_bytes()).hexdigest()
t = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
w = HERE / 'PIX_FREEZE_WITNESS.txt'
txt = w.read_text(encoding='utf-8')
txt += (f'\nFREEZE ({t})\n  PROTOCOL_PIX.txt prefix (bytes before the marker line, {i} bytes, LF only) sha256 {hp}\n'
        f'  pix.py (with FROZEN_PREFIX set) sha256 {hs}\n')
w.write_bytes(txt.encode('utf-8'))
print(hp, hs, t)
