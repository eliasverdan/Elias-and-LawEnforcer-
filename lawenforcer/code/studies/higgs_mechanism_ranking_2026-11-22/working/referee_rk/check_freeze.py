"""Referee check: recompute the sha256 of PROTOCOL_RK.txt above the marker and compare with the witness.
Read-only on the ranking folder."""
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TOP = HERE.parent.parent
MARK = b'----- marker: everything above this line is frozen -----'
b = (TOP / 'PROTOCOL_RK.txt').read_bytes()
print('CR bytes:', b.count(b'\r'))
print('marker count:', b.count(MARK))
pre = b[:b.index(MARK)]
h = hashlib.sha256(pre).hexdigest()
w = (TOP / 'FREEZE_WITNESS_RK.txt').read_text(encoding='utf-8')
print('computed :', h)
print('witness  :', w.strip().splitlines()[-1])
print('MATCH' if h in w else 'MISMATCH')
after = b[b.index(MARK) + len(MARK):]
print('bytes after marker:', repr(after))
