"""Freeze helper: sha256 of PROTOCOL_SMR.txt's bytes before the marker line; writes it into smr.py's FROZEN_PREFIX and
prints both hashes (the witness file is written by hand from this output)."""
import hashlib
import pathlib
import time

HERE = pathlib.Path(__file__).resolve().parent
MARK = b'---- END OF FROZEN PREFIX ----'
b = (HERE / 'PROTOCOL_SMR.txt').read_bytes()
assert b'\r' not in b[:b.index(MARK)], 'CR in the prefix'
h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
src = (HERE / 'smr.py').read_bytes()
old = b"FROZEN_PREFIX = None   # set at the freeze"
assert src.count(old) == 1
src = src.replace(old, f"FROZEN_PREFIX = '{h}'   # set at the freeze".encode())
(HERE / 'smr.py').write_bytes(src)
print('freeze time', time.strftime('%Y-%m-%dT%H:%M:%S%z'))
print('PROTOCOL_SMR prefix sha256', h)
print('smr.py sha256', hashlib.sha256((HERE / 'smr.py').read_bytes()).hexdigest())
