"""Test SP: freeze PROTOCOL_SP.txt (sha256 of everything above the marker line) into FREEZE_SP.txt with the UTC time.
Usage: py -3.11 sp_freeze.py   (refuses to overwrite an existing FREEZE_SP.txt)"""
import hashlib, pathlib, time
H = pathlib.Path(__file__).resolve().parent
M = b'----- marker: everything above this line is frozen -----'
b = (H / 'PROTOCOL_SP.txt').read_bytes()
assert M in b, 'no marker line'
h = hashlib.sha256(b[:b.index(M)]).hexdigest()
f = H / 'FREEZE_SP.txt'
assert not f.exists(), 'FREEZE_SP.txt exists'
f.write_text(f'PROTOCOL_SP.txt prefix sha256 {h}\nfrozen {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}\n',
             encoding='utf-8', newline='\n')
print(h)
