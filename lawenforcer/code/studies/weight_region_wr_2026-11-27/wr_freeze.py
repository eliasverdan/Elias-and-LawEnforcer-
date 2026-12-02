"""Freeze PROTOCOL_WR.txt: sha256 of everything above the marker line and of the whole file, with the UTC time ->
FREEZE_WR.txt (refuses to overwrite). Run once, at the freeze."""
import hashlib, pathlib, time, sys
HERE = pathlib.Path(__file__).resolve().parent
P = HERE / 'PROTOCOL_WR.txt'; F = HERE / 'FREEZE_WR.txt'
MK = b'----- marker: everything above this line is frozen -----'
b = P.read_bytes()
assert b.count(MK) == 1 and b.count(b'\r') == 0
pre = hashlib.sha256(b[:b.index(MK)]).hexdigest(); full = hashlib.sha256(b).hexdigest()
if F.exists():
    sys.exit('FREEZE_WR.txt exists')
F.write_text(f'PROTOCOL_WR.txt frozen at {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}\n'
             f'prefix sha256 {pre}\nwhole-file sha256 at freeze {full}\n', encoding='utf-8', newline='\n')
print(F.read_text(encoding='utf-8'))
