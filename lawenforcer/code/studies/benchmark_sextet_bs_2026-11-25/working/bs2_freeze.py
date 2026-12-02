"""Freeze PROTOCOL_BS2.txt -> FREEZE_BS2.txt (prefix and whole-file sha256, UTC); refuses to overwrite."""
import hashlib, pathlib, time, sys
HERE = pathlib.Path(__file__).resolve().parent
P = HERE / 'PROTOCOL_BS2.txt'; F = HERE / 'FREEZE_BS2.txt'
MK = b'----- marker: everything above this line is frozen -----'
b = P.read_bytes(); assert b.count(MK) == 1
pre = hashlib.sha256(b[:b.index(MK) + len(MK)]).hexdigest(); full = hashlib.sha256(b).hexdigest()
if F.exists():
    sys.exit('FREEZE_BS2.txt exists')
F.write_text(f'PROTOCOL_BS2.txt frozen {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}\n'
             f'prefix sha256 {pre}\nwhole-file sha256 at freeze {full}\n', encoding='utf-8', newline='\n')
print(F.read_text(encoding='utf-8'))
