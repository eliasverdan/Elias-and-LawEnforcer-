"""Freeze PROTOCOL_BS.txt: sha256 of the prefix up to the marker and of the whole file, with UTC time -> FREEZE_BS.txt
(refuses to overwrite)."""
import hashlib, pathlib, time, sys
HERE = pathlib.Path(__file__).resolve().parent
P = HERE / 'PROTOCOL_BS.txt'; F = HERE / 'FREEZE_BS.txt'
MK = b'----- marker: everything above this line is frozen -----'
b = P.read_bytes(); assert b.count(MK) == 1
pre = hashlib.sha256(b[:b.index(MK) + len(MK)]).hexdigest(); full = hashlib.sha256(b).hexdigest()
if F.exists():
    sys.exit('FREEZE_BS.txt exists')
F.write_text(f'PROTOCOL_BS.txt frozen {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}\n'
             f'prefix sha256 {pre}\nwhole-file sha256 at freeze {full}\n', encoding='utf-8', newline='\n')
print(F.read_text(encoding='utf-8'))
