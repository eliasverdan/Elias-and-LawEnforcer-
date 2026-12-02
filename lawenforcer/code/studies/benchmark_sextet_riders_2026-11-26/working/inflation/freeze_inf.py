"""Freeze PROTOCOL_INF.txt: sha256 of the prefix above the marker, with the UTC time, into FREEZE_INF.txt."""
import hashlib, pathlib, datetime
HERE = pathlib.Path(__file__).resolve().parent
MARK = b'----- marker: everything above this line is frozen -----'
b = (HERE / 'PROTOCOL_INF.txt').read_bytes()
h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
full = hashlib.sha256(b).hexdigest()
t = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
(HERE / 'FREEZE_INF.txt').write_text(f'PROTOCOL_INF.txt prefix sha256 {h}\nfull file sha256 {full}\nfrozen {t}\n',
                                     encoding='utf-8', newline='\n')
print(h, full, t)
