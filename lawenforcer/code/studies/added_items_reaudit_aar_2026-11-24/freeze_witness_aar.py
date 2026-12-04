"""Freeze witness for PROTOCOL_AAR.txt: sha256 of everything above the marker, with the UTC time. Run once, at the
freeze. Writes FREEZE_WITNESS_AAR.txt; refuses to overwrite an existing witness."""
import datetime
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
MARK = b'----- marker: everything above this line is frozen -----'
b = (HERE / 'PROTOCOL_AAR.txt').read_bytes()
assert b.count(b'\r') == 0, 'CR bytes in the protocol'
h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
out = HERE / 'FREEZE_WITNESS_AAR.txt'
assert not out.exists(), 'witness already written'
t = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
out.write_text(f'PROTOCOL_AAR.txt frozen at {t}\nprefix sha256 {h}\n', encoding='utf-8', newline='\n')
print(t, h)
