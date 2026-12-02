"""Freeze witness for computation CB: ../PROTOCOL_CB.txt. Writes FREEZE_WITNESS_CB.txt here.

EXPECTED OUTCOME (written before the first run): prints the sha256 of the bytes above the marker line and of the whole
file, the byte count and 0 CRLF.
"""
import datetime
import hashlib
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
MARK = b'----- marker: everything above this line is frozen -----'
utc = datetime.timezone.utc
p = HERE.parent / 'PROTOCOL_CB.txt'
data = p.read_bytes()
cut = data.index(MARK)
lines = ['FREEZE WITNESS, computation CB',
         'witness written (UTC): ' + datetime.datetime.now(utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
         'PROTOCOL_CB.txt: mtime (UTC) ' + datetime.datetime.fromtimestamp(p.stat().st_mtime, utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
         '  prefix sha256 (bytes before the marker line): ' + hashlib.sha256(data[:cut]).hexdigest(),
         '  whole-file sha256: ' + hashlib.sha256(data).hexdigest(),
         f'  bytes: {len(data)}; CRLF: {data.count(bytes([13, 10]))}']
(HERE / 'FREEZE_WITNESS_CB.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
