"""Freeze witness for Test HSM's protocol (../PROTOCOL_HSM.txt). Writes FREEZE_WITNESS_HSM.txt next to this script.

EXPECTED OUTCOME (written before the first run): prints the sha256 of the bytes above the marker line and of the whole
file, the byte count and 0 CRLF.
"""
import datetime
import hashlib
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL_HSM.txt'
MARK = b'----- marker: everything above this line is frozen -----'

data = PROTO.read_bytes()
cut = data.index(MARK)
utc = datetime.timezone.utc
lines = [
    'FREEZE WITNESS, Test HSM protocol (PROTOCOL_HSM.txt)',
    'witness written (UTC): ' + datetime.datetime.now(utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    'protocol file mtime (UTC): ' + datetime.datetime.fromtimestamp(PROTO.stat().st_mtime, utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    'prefix sha256 (bytes before the marker line): ' + hashlib.sha256(data[:cut]).hexdigest(),
    'whole-file sha256: ' + hashlib.sha256(data).hexdigest(),
    f'bytes: {len(data)}; CRLF: {data.count(bytes([13, 10]))}',
]
(HERE / 'FREEZE_WITNESS_HSM.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
