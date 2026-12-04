"""Freeze witness for the Higgs premise screen's brief (../BRIEF_HP.txt). Writes FREEZE_WITNESS_HP.txt here.

EXPECTED OUTCOME (written before the first run): prints the sha256 of the bytes above the marker line and of the whole
file, the byte count and 0 CRLF.
"""
import datetime
import hashlib
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
BRIEF = HERE.parent / 'BRIEF_HP.txt'
MARK = b'----- marker: everything above this line is frozen -----'

data = BRIEF.read_bytes()
cut = data.index(MARK)
utc = datetime.timezone.utc
lines = [
    'FREEZE WITNESS, Higgs premise screen brief (BRIEF_HP.txt)',
    'witness written (UTC): ' + datetime.datetime.now(utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    'brief file mtime (UTC): ' + datetime.datetime.fromtimestamp(BRIEF.stat().st_mtime, utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    'prefix sha256 (bytes before the marker line): ' + hashlib.sha256(data[:cut]).hexdigest(),
    'whole-file sha256: ' + hashlib.sha256(data).hexdigest(),
    f'bytes: {len(data)}; CRLF: {data.count(bytes([13, 10]))}',
]
(HERE / 'FREEZE_WITNESS_HP.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
