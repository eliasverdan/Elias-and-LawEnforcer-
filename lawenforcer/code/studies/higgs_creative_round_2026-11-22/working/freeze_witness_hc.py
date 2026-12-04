"""Freeze witness for creative round HC: ../BRIEF_HC.txt and ../SEEDS_HC.txt. Writes FREEZE_WITNESS_HC.txt here.

EXPECTED OUTCOME (written before the first run): for each file, prints the sha256 of the bytes above the marker line
and of the whole file, the byte count and 0 CRLF.
"""
import datetime
import hashlib
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
MARK = b'----- marker: everything above this line is frozen -----'
utc = datetime.timezone.utc
lines = ['FREEZE WITNESS, creative round HC',
         'witness written (UTC): ' + datetime.datetime.now(utc).strftime('%Y-%m-%dT%H:%M:%SZ')]
for name in ('BRIEF_HC.txt', 'SEEDS_HC.txt'):
    p = HERE.parent / name
    data = p.read_bytes()
    cut = data.index(MARK)
    lines += [f'{name}: mtime (UTC) ' + datetime.datetime.fromtimestamp(p.stat().st_mtime, utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
              f'  prefix sha256 (bytes before the marker line): ' + hashlib.sha256(data[:cut]).hexdigest(),
              f'  whole-file sha256: ' + hashlib.sha256(data).hexdigest(),
              f'  bytes: {len(data)}; CRLF: {data.count(bytes([13, 10]))}']
(HERE / 'FREEZE_WITNESS_HC.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines))
