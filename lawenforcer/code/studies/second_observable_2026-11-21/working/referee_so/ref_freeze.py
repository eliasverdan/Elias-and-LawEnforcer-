"""Referee SO: independent freeze check of ../../BRIEF_SO.txt against ../FREEZE_WITNESS_SO.txt (read-only).

Computes the sha256 of (a) the bytes before the marker line, (b) the bytes up to and including the marker text,
(c) the whole file; counts CRLF; prints the witness lines for comparison. Writes nothing.
"""
import hashlib
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
BRIEF = HERE.parents[1] / 'BRIEF_SO.txt'
WIT = HERE.parent / 'FREEZE_WITNESS_SO.txt'
MARK = b'----- marker: everything above this line is frozen -----'

data = BRIEF.read_bytes()
n_mark = data.count(MARK)
cut = data.index(MARK)
# the marker must start a line
assert cut == 0 or data[cut - 1:cut] == b'\n', 'marker does not start a line'
pre = data[:cut]
print('brief bytes:', len(data), '; CRLF:', data.count(b'\r\n'), '; marker occurrences:', n_mark)
print('prefix sha256 (bytes before the marker line):', hashlib.sha256(pre).hexdigest())
print('sha256 (through the end of the marker text):', hashlib.sha256(data[:cut + len(MARK)]).hexdigest())
print('whole-file sha256:', hashlib.sha256(data).hexdigest())
print('bytes after the marker text:', repr(data[cut + len(MARK):]))
print('--- witness file ---')
print(WIT.read_text(encoding='utf-8'))
w = WIT.read_text(encoding='utf-8')
print('prefix hash in witness:', hashlib.sha256(pre).hexdigest() in w)
print('whole-file hash in witness:', hashlib.sha256(data).hexdigest() in w)
