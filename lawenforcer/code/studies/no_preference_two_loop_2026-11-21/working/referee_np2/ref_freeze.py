"""Referee NP2, task 1: recompute the freeze hashes of ../../BRIEF_NP2.txt and compare with the witness.

Prints: prefix sha256 (bytes before the marker line), the same including the marker line, whole-file sha256, byte
count, CRLF count, marker count, bytes after the marker line, and whether the witness carries the prefix hash.
Read-only except its own output file in this folder.
"""
import hashlib
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ref_common import Out  # noqa: E402

o = Out('ref_freeze')
BRIEF = HERE.parents[1] / 'BRIEF_NP2.txt'
WIT = HERE.parent / 'FREEZE_WITNESS_NP2.txt'
MARK = b'----- marker: everything above this line is frozen -----'

data = BRIEF.read_bytes()
n_mark = data.count(MARK)
cut = data.index(MARK)
end_mark = cut + len(MARK)
pre = hashlib.sha256(data[:cut]).hexdigest()
pre_incl = hashlib.sha256(data[:end_mark]).hexdigest()
whole = hashlib.sha256(data).hexdigest()
wit = WIT.read_text(encoding='utf-8')
o('brief:', BRIEF.name)
o('bytes', len(data), 'CRLF', data.count(b'\r\n'), 'markers', n_mark, 'bytes after marker', len(data) - end_mark,
  repr(data[end_mark:]))
o('prefix sha256 (before marker line):', pre)
o('prefix sha256 (incl. marker line): ', pre_incl)
o('whole-file sha256:                 ', whole)
o('witness carries prefix hash:', pre in wit, '| whole-file hash:', whole in wit)
o('byte before marker is newline:', data[cut - 1:cut] == b'\n')
o.save()
