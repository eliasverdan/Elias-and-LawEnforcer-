"""Referee check r0: freeze provenance and script/run chronology (no physics).

- sha256 of the first 20646 bytes of E3F_FROZEN.txt against the witness file;
- the protocol hash printed by each run (scripts hash the WHOLE file, so it changes as notes are appended): the
  earliest runs must print the prefix hash, i.e. the file was exactly the frozen prefix then;
- modification times of the scripts against the start/end of their cited runs.
Usage: python r0_provenance.py <run_id>
"""
import sys
import re
import json
import hashlib
import pathlib
import datetime as dt

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
WIT = pathlib.Path(r'<home>\AppData\Roaming\Claude\side-session-notes\local_586f5769-e242-407b-a2e9-081be3247a94'
                   r'\vacuum_e2e_3fam_FREEZE_WITNESS.txt')
raw = (W/'E3F_FROZEN.txt').read_bytes()
pref = hashlib.sha256(raw[:20646]).hexdigest()
wit = WIT.read_text(encoding='utf-8')
wsha = re.search(r'sha256\s+([0-9a-f]{64})', wit).group(1)
wtime = re.search(r'time\s+(\S+)', wit).group(1)
out = dict(prefix_sha=pref, witness_sha=wsha, witness_time=wtime, match=pref == wsha, file_bytes=len(raw),
           prefix_tail=raw[20600:20646].decode('utf-8', 'replace'), runs=[])
print(f'prefix sha256 {pref}; witness {wsha}; match {pref == wsha}; witness time {wtime}; file now {len(raw)} bytes')


def mt(p):
    return dt.datetime.fromtimestamp(p.stat().st_mtime)


for p in sorted(W.glob('*_output.txt'), key=mt):
    txt = p.read_text(encoding='utf-8', errors='replace')
    m = re.search(r'sha256 ([0-9a-f]{64})', txt)
    secs = re.findall(r'\[(\d+) s\]', txt)
    end = mt(p)
    start = end - dt.timedelta(seconds=int(secs[-1])) if secs else None
    out['runs'].append(dict(file=p.name, start=str(start), end=str(end), printed_sha=m.group(1) if m else None))
for r in out['runs'][:8]:
    print(f"{r['file']}: start ~{r['start']}, end {r['end']}, printed sha {(r['printed_sha'] or '-')[:16]}")
first = min((r for r in out['runs'] if r['start'] not in (None, 'None')), key=lambda r: r['start'])
out['first_run'] = first
print(f"earliest run start (from its elapsed-time stamps): {first['file']} at {first['start']}")
scripts = {p.name: str(mt(p)) for p in W.glob('*.py')}
out['script_mtimes'] = scripts
(HERE/f'r0_provenance_run{RUN}.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
