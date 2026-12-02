"""Referee check 1 (Test MP): the freeze witness, the printed prefix hash, the run's protocol hash field and the file
times. Reads only. Usage: py -3.11 ref_hash_times.py > ref_hash_times_output.txt"""
import sys, hashlib, pathlib, json, datetime
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
TOP = WK.parent
proto = (TOP / 'PROTOCOL_MP.txt').read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
i = proto.index(MARK)
h_whole = hashlib.sha256(proto).hexdigest()
h_prefix_excl = hashlib.sha256(proto[:i]).hexdigest()
h_prefix_incl = hashlib.sha256(proto[:i + len(MARK)]).hexdigest()
after = proto[i + len(MARK):]
print('PROTOCOL_MP.txt bytes', len(proto), '; marker at byte', i, '; bytes after the marker line:', repr(after))
print('CRLF line ends present:', b'\r\n' in proto)
print('whole-file sha256          ', h_whole)
print('prefix (excl. marker) sha256', h_prefix_excl)
print('prefix (incl. marker) sha256', h_prefix_incl)
wit = (WK / 'FREEZE_WITNESS_MP.txt').read_text(encoding='utf-8')
print('witness text:', repr(wit))
print('witness carries the whole-file hash:', h_whole in wit)
log = (WK / 'mp_run_run3_output.txt').read_text(encoding='utf-8').splitlines()[0]
print('run-3 log first line:', log)
print('printed prefix hash equals my prefix (excl. marker) hash:', h_prefix_excl in log)
rows = [json.loads(l) for l in open(WK / 'mp_points.jsonl', encoding='utf-8')]
print('records:', len(rows), '; distinct protocol_sha256 fields:', sorted(set(r['protocol_sha256'] for r in rows)))
print('distinct (case, fit, which):', len(set((tuple(r['case']), r['fit'], r['which']) for r in rows)))
print()
print('file times (mtime, UTC):')
files = [TOP / 'PROTOCOL_MP.txt', TOP / 'NOTE.md'] + sorted(p for p in WK.iterdir() if p.is_file())
for p in sorted(files, key=lambda q: q.stat().st_mtime):
    t = datetime.datetime.fromtimestamp(p.stat().st_mtime, datetime.timezone.utc)
    print(f'  {t.isoformat(timespec="seconds")}  {p.stat().st_size:7d}  {p.relative_to(TOP)}')
