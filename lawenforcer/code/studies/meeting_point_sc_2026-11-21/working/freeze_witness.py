"""Freeze witness for PROTOCOL_MPSC.txt: prints and writes the prefix hash (bytes before the marker, as MP's script
hashed its protocol), the whole-file hash and the UTC time. Run once, before any other script of this test."""
import hashlib, pathlib, datetime
HERE = pathlib.Path(__file__).resolve().parent
P = HERE.parent / 'PROTOCOL_MPSC.txt'
b = P.read_bytes()
MARK = b'----- marker: everything above this line is frozen -----'
i = b.index(MARK)
pre = hashlib.sha256(b[:i]).hexdigest()
whole = hashlib.sha256(b).hexdigest()
now = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
crlf = b.count(b'\r\n')
txt = (f'PROTOCOL_MPSC.txt frozen {now}\n'
       f'prefix sha256 (bytes before the marker): {pre}\n'
       f'whole-file sha256: {whole}\n'
       f'size {len(b)} bytes; CRLF count {crlf}\n')
out = HERE / 'FREEZE_WITNESS_MPSC.txt'
assert not out.exists(), 'witness already written'
out.write_text(txt, encoding='utf-8', newline='\n')
print(txt)
