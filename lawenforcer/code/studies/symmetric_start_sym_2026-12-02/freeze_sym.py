"""Scoping SYM: freeze witness (sha256 of PROTOCOL_SYM's prefix, bytes before the marker line, LF endings; and of
sym.py). Usage: py -3.11 -B freeze_sym.py "<disclosure text>"  -> SYM_FREEZE_WITNESS.txt"""
import hashlib, pathlib, sys, datetime
HERE = pathlib.Path(__file__).resolve().parent
b = (HERE / 'PROTOCOL_SYM.txt').read_bytes()
assert b'\r' not in b, 'CRLF in protocol'
mark = b'---- END OF FROZEN PREFIX ----'
pre = b[:b.index(mark)]
hp = hashlib.sha256(pre).hexdigest()
s = (HERE / 'sym.py').read_bytes()
hs = hashlib.sha256(s).hexdigest()
now = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
txt = (f'SCOPING SYM FREEZE WITNESS\nlocal time: {now}\nPROTOCOL_SYM.txt prefix (bytes before the marker line, LF): '
       f'sha256 {hp} ({len(pre)} bytes)\nsym.py: sha256 {hs} ({len(s)} bytes)\n\nDisclosure of everything run before '
       f'the freeze:\n{sys.argv[1] if len(sys.argv) > 1 else "(none)"}\n')
(HERE / 'SYM_FREEZE_WITNESS.txt').write_text(txt, encoding='utf-8', newline='\n')
print(txt)
