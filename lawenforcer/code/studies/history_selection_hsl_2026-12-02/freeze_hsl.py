"""HSL freeze: sha256 of PROTOCOL_HSL.txt's bytes before the marker (LF), written into hsl.py's FROZEN_PREFIX; then the
sha256 of hsl.py as frozen; both into HSL_FREEZE_WITNESS.txt together with the local time and a disclosure."""
import datetime
import hashlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
MARK = b'---- END OF FROZEN PREFIX ----'
b = (HERE / 'PROTOCOL_HSL.txt').read_bytes()
assert b'\r\n' not in b, 'protocol has CRLF'
pre = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
src = (HERE / 'hsl.py').read_text(encoding='utf-8')
old = 'FROZEN_PREFIX = None          # set at the freeze'
assert old in src
src = src.replace(old, f"FROZEN_PREFIX = '{pre}'   # set at the freeze")
(HERE / 'hsl.py').write_bytes(src.encode('utf-8'))
hs = hashlib.sha256((HERE / 'hsl.py').read_bytes()).hexdigest()
now = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
disc = sys.argv[1] if len(sys.argv) > 1 else ''
(HERE / 'HSL_FREEZE_WITNESS.txt').write_text(
    f'HSL FREEZE WITNESS\nlocal time: {now}\nPROTOCOL_HSL.txt prefix (bytes before "{MARK.decode()}", LF) sha256: {pre}\n'
    f'hsl.py (as frozen, FROZEN_PREFIX set) sha256: {hs}\n\nDISCLOSURE (what ran before the freeze)\n{disc}\n',
    encoding='utf-8', newline='\n')
print(pre, hs, now)
