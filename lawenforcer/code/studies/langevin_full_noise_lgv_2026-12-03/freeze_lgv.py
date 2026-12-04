"""Freeze Scoping LGV: sha256 of PROTOCOL_LGV.txt's bytes before the marker -> lgv.py's FROZEN_PREFIX; then the hashes of
lgv.py, lgv_fast.py, lgv_engine.py -> LGV_FREEZE_WITNESS.txt (with the disclosures in freeze_disclosures.txt)."""
import datetime
import hashlib
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
MARK = b'---- END OF FROZEN PREFIX ----'
b = (HERE / 'PROTOCOL_LGV.txt').read_bytes()
assert b'\r\n' not in b
i = b.index(MARK)
pre = hashlib.sha256(b[:i]).hexdigest()
src = (HERE / 'lgv.py').read_text(encoding='utf-8')
src2 = re.sub(r"^FROZEN_PREFIX = None", f"FROZEN_PREFIX = '{pre}'", src, count=1, flags=re.M)
assert src2 != src
(HERE / 'lgv.py').write_bytes(src2.encode('utf-8'))
h = {f: hashlib.sha256((HERE / f).read_bytes()).hexdigest() for f in ('lgv.py', 'lgv_fast.py', 'lgv_engine.py')}
now = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
disc = (HERE / 'freeze_disclosures.txt').read_text(encoding='utf-8')
txt = (f'LGV FREEZE WITNESS\nfrozen at {now}\nPROTOCOL_LGV.txt prefix (bytes before the marker line) sha256 {pre}\n'
       + ''.join(f'{f} sha256 {v}\n' for f, v in h.items()) + '\n' + disc)
(HERE / 'LGV_FREEZE_WITNESS.txt').write_bytes(txt.encode('utf-8'))
print(txt)
