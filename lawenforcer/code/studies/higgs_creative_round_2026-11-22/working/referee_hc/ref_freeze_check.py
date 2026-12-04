"""Referee check R-F: the frozen prefixes of BRIEF_HC, SEEDS_HC and PROTOCOL_KS1 still hash to their witnesses.

EXPECTED OUTCOME (written before the run): all three prefixes match (sha256 of the bytes before the marker line);
no CRLF in any of the three files.
"""
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MARK = b'----- marker: everything above this line is frozen -----'
files = {
    'BRIEF_HC.txt': (ROOT / 'BRIEF_HC.txt', '1a60db1a8a3012bb45ccd6df4e6984bea2843f0d130a30e28713351e95862ee0'),
    'SEEDS_HC.txt': (ROOT / 'SEEDS_HC.txt', '6e672fa4a32dd29b978db0beadac7c36d80b78743e1f587d16bbf99fa398f1f9'),
    'PROTOCOL_KS1.txt': (ROOT / 'working' / 'K' / 'PROTOCOL_KS1.txt',
                         '694dd631a33edab95f864fa4c8cbac686192ad1a9111028ca9844cd96c54cf1b'),
}
for nm, (p, want) in files.items():
    b = p.read_bytes()
    h = hashlib.sha256(b[:b.index(MARK)]).hexdigest()
    print(nm, 'prefix match' if h == want else f'MISMATCH {h}', 'CRLF' if b'\r\n' in b else 'no CRLF', len(b), 'bytes')
