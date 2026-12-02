"""Referee IH: order of events and provenance (read-only).

 - PROTOCOL_IH's frozen prefix sha256 against FREEZE_WITNESS_IH.txt; CR bytes;
 - modification times (UTC) of every file of the check, and of the inputs it reads from Checks LD, VC and GL-H;
 - sha256 of every file against the provenance entries recorded in out/ih_xi.json, out/ih_sm.json, out/ih_score.json;
 - the read-only modules' hashes against DISPOSITIONS_LD / DISPOSITIONS_VC's listed hashes.
Usage: py -3.11 ref_ih_provenance.py > out_ref/ref_ih_provenance_output.txt
"""
import datetime
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
IH = HERE.parents[1]
W = IH / 'working'
NOTES = IH.parent
MARK = b'----- marker: everything above this line is frozen -----'


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def mt(p):
    return datetime.datetime.fromtimestamp(pathlib.Path(p).stat().st_mtime, datetime.timezone.utc).strftime(
        '%Y-%m-%dT%H:%M:%S.%fZ')


b = (IH / 'PROTOCOL_IH.txt').read_bytes()
pre = b[:b.index(MARK)]
print('PROTOCOL_IH prefix sha256', hashlib.sha256(pre).hexdigest())
print('  CR bytes in protocol:', b.count(b'\r'), '; bytes after the marker line:', len(b) - b.index(MARK) - len(MARK))
print('  witness:', (IH / 'FREEZE_WITNESS_IH.txt').read_text(encoding='utf-8').strip().replace('\n', ' | '))
print('  whole file sha256', sha(IH / 'PROTOCOL_IH.txt'))
print()
print('modification times (UTC):')
files = sorted([p for p in IH.rglob('*') if p.is_file() and 'referee_ih' not in p.parts], key=lambda p: p.stat().st_mtime)
for p in files:
    print(f'  {mt(p)}  {p.relative_to(IH)}  {sha(p)[:16]}')
print()
print('inputs read by the check (mtime UTC, sha256):')
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
GLH = NOTES / 'gl_mechanisms_2026-11-06' / 'glh'
for p in [LDW / 'out' / 'ld_bv_r1.json', LDW / 'out' / 'ld_btreat.json', LDW / 'out' / 'ld_dir.json',
          LDW / 'ld_x.py', LDW / 'ld_common.py', VCW / 'vc_common.py', VCW / 'out' / 'vc_h.json',
          VCW / 'vc_h_diag_run1_output.txt', GLH / 'glh_lib.py']:
    print(f'  {mt(p)}  {p.relative_to(NOTES)}  {sha(p)}')
print()
print('provenance recorded in the outputs against the files now:')
for jn in ('ih_xi.json', 'ih_sm.json', 'ih_score.json'):
    d = json.loads((W / 'out' / jn).read_text(encoding='utf-8'))
    for key in ('provenance', 'provenance_modules'):
        if key not in d:
            continue
        for name, h in d[key].items():
            cands = [W / name, NOTES / name, W / 'out' / name, GLH / name]
            cur = None
            for c in cands:
                if c.exists():
                    cur = sha(c); break
            print(f'  {jn}:{key}: {name}: recorded {h[:16]} now {cur[:16] if cur else None}  '
                  f'{"SAME" if cur == h else "DIFFERENT"}')
    if 'ih_xi_sha256' in d:
        cur = sha(W / 'out' / 'ih_xi.json')
        print(f'  {jn}: ih_xi_sha256 recorded {d["ih_xi_sha256"][:16]} now {cur[:16]} {"SAME" if cur == d["ih_xi_sha256"] else "DIFFERENT"}')
print()
print('read-only modules against the dispositions\' listed hashes:')
listed = {
    LDW / 'ld_x.py': '68040e1b94aee9fa63042f5f7c785c7b19cf54055e2474f0f624366117dd41e7',
    LDW / 'ld_common.py': '6929e85966622579122da63f59abf2e6cba947623bb4143eb33663fec78ade09',
    LDW / 'ld_dir.py': '2d6cdad9762be12353717d70ea1988dea7e8aea8694cf149c4ef4c99bbc7f828',
    VCW / 'vc_common.py': '42aa55e7e637af7482cc5e54461929e0e160325d4e3704811305b980a0900cdf',
}
for p, h in listed.items():
    print(f'  {p.relative_to(NOTES)}: {"SAME" if sha(p) == h else "DIFFERENT"}')
