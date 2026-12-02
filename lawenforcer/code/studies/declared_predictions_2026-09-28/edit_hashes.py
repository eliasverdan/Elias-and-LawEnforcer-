"""edit_hashes.py -- agent "editor", 28 Sep 2026 (pre-freeze drafting aid for protocol_v2.txt; not a frozen test).

Computes the full sha256 of every file that the DIP scripts import, read, or re-implement verbatim (rules 3 and 4 of
protocol_v2.txt), reports the line-ending convention (CRLF / LF) of each, and checks that the protocol marker phrase
occurs exactly once in protocol_v2.txt when that file exists. Read-only: nothing is written except stdout.
"""
import hashlib, pathlib

REPO = pathlib.Path(__file__).resolve().parents[3]
SR = REPO / 'code'
NOTES = SR / "studies/declared_predictions_2026-09-28"
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'

FILES = [
    ('imported', SR / 'scripts' / 'pt_engine.py'),
    ('imported', SR / 'scripts' / 'fst_check2.py'),
    ('imported (by fst_check2)', SR / 'scripts' / 'fst_check.py'),
    ('not imported (recorded only)', SR / 'scripts' / 'fst_check3.py'),
    ('not imported (recorded only)', SR / 'scripts' / 'jl_common.py'),
    ('read', SR / 'results' / 'jl_fits.json'),
    ('read', SR / 'results' / 'pt_A_run.json'),
    ('read', NOTES / 'data_sheet_orchestrator.txt'),
    ('re-implemented', REPO / "archive/papers/restatement_paper/checks/restatement_checks3.py"),
    ('re-implemented', NOTES / 'theory_scalars.py'),
    ('re-implemented', NOTES / 'theory_symmetry.py'),
    ('re-implemented', NOTES / 'theory_gauge.py'),
    ('re-implemented', NOTES / 'inv_family_menu_check.py'),
    ('re-implemented (conventions)', NOTES / 'theory_seesaw.py'),
    ('reference values (K8)', NOTES / 'referee_k8_grid_check_run1_output.txt'),
]

for kind, p in FILES:
    b = p.read_bytes()
    crlf = b.count(b'\r\n')
    lf = b.count(b'\n')
    print('%-30s %-70s %s  lines=%d %s' % (kind, str(p.relative_to(REPO)).replace('\\', '/'),
                                         hashlib.sha256(b).hexdigest(), lf, 'CRLF' if crlf and crlf == lf else 'LF'))

p2 = NOTES / 'protocol_v2.txt'
if p2.exists():
    b = p2.read_bytes()
    print('protocol_v2.txt: marker occurrences = %d ; CRLF = %d ; LF = %d' % (b.count(MARKER), b.count(b'\r\n'),
                                                                               b.count(b'\n')))
    i = b.index(MARKER)
    print('protocol_v2.txt: sha256 of the prefix up to and including the marker =',
          hashlib.sha256(b[:i + len(MARKER)]).hexdigest(), '(drafting only; the frozen hash is taken on the RESULTS file)')
    j = b.find(b'# Test DIP')
    print('protocol_v2.txt: first "# Test DIP" at byte %d ; prefix lines = %d' % (j, b[:i].count(b'\n') + 1))
print('done')
