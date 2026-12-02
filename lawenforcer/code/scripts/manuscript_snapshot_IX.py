"""Preserve the authorised manuscript baseline before integration; no model imports."""
from pathlib import Path
import hashlib, json, shutil

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'results/manuscript_IX_before'
assert not DEST.exists(), 'Do not overwrite an existing baseline'
sources = sorted((ROOT / '../archive/papers/reading_A').glob('*.tex'))
pdfs = [ROOT / '../archive/papers/reading_A/main.pdf', ROOT / 'finite_geometry_reading_A_draft.pdf']
assert len(sources) == 12
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()
history = {}
for directory in ['scripts', 'results']:
    for p in sorted((ROOT / directory).rglob('*')):
        if not p.is_file() or any(x in p.parts for x in ['__pycache__', '_deps', 'archive', '_archive', 'tmp']):
            continue
        if 'manuscript_IX' in p.name or p.name == 'manuscript_snapshot_IX.py':
            continue
        history[p.relative_to(ROOT).as_posix()] = digest(p)
for p in sorted(ROOT.glob('*.md')):
    if p.name != 'RESULTS_2026-09-18_manuscript_IX.md':
        history[p.name] = digest(p)
saved = {}
for p in sources + pdfs:
    rel = p.relative_to(ROOT)
    target = DEST / rel
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(p, target)
    assert digest(target) == digest(p)
    saved[rel.as_posix()] = {'sha256': digest(p), 'snapshot': target.relative_to(ROOT).as_posix()}
data = {'historical_files': history, 'manuscript_originals': saved}
(ROOT / 'results/manuscript_IX_baseline.json').write_text(json.dumps(data, indent=2), encoding='utf-8')
print('SNAPSHOT_SOURCES', len(sources), 'SNAPSHOT_PDFS', len(pdfs))
print('HISTORICAL_FILES', len(history))
print('SNAPSHOT_BYTE_EQUALITY PASS')
