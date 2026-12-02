"""Record completed visual verification without rerunning or altering research."""
from pathlib import Path
import json,hashlib
R=Path('..');O=R/'results'
p=O/'correlated_delivery_manifest.json';manifest=json.loads(p.read_text(encoding='utf-8'))
for row in manifest['files']:
 q=Path(row['path']);assert hashlib.sha256(q.read_bytes()).hexdigest()==row['sha256'],str(q)
manifest['visual_QA']='All 53 pages reviewed in contact sheets; pages 1,12,13,14,49 inspected at reading resolution. Final spacing revision re-rendered throughout; pages 6,12,14 rechecked. No clipping, overlap, missing glyphs or broken references.'
manifest['final_pdf_sha256']=hashlib.sha256((R/'finite_geometry_reading_A_draft.pdf').read_bytes()).hexdigest()
p.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print('FINAL_PDF_PAGES',manifest['pages'],flush=True)
print('EXACT_NAMED_CHECKS',manifest['checks'],flush=True)
print('FINAL_PDF_SHA256',manifest['final_pdf_sha256'],flush=True)
print('ALL_DELIVERY_HASHES_VERIFIED_AND_VISUAL_QA_COMPLETE',flush=True)
