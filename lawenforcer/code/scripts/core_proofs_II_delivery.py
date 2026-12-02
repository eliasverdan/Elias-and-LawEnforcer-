from pathlib import Path
import hashlib,json
pdf=Path('../finite_geometry_reading_A_draft.pdf')
r=dict(pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),visual_review='All 31 pages inspected via six contact sheets; pages 13,14,19 at page scale; final affected appendix sheets re-inspected. No clipping, overlap or missing text observed.',pages=31,final_builds=[6,7],mechanical_audit='core_proofs_II_final_audit_run2_output.txt')
Path('../results/core_proofs_II_delivery_manifest.json').write_text(json.dumps(r,indent=2))
print('Delivery manifest saved; PDF SHA-256',r['pdf_sha256'])
