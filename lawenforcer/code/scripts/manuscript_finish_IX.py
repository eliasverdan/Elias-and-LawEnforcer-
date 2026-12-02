"""Record completed visual review and final delivery provenance."""
from pathlib import Path
import json,hashlib
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
path=R/'manuscript_IX_delivery_manifest.json'
m=json.loads(path.read_text(encoding='utf-8'))
assert m['page_count']==45 and not any(m['build_checks'].values())
assert m['changed_pages_since_previous_render']==['page-28.png']
assert sha(ROOT/'finite_geometry_reading_A_draft.pdf')==m['pdf_sha256']
assert sha(ROOT/'../archive/papers/reading_A/main.pdf')==m['pdf_sha256']
for n,h in m['sources'].items():assert sha(ROOT/'../archive/papers/reading_A'/n)==h,n
audit=(R/'manuscript_audit_IX_run5_output.txt').read_text()
assert 'MANUSCRIPT_SOURCE_AUDIT_PASS' in audit
assert 'DECIMAL_TRANSCRIPTION_CHECKS 122 UNMATCHED 0' in audit
base=json.loads((R/'manuscript_IX_baseline.json').read_text())
m['visual_inspection']={
    'status':'PASS',
    'all_pages_reviewed':list(range(1,46)),
    'method':'Eight rendered contact sheets for all pages; individual original-resolution review of pages 29, 31, 33, 35 and final page 28. No clipping, overlap, missing glyphs or accidental blank pages observed.',
    'final_render_comparison':'Only page 28 changed after the final notation correction; the other 44 page PNGs are byte-identical to the inspected render.'}
m['intentional_changed_existing_sources']=[p for p,d in base['manuscript_originals'].items() if p.endswith('.tex') and sha(ROOT/p)!=d['sha256']]
m['new_sources']=[n for n in m['sources'] if '../archive/papers/reading_A/'+n not in base['manuscript_originals']]
m['historical_research_files_unchanged']=655
m['snapshot_count']=14
m['decimal_transcription_checks']=122
m['labels']=93
m['unresolved_references_or_citations']=0
m['audit_output']='results/manuscript_audit_IX_run5_output.txt'
m['build_output']='results/manuscript_IX_pdflatex_run4.txt'
m['render_output']='results/manuscript_pdf_IX_run3_output.txt'
report='''
## Final verification

The final manuscript is 45 pages, built successfully with zero LaTeX errors, undefined references/citations, duplicate labels, overfull boxes, missing-glyph warnings or outstanding rerun requests. All 45 pages were rendered and visually inspected. The final notation correction changed only page 28; that page was re-inspected and the other 44 rendered pages remained byte-identical.

The final source audit passed: 16 TeX sources, 93 unique labels, 27 cited bibliography entries, 55 resolving evidence-file references, and 122 decimal transcription checks with zero mismatches. Short declared inputs, signs, integer counts and the mathematical scope of claims were reviewed separately; the decimal audit is a transcription check, not an independent replication of the physics. All 655 historical research files and all 14 preserved source/PDF snapshots pass their hash checks.

Both final PDF copies are byte-identical. SHA-256: `{hash}`.

The full final record is `results/manuscript_IX_delivery_manifest.json`; audit and rendering logs are `results/manuscript_audit_IX_run5_output.txt` and `results/manuscript_pdf_IX_run3_output.txt`. The source entry point is `paper_reading_A/main.tex`; the delivered PDF is `finite_geometry_reading_A_draft.pdf`.
'''.format(hash=m['pdf_sha256'])
with (ROOT/'MANUSCRIPT_UPDATE_2026-09-18.md').open('a',encoding='utf-8') as f:f.write(report)
frozen=ROOT/'RESULTS_2026-09-18_manuscript_IX.md'
with frozen.open('a',encoding='utf-8') as f:
    f.write('''
## Final outcomes

- IX1 PASS, with the disclosed baseline scope correction: 655 actual historical research files unchanged; 12 original TeX sources and 2 original PDFs preserved byte-for-byte. Current manuscript edits are explicitly authorised and listed in the delivery manifest.
- IX2 PASS: abstract, common inventory, introduction, spectral and EFT branches, conclusions and appendices agree. Completed III–VIII and shear results are integrated with failed screens and scope limits explicit. No canonical promotion or prohibited derived-physics claim was introduced.
- IX3 PASS: 122 decimal transcription checks, structured result checks and 55 evidence references resolve; new formulas and short declared inputs were checked against the saved notes/outputs. This is an evidence integration, not a re-run of all historical calculations.
- IX4 PASS: final build run 4 and PDF audit run 3 report zero errors, undefined references, duplicate labels, overfull boxes, missing glyphs or required reruns. Both delivered PDFs have the same hash.
- IX5 PASS: 45 nonempty rendered pages inspected through eight contact sheets; individual checks of pages 29, 31, 33, 35 and the corrected final page 28. The final render differs only on page 28, which was inspected again. No clipping, overlap, missing glyphs or accidental blank pages observed.
- IX6 INFORMATIVE: revision map, proof/certificate distinctions, bibliography verification, full logs including failed attempts, final source hashes and PDF hash recorded. No independent realistic parameter point, complete quantum model or new promotion is claimed.

Final PDF SHA-256: `{hash}`.
'''.format(hash=m['pdf_sha256']))
marker='(Results follow below; nothing above this line was edited after the run.)'
m['frozen_protocol_prefix_sha256']=hashlib.sha256(frozen.read_text(encoding='utf-8').split(marker)[0].encode()).hexdigest()
m['revision_note_sha256']=sha(ROOT/'MANUSCRIPT_UPDATE_2026-09-18.md')
path.write_text(json.dumps(m,indent=2),encoding='utf-8')
print('VISUAL_REVIEW_ALL_45_PAGES PASS')
print('CHANGED_EXISTING_TEX',len(m['intentional_changed_existing_sources']),'NEW_TEX',len(m['new_sources']))
print('FINAL_PDF_PAGES',m['page_count'],'SHA256',m['pdf_sha256'])
print('MANUSCRIPT_UPDATE_IX_COMPLETE')
