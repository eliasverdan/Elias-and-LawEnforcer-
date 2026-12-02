"""Delivery checks for VI: preserve every previous audited asset and frozen prefix."""
from neutrinos_model_VI import *
B=json.loads((O/'neutrinos_VI_baseline.json').read_text(encoding='utf-8'))
for name,digest in B['historical_files'].items():assert sha(name)==digest,name
note=ROOT/'RESULTS_2026-09-18_neutrinos_VI.md';content=note.read_text(encoding='utf-8-sig');prefix=content.split(MARK)[0]+MARK
assert hashlib.sha256(prefix.encode()).hexdigest()==B['frozen_prefix_sha256']
assert content.count(MARK)==1
old=json.loads((O/'core_proofs_II_source_hashes.json').read_text(encoding='utf-8-sig'))
for name,digest in old.items():assert sha(ROOT/'../archive/papers/reading_A'/name)==digest,name
pdfhash=json.loads((O/'core_proofs_II_delivery_manifest.json').read_text(encoding='utf-8-sig'))['pdf_sha256']
for name in [ROOT/"../archive/papers/reading_A/main.pdf",ROOT/'finite_geometry_reading_A_draft.pdf']:assert sha(name)==pdfhash
for filename,marker in [('neutrinos_VI_run1_output.txt','NEUTRINOS_VI_COMPLETED'),('flavour_symmetry_VI_run1_output.txt','FLAVOUR_SYMMETRY_VI_COMPLETED')]:
 text=(O/filename).read_text(encoding='utf-8-sig');assert marker in text and 'Traceback' not in text
N=json.loads((O/'neutrinos_VI_results.json').read_text(encoding='utf-8'));S=json.loads((O/'neutrinos_VI_symmetry.json').read_text(encoding='utf-8'));K=json.loads((O/'neutrinos_VI_kaon.json').read_text(encoding='utf-8'))
assert N['N1_tree_construction_pass'] and S['N3_symmetry_algebra_pass']
assert not S['N3_full_family_protection_in_stated_class_pass'] and not K['N4_fixed_alignment_screen_pass']
assert all(not x['both_at_most_10'] for x in N['neutrino_CW'])
for filename in ['LOW_SCALE_NEUTRINOS_2026-09-18.md','SUMMARY_2026-09-18_neutrinos_VI.md','RESULTS_2026-09-18_neutrinos_VI.md']:
 assert '\ufffd' not in (ROOT/filename).read_text(encoding='utf-8-sig')
record='\n\n## D1 delivery audit — neutrinos_delivery_VI.py\n\nPASS: frozen prefix unchanged; '+str(len(B['historical_files']))+' historical audited files unchanged. All '+str(len(old))+' prior manuscript source hashes and both prior PDFs are unchanged. Both mathematical scripts completed on their first run. The failed physical tests are retained as failures. Complete hashes are in results/neutrinos_VI_delivery_manifest.json; the active delivery log is excluded from its own manifest.\n'
with note.open('a',encoding='utf-8') as stream:stream.write(record)
files=[note,ROOT/'LOW_SCALE_NEUTRINOS_2026-09-18.md',ROOT/'SUMMARY_2026-09-18_neutrinos_VI.md']
files+=list(pathlib.Path('.').glob('*VI.py'))+list(O.glob('neutrinos_VI*'))+list(O.glob('flavour_symmetry_VI*'))
excluded={'neutrinos_delivery_VI_run1_output.txt','neutrinos_VI_delivery_manifest.json'}
files=[p for p in files if p.is_file() and p.name not in excluded]
manifest={'frozen_prefix_sha256':B['frozen_prefix_sha256'],'historical_files_preserved':len(B['historical_files']),'prior_source_files_preserved':len(old),'both_prior_pdfs_unchanged':True,'N1_tree_construction':'PASS','N2_neutrino_hierarchy_diagnostic':'FAIL','N3_symmetry_algebra':'PASS','N3_full_family_protection_in_stated_class':'FAIL','N4_retained_alignment_kaon_screen':'FAIL','full_quantum_theory_completed':False,'active_delivery_log_excluded':True,'files':{str(p):sha(p) for p in sorted(set(files))}}
dump('neutrinos_VI_delivery_manifest.json',manifest)
print('FROZEN_PREFIX_UNCHANGED PASS');print('HISTORICAL_FILES_UNCHANGED',len(B['historical_files']));print('PRIOR_MANUSCRIPT_SOURCES_UNCHANGED',len(old));print('PRIOR_PDFS_UNCHANGED',2);print('HASHED_VI_FILES',len(manifest['files']));print('N1 PASS; N2 NEUTRINO_HIERARCHY FAIL; N3 ALGEBRA PASS; N3 FULL_FAMILY_PROTECTION FAIL; N4 KAON FAIL');print('DELIVERY_AUDIT_VI_PASS')
