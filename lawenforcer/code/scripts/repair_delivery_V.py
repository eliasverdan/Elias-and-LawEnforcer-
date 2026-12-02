"""Delivery audit: exclude the active delivery log from its own manifest."""
from repair_model_V import *
B=json.loads((O/'repair_V_baseline.json').read_text(encoding='utf-8'))
mark='(Results follow below; nothing above this line was edited after the run.)'
note=ROOT/'RESULTS_2026-09-18_repair_V.md';content=note.read_text(encoding='utf-8-sig');prefix=content.split(mark)[0]+mark
assert hashlib.sha256(prefix.encode()).hexdigest()==B['frozen_prefix_sha256']
assert content.count(mark)==2
for name,digest in B['historical_files'].items():assert sha(name)==digest,name
old=json.loads((O/'core_proofs_II_source_hashes.json').read_text(encoding='utf-8-sig'))
for name,digest in old.items():assert sha(ROOT/'../archive/papers/reading_A'/name)==digest
pdfhash=json.loads((O/'core_proofs_II_delivery_manifest.json').read_text(encoding='utf-8-sig'))['pdf_sha256']
for name in [ROOT/"../archive/papers/reading_A/main.pdf",ROOT/'finite_geometry_reading_A_draft.pdf']:assert sha(name)==pdfhash
for fn,marker in [('repair_scalar_V_run2_output.txt','SCALAR_REPAIR_V_COMPLETED'),('repair_operators_V_run1_output.txt','OPERATOR_AUDIT_V_COMPLETED'),('repair_scale_V_run1_output.txt','SCALE_TEST_V_COMPLETED'),('repair_phase_V_run1_output.txt','PHASE_SELECTION_V_COMPLETED')]:
 text=(O/fn).read_text(encoding='utf-8-sig');assert marker in text and 'Traceback' not in text
assert 'AssertionError' in (O/'repair_scalar_V_run1_output.txt').read_text(encoding='utf-8-sig')
assert (O/'repair_model_V_run1_script.py').is_file()
S=json.loads((O/'repair_V_scalar.json').read_text(encoding='utf-8'))
C=json.loads((O/'repair_V_operators.json').read_text(encoding='utf-8'))
P=json.loads((O/'repair_V_phase_selection.json').read_text(encoding='utf-8'))
G=json.loads((O/'repair_V_scale.json').read_text(encoding='utf-8'))
assert S['full_exact_test_inertia']==[68,12,0] and S['BR_top_bH']==0
assert C['full_singlets_degrees0to4']==[1,0,7,0,46] and P['full_neutral_singlets_degrees0to4']==[1,0,5,0,26]
assert not G['main_eps01_simultaneous_screen_pass']
assert len(json.loads((O/'repair_V_real_scalar_generators.json').read_text(encoding='utf-8')))==21
for name in ['DYNAMICAL_REPAIR_2026-09-18.md','SUMMARY_2026-09-18_repair_V.md','RESULTS_2026-09-18_repair_V.md']:
 assert '\ufffd' not in (ROOT/name).read_text(encoding='utf-8-sig')
record=('\n\n### Delivery audit — repair_delivery_V.py\n\nPASS: frozen prefix unchanged; '
        +str(len(B['historical_files']))+' historical assets unchanged from the repair baseline. '
        +str(len(old))+' prior manuscript source hashes and both manuscript PDFs match the earlier core-proofs delivery. '
        'All four mathematical scripts completed with their final markers, the earlier audit-only interruption is preserved, '
        'and the restricted hierarchy failure remains FAIL. Full repair hashes are in results/repair_V_delivery_manifest.json. '
        'The active delivery log is deliberately excluded from its own manifest.\n')
with note.open('a',encoding='utf-8') as stream:stream.write(record)
files=[ROOT/'DYNAMICAL_REPAIR_2026-09-18.md',ROOT/'SUMMARY_2026-09-18_repair_V.md',note]
files+=list(pathlib.Path('.').glob('repair_*_V.py'))+list(O.glob('repair_V_*.json'))+list(O.glob('repair_V_*.npz'))
files+=list(O.glob('repair_*_V_run*_output.txt'))+[O/'repair_model_V_run1_script.py']
excluded={'repair_delivery_V_run1_output.txt','repair_V_delivery_manifest.json'}
files=[p for p in files if p.name not in excluded]
manifest={'frozen_prefix_sha256':B['frozen_prefix_sha256'],'historical_files_preserved':len(B['historical_files']),
 'prior_source_files_preserved':len(old),'both_prior_pdfs_unchanged':True,'classical_scalar_repair':'PASS',
 'restricted_eps01_hierarchy_repair':'FAIL','gauge_only_scalar_coefficient_counts':[7,46],
 'phase_selected_scalar_coefficient_counts':[5,26],'full_dimension_six_EFT_complete':False,'full_phenomenological_fit_complete':False,
 'active_delivery_log_excluded':True,'files':{str(p):sha(p) for p in sorted(set(files))}}
dump('repair_V_delivery_manifest.json',manifest)
print('FROZEN_PREFIX_UNCHANGED PASS')
print('HISTORICAL_ASSETS_UNCHANGED',len(B['historical_files']))
print('PRIOR_CORE_SOURCES_UNCHANGED',len(old),'PRIOR_PDFS_UNCHANGED',2)
print('HASHED_REPAIR_FILES',len(manifest['files']))
print('SCALAR_REPAIR PASS; RESTRICTED_HIERARCHY_REPAIR FAIL')
print('DELIVERY_AUDIT_V_PASS')
