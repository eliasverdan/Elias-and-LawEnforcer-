"""Delivery integrity for research IV; no new physical fit or inference."""
from benchmark_model_IV import *
B=json.loads((O/'benchmark_IV_baseline.json').read_text(encoding='utf-8'))
marker='(Results follow below; nothing above this line was edited after the run.)'
note=ROOT/'RESULTS_2026-09-18_benchmark_IV.md'
content=note.read_text(encoding='utf-8-sig')
prefix=content.split(marker)[0]+marker
assert hashlib.sha256(prefix.encode()).hexdigest()==B['frozen_prefix_sha256']
assert content.count(marker)==3
for name,digest in B['historical_files'].items():assert sha(name)==digest,name
old=json.loads((O/'core_proofs_II_source_hashes.json').read_text(encoding='utf-8-sig'))
for name,digest in old.items():assert sha(ROOT/'../archive/papers/reading_A'/name)==digest,name
pdfold=json.loads((O/'core_proofs_II_delivery_manifest.json').read_text(encoding='utf-8-sig'))['pdf_sha256']
for p in [ROOT/"../archive/papers/reading_A/main.pdf",ROOT/'finite_geometry_reading_A_draft.pdf']:
 assert sha(p)==pdfold,str(p)
# Required final output markers distinguish saved physical FAILs from truncated executions.
for fn,ending in [('benchmark_tree_IV_run1_output.txt','TREE_SCRIPT_COMPLETED'),('benchmark_loops_IV_run1_output.txt','LOOP_SCRIPT_COMPLETED'),('benchmark_hierarchy_IV_run2_output.txt','B1a FINITE_HIERARCHY_CHECK PASS')]:
 t=(O/fn).read_text(encoding='utf-8-sig');assert ending in t and 'Traceback' not in t,fn
assert 'AssertionError' in (O/'benchmark_hierarchy_IV_run1_output.txt').read_text(encoding='utf-8-sig')
assert (O/'benchmark_hierarchy_IV_run1_script.py').is_file()
T=json.loads((O/'benchmark_IV_tree.json').read_text(encoding='utf-8'))
Q=json.loads((O/'benchmark_IV_loops.json').read_text(encoding='utf-8'))
assert T['tree_coefficient_screen_pass'] and not T['collider_screen_pass']
assert not Q['restricted_potential_closed_under_gauge_loops'] and not Q['no_large_cancellation_screen_pass']
assert np.load(O/'benchmark_IV_flavour.npz')['MR'].shape==(3,3)
assert np.load(O/'benchmark_IV_gauge_matrices.npz')['MH_over_w2'].shape==(21,21)
assert np.load(O/'benchmark_IV_gauge_matrices.npz')['Casimir_Gram'].shape==(72,72)
for p in [ROOT/'BENCHMARK_AND_QUANTUM_2026-09-18.md',ROOT/'SUMMARY_2026-09-18_benchmark_IV.md',note]:
 t=p.read_text(encoding='utf-8-sig');assert '\ufffd' not in t
# Append only below all frozen blocks, then hash the final delivered notes.
record=('\n\n### Delivery audit — benchmark_delivery_IV.py\n\n'
        'PASS: original frozen prefix unchanged (SHA256 '+B['frozen_prefix_sha256']+'). '
        +str(len(B['historical_files']))+' historical assets unchanged against the pre-run baseline; '
        +str(len(old))+' manuscript sources and both delivered/current manuscript PDFs match the prior core-proofs hashes. '
        'All three mathematical scripts have complete successful final logs; the supplementary first-run assertion failure and pre-fix script are preserved. '
        'Physical collider, restricted-potential closure and no-large-cancellation failures are retained as FAIL. '
        'Final file hashes are in results/benchmark_IV_delivery_manifest.json.\n')
with note.open('a',encoding='utf-8') as stream:stream.write(record)
files=[ROOT/'BENCHMARK_AND_QUANTUM_2026-09-18.md',ROOT/'SUMMARY_2026-09-18_benchmark_IV.md',note]
files+=list(pathlib.Path('.').glob('benchmark_*_IV.py'))
files+=list(O.glob('benchmark_IV_*.json'))+list(O.glob('benchmark_IV_*.npz'))
files+=list(O.glob('benchmark_*_IV_run*_output.txt'))+[O/'benchmark_hierarchy_IV_run1_script.py']
files=[p for p in files if p.name!='benchmark_IV_delivery_manifest.json']
manifest={'frozen_prefix_unchanged':True,'historical_assets_unchanged':len(B['historical_files']),
 'core_manuscript_sources_unchanged':len(old),'both_manuscript_pdfs_unchanged':True,
 'tree_matching_screen':'PASS','collider_screen':'FAIL','restricted_potential_loop_closure':'FAIL',
 'no_large_cancellation_screen':'FAIL','hierarchy_check':'PASS after structural-equality assertion fix',
 'full_flavour_RGE_fit':False,'complete_one_loop_potential':False,
 'files':{str(p):sha(p) for p in sorted(set(files))}}
dump('benchmark_IV_delivery_manifest.json',manifest)
print('FROZEN_PREFIX_UNCHANGED PASS')
print('HISTORICAL_ASSETS_UNCHANGED',len(B['historical_files']))
print('PRIOR_CORE_SOURCES_UNCHANGED',len(old),'PRIOR_PDFS_UNCHANGED',2)
print('DELIVERED_HASHED_FILES',len(manifest['files']))
print('PHYSICAL_FAILURES_RETAINED collider, potential closure, hierarchy')
print('DELIVERY_AUDIT_PASS')
