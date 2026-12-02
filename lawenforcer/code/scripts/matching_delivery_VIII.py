"""Delivery audit of VIII; calculations and all historical records remain immutable."""
from matching_model_VIII import ROOT,O,MARK,json,pathlib,hashlib,sha,dump,np

def read(name):return json.loads((O/name).read_text(encoding='utf-8-sig'))
def frozen(content,count):return hashlib.sha256((MARK.join(content.split(MARK)[:count])+MARK).encode()).hexdigest()
base=read('matching_VIII_baseline.json')
for name,digest in base['historical_files'].items():assert sha(name)==digest,name
note=ROOT/'RESULTS_2026-09-18_matching_VIII.md';content=note.read_text(encoding='utf-8-sig')
assert content.count(MARK)==2
prefixes=[base['frozen_prefix_sha256'],read('matching_VIII_supplement_baseline.json')['frozen_through_second_marker_sha256']]
for n,digest in enumerate(prefixes,1):assert frozen(content,n)==digest,n
previous=(ROOT/'RESULTS_2026-09-18_flavour_VII.md').read_text(encoding='utf-8-sig')
oldprefix=[read('flavour_VII_baseline.json')['frozen_prefix_sha256'],read('flavour_VII_supplement_baseline.json')['frozen_through_second_marker_sha256'],read('flavour_VII_ward_baseline.json')['frozen_through_third_marker_sha256']]
for n,digest in enumerate(oldprefix,1):assert frozen(previous,n)==digest,n
sources=read('core_proofs_II_source_hashes.json')
for name,digest in sources.items():assert sha(ROOT/'../archive/papers/reading_A'/name)==digest,name
pdfhash=read('core_proofs_II_delivery_manifest.json')['pdf_sha256']
for name in [ROOT/"../archive/papers/reading_A/main.pdf",ROOT/'finite_geometry_reading_A_draft.pdf']:assert sha(name)==pdfhash,name
logs=[('matching_algebra_VIII_run1_output.txt','MATCHING_ALGEBRA_VIII_COMPLETED'),('matching_recheck_VIII_run1_output.txt','MATCHING_RECHECK_VIII_COMPLETED'),('neutral_doublet_VIII_run1_output.txt','NEUTRAL_DOUBLET_VIII_COMPLETED'),('neutral_spectrum_VIII_run2_output.txt','NEUTRAL_SPECTRUM_VIII_COMPLETED')]
for name,marker in logs:
    text=(O/name).read_text(encoding='utf-8-sig');assert marker in text and 'Traceback' not in text,name
failed=(O/'neutral_spectrum_VIII_run1_output.txt').read_text(encoding='utf-8-sig')
assert 'AssertionError' in failed
assert (O/'neutral_spectrum_VIII_run1_script.py').is_file()
assert 'shape error' in content and 'run 2' in content
A=read('matching_VIII_certificates.json');F=read('matching_VIII_flavour_summary.json');N=read('matching_VIII_neutral_doublet.json');S=read('matching_VIII_finite_w_neutral.json');P=read('matching_VIII_leading_log_probe.json')
assert A['M1_pass'] and A['M2_pass'] and A['M3_QCD_pass'] and A['M4_algebra_pass']
assert all(z=='0' or z==0 for z in A['fierz_raw_tensor_residuals'].values())
assert abs(F['identity_same_inputs_new_over_VII']-4)<1e-12
assert F['total_saved_cases']==77 and F['old_meson_accepted']==11
assert F['old_accepted_still_meson_pass']==F['old_accepted_still_conversion_pass']==0
assert not F['all_saved_cases_passing_stated_screens']
records=read('matching_VIII_flavour_records.json');perms=[z for z in records if z['key'].startswith('permutation_')]
# Independently check that the epsilon-.3 coefficient relaxation cannot rescue
# a permutation through a reporting shortcut: every permutation fails rates.
assert len(perms)==36 and all(z['max_combined_ratio']>1 for z in perms)
assert N['N1_degenerate_neutral_pair_pass'] and N['N2_charged_fermion_source_pass']
assert N['original_VI']['equal_mass_sum_norm_eV']==0
assert S['N3_pass'] and S['odd_inertia']==[1,2,0] and S['even_inertia']==[3,0,0]
assert float(S['eigen_residual'])<1e-70
assert not P['full_beta_or_two_loop_mass_prediction']
assert len(P['records'])==12
notes=[note,ROOT/'MATCHING_AND_STABILITY_2026-09-18.md',ROOT/'SUMMARY_2026-09-18_matching_VIII.md']
for path in notes:assert '\ufffd' not in path.read_text(encoding='utf-8-sig'),str(path)
# Intermediate matrix archives are finite, readable, and contain no object payloads.
archives=sorted(O.glob('matching_VIII*.npz'))
for path in archives:
    with np.load(path,allow_pickle=False) as archive:
        for key in archive.files:
            arr=archive[key]
            if np.issubdtype(arr.dtype,np.number):assert np.isfinite(arr).all(),(path,key)
assert '## D1 delivery audit' not in content
record=(f'\n\n## D1 delivery audit — matching_delivery_VIII.py\n\nPASS: {len(base["historical_files"])} historical files unchanged, both VIII frozen prefixes and all three VII frozen prefixes unchanged; {len(sources)} prior manuscript source files and both PDFs unchanged. All four calculation scripts have completed logs; the failed first neutral-spectrum run and its original script are retained with the documented assertion-shape correction. Saved mathematical outcomes match the notes. All {len(archives)} intermediate matrix archives are readable and finite. The delivery manifest records the new notes, scripts, outputs, preserved failed script and logs, excluding its own active output.\n')
with note.open('a',encoding='utf-8') as stream:stream.write(record)
files=notes+list(pathlib.Path('.').glob('*VIII.py'))+list(O.glob('*VIII*'))
exclude={'matching_VIII_delivery_manifest.json','matching_delivery_VIII_run1_output.txt'}
files=sorted({p for p in files if p.is_file() and p.name not in exclude})
manifest=dict(frozen_prefix_sha256=prefixes,historical_files_preserved=len(base['historical_files']),prior_VII_frozen_blocks_preserved=3,prior_source_files_preserved=len(sources),both_prior_pdfs_unchanged=True,successful_calculation_logs=4,failed_calculation_log_and_original_script_preserved=True,complete_viable_point_established=False,full_quantum_theory_completed=False,partial_leading_log_is_not_full_two_loop_prediction=True,active_delivery_log_excluded=True,files={str(p):sha(p) for p in files})
dump('matching_VIII_delivery_manifest.json',manifest)
print('HISTORICAL_FILES_UNCHANGED',len(base['historical_files']))
print('FROZEN_PREFIXES_UNCHANGED VIII',2,'VII',3)
print('PRIOR_SOURCE_FILES_UNCHANGED',len(sources),'PRIOR_PDFS_UNCHANGED',2)
print('SUCCESSFUL_CALCULATION_LOGS',4,'PRESERVED_FAILED_RUNS',1)
print('FINITE_MATRIX_ARCHIVES',len(archives),'HASHED_VIII_FILES',len(files))
print('SAVED_FLAVOUR_POINTS',77,'FORMER_ACCEPTED',11,'REVISED_MESON_SURVIVORS',0)
print('COMPLETE_VIABLE_POINT_ESTABLISHED',False)
print('DELIVERY_AUDIT_VIII_PASS')
