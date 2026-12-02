"""Audit VII's saved results, preregistrations, and preservation of prior work."""
from flavour_model_VII import ROOT, O, MARK, json, pathlib, hashlib, sha, dump


def read(name):
    return json.loads((O / name).read_text(encoding='utf-8-sig'))


baseline = read('flavour_VII_baseline.json')
for name, digest in baseline['historical_files'].items():
    assert sha(name) == digest, name
note = ROOT / 'RESULTS_2026-09-18_flavour_VII.md'
content = note.read_text(encoding='utf-8-sig')
assert content.count(MARK) == 3
prefixes = [
    baseline['frozen_prefix_sha256'],
    read('flavour_VII_supplement_baseline.json')['frozen_through_second_marker_sha256'],
    read('flavour_VII_ward_baseline.json')['frozen_through_third_marker_sha256'],
]
for count, digest in enumerate(prefixes, 1):
    prefix = MARK.join(content.split(MARK)[:count]) + MARK
    assert hashlib.sha256(prefix.encode('utf-8')).hexdigest() == digest, count
old = read('core_proofs_II_source_hashes.json')
for name, digest in old.items():
    assert sha(ROOT / '../archive/papers/reading_A' / name) == digest, name
pdfhash = read('core_proofs_II_delivery_manifest.json')['pdf_sha256']
for path in [ROOT / "../archive/papers/reading_A/main.pdf", ROOT / 'finite_geometry_reading_A_draft.pdf']:
    assert sha(path) == pdfhash, str(path)
logs = [
    ('flavour_permutations_VII_run1_output.txt', 'FLAVOUR_PERMUTATIONS_VII_COMPLETED'),
    ('flavour_search_VII_run1_output.txt', 'FLAVOUR_SEARCH_VII_COMPLETED'),
    ('flavour_quantum_VII_run1_output.txt', 'FLAVOUR_QUANTUM_VII_COMPLETED'),
    ('conversion_initial_VII_run1_output.txt', 'CONVERSION_INITIAL_VII_COMPLETED'),
    ('conversion_joint_VII_run1_output.txt', 'CONVERSION_JOINT_VII_COMPLETED'),
    ('flavour_ward_VII_run1_output.txt', 'WARD_AUDIT_VII_COMPLETED'),
]
for name, marker in logs:
    text = (O / name).read_text(encoding='utf-8-sig')
    assert marker in text and 'Traceback' not in text, name
P = read('flavour_VII_permutation_summary.json')
S = read('flavour_VII_search_summary.json')
N = read('flavour_VII_neutrino_loop.json')
Q = read('flavour_VII_spurions.json')
C = read('flavour_VII_conversion_initial_summary.json')
J = read('flavour_VII_joint_summary.json')
A = read('flavour_VII_analytic_cancellation.json')
W = read('flavour_VII_ward_audit.json')
assert P['number_of_pairs'] == 36 and P['kaon_zero_pairs'] == 12
assert P['rate_only_accepted_pairs'] == 0
assert len(S['0.1']['accepted']) == 5 and len(S['0.3']['accepted']) == 6
assert N['F3_pass'] and 0 < float(N['coefficient_total']) < .1
assert float(N['proportionality_relative_residual']) < 1e-60
assert float(N['symmetry_limit_loop_norm_GeV']) == 0
assert Q['F4_algebra_pass'] and Q['left_commutant_rank'] == 8
assert not Q['exact_family_symmetry_repaired_by_lepton_rotations']
assert C['number_of_endpoints'] == 24 and C['initial_meson_accepted'] == 11
assert C['conversion_accepted_among_them'] == 0
assert C['minimum_conversion_ratio_among_initial_accepted'] > 7e8
assert C['identity_conversion'] == 0 and C['w_scaling_ratio'] == .0625
assert all(not x['accepted'] and x['coupling_feasible_endpoints'] == 0 for x in J.values())
assert A['F7_algebra_pass'] and not A['F7_conversion_screen_pass']
assert W['F8_pass'] and W['symbolic_residual'] == '0'
assert W['equal_mass_scalar_term'] == '0'
notes = [note, ROOT / 'FLAVOUR_AND_LOOPS_2026-09-18.md', ROOT / 'SUMMARY_2026-09-18_flavour_VII.md']
for path in notes:
    assert '\ufffd' not in path.read_text(encoding='utf-8-sig'), str(path)
assert '## D1 delivery audit' not in content, 'Audit already appended; do not duplicate it.'
record = (
    '\n\n## D1 delivery audit — flavour_delivery_VII.py\n\n'
    f'PASS: all three frozen prefixes unchanged; {len(baseline["historical_files"])} historical audited files unchanged. '
    f'All {len(old)} prior manuscript source hashes and both prior PDFs are unchanged. '
    'All six calculation scripts completed on their first run. Saved summaries agree with the reported outcomes. '
    'The failed conversion screens, unsuccessful bounded searches and amplitude limitation remain explicit. '
    'An initial PowerShell command assembling the delivery script was rejected at parse time for duplicate case-insensitive dictionary keys, before any file writes; it was corrected before the first Python audit run. '
    'Complete VII hashes are in results/flavour_VII_delivery_manifest.json; the active delivery log is excluded from its own manifest.\n'
)
with note.open('a', encoding='utf-8') as stream:
    stream.write(record)
files = notes + list(pathlib.Path('.').glob('*VII.py')) + list(O.glob('flavour_VII*'))
files += [O / name for name, marker in logs]
excluded = {'flavour_delivery_VII_run1_output.txt', 'flavour_VII_delivery_manifest.json'}
files = sorted({p for p in files if p.is_file() and p.name not in excluded})
manifest = {
    'frozen_prefix_sha256': prefixes,
    'historical_files_preserved': len(baseline['historical_files']),
    'prior_source_files_preserved': len(old),
    'both_prior_pdfs_unchanged': True,
    'six_calculation_logs_completed': True,
    'initial_meson_screen_accepted_endpoints': 11,
    'initial_accepted_endpoints_passing_conversion': 0,
    'joint_search_accepted_endpoints': 0,
    'F3_finite_subsystem_neutrino_loop': 'PASS',
    'F4_exact_family_symmetry_obstruction': 'PASS in the stated class',
    'F8_unequal_mass_amplitude_audit': 'PASS; initial meson prescription limited',
    'complete_viable_parameter_point_established': False,
    'full_quantum_theory_completed': False,
    'active_delivery_log_excluded': True,
    'files': {str(p): sha(p) for p in files},
}
dump('flavour_VII_delivery_manifest.json', manifest)
print('FROZEN_PREFIXES_UNCHANGED', len(prefixes))
print('HISTORICAL_FILES_UNCHANGED', len(baseline['historical_files']))
print('PRIOR_MANUSCRIPT_SOURCES_UNCHANGED', len(old))
print('PRIOR_PDFS_UNCHANGED', 2)
print('CALCULATION_LOGS_COMPLETED', len(logs))
print('HASHED_VII_FILES', len(files))
print('INITIAL_MESON_ACCEPTED', 11, 'CONVERSION_SURVIVORS', 0, 'JOINT_ACCEPTED', 0)
print('FINITE_H_Z_NEUTRINO_FRACTION', float(N['coefficient_total']))
print('COMPLETE_VIABLE_POINT_ESTABLISHED', False)
print('DELIVERY_AUDIT_VII_PASS')
