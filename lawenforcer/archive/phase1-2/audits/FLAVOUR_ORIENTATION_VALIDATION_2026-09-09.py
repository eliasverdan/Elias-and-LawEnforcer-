"""Validate current orientation evidence and historical preservation.

Default checks existing results and hashes. --rerun independently reproduces
the four scientific checkers before validating the assembled record.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TARGET = HERE/'FLAVOUR_ORIENTATION_VALIDATION_2026-09-09.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((HERE/name).read_text(encoding='utf-8'))


def main():
    stems = ['DETERMINANT', 'LOCAL_POTENTIAL', 'COMPETITION_REVIEW', 'SELECTION']
    runs = []
    for stem in stems:
        script = f'FLAVOUR_ORIENTATION_{stem}_2026-09-09_CHECKS.py'
        result = f'FLAVOUR_ORIENTATION_{stem}_2026-09-09_RESULT.json'
        if '--rerun' in sys.argv:
            run = subprocess.run([sys.executable, str(HERE/script)], cwd=ROOT,
                                 capture_output=True, text=True, encoding='utf-8', errors='replace')
            if run.returncode:
                raise RuntimeError(f'{script}\n{run.stdout}\n{run.stderr}')
        data = read(result)
        runs.append(dict(script=script, result=result, count=len(data['checks']), all_pass=all(data['checks'].values())))
    frozen = {
        'audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json': 'b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65',
        'audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json': '453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85',
        'benchmarks/classical_reference/radion_messenger.py': '98e6dadb9cdc7d47a7b347c2e8453cecc5c6838832e174c8cf4cb05127c7ec3a',
        'benchmarks/classical_reference/radion_messenger_input.json': '8a5a45ae3089a63f30f3ad46c3bd1e3d5dca00e3ede1f899662be4f075468fa8',
        'benchmarks/classical_reference/radion_messenger_result.json': '1a989e0e75d54a73708c0485aa06dfe4ff754999ab47b746650fce88cb29205f',
    }
    for name in ['QUANTUM_CONSTRUCTION_VALIDATION_2026-09-08.json',
                 'PREDICTION_DELIVERABLE_VALIDATION_2026-09-08.json',
                 'FLAVOUR_RESTRICTION_VALIDATION_2026-09-08.json',
                 'FLAVOUR_LOCALITY_VALIDATION_2026-09-09.json']:
        frozen.update({p: h for p, h in read(name)['artifact_sha256'].items() if p != 'canon/PROGRAMME_STATUS_2026-09-07.md'})
    amendment = read('FLAVOUR_PRIOR_PROSE_AMENDMENT_2026-09-08.json')
    frozen[amendment['path']] = amendment['current_sha256']
    build = json.loads((ROOT/'paper/MONOLITH_QUANTUM_CONSTRUCTION_BUILD_2026-09-08.json').read_text())
    frozen['paper/sm_from_lorentzian_metrics_standalone_clean.tex'] = build['source_sha256']
    for p in ['paper/sm_from_lorentzian_metrics_standalone_clean.pdf', 'output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf']:
        frozen[p] = build['pdf_sha256']
    preservation = {p: (ROOT/p).exists() and sha(ROOT/p) == h for p, h in frozen.items()}
    selected = read('FLAVOUR_ORIENTATION_SELECTION_2026-09-09_RESULT.json')
    old_det = read('FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09_RESULT.json')
    single = read('FLAVOUR_ORIENTATION_SINGLE_SECTOR_DIAGNOSTIC_2026-09-09.json')
    missing = []
    for note in HERE.glob('FLAVOUR_ORIENTATION*_2026-09-09*.md'):
        for link in re.findall(r'\]\(([^)]+)\)', note.read_text(encoding='utf-8')):
            link = link.strip('<>')
            if link.startswith(('http:', 'https:', '#')):
                continue
            if not (note.parent/link.split('#')[0]).resolve().exists():
                missing.append(dict(note=note.name, link=link))
    final_review = HERE/'FLAVOUR_ORIENTATION_FINAL_REVIEW_2026-09-09.md'
    checks = {
        'all_four_scientific_results_pass': all(run['all_pass'] for run in runs),
        'historical_inputs_notes_code_and_papers_preserved': all(preservation.values()),
        'registered_seven_sector_candidate_matches_result': selected['registration_sha256'] == sha(HERE/'FLAVOUR_ORIENTATION_CANDIDATE_2026-09-09.json'),
        'previous_locality_candidate_remains_unchanged': old_det['registration_sha256'] == sha(HERE/'FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json'),
        'single_sector_registration_preserved': single['registration_sha256'] == sha(HERE/'FLAVOUR_ORIENTATION_SINGLE_SECTOR_REGISTRATION_2026-09-09.json'),
        'single_sector_source_preserved': single['source_sha256'] == sha(HERE/'FLAVOUR_ORIENTATION_SINGLE_SECTOR_SOURCE_2026-09-09.txt'),
        'selected_source_hash_current': selected['source_sha256'] == sha(HERE/'FLAVOUR_ORIENTATION_SELECTION_2026-09-09_CHECKS.py'),
        'determinant_source_hash_current': old_det['source_sha256'] == sha(HERE/'FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09_CHECKS.py'),
        'full_complex_orbit_positive_normals': selected['checks']['seven_other_orbit_directions_positive'],
        'both_selected_overlaps_nonzero': selected['checks']['both_occupied_overlaps_nonzero'],
        'all_local_markdown_links_exist': not missing,
        'independent_final_review_accepted': final_review.exists() and 'Verdict: accepted within its stated reduced-model scope.' in final_review.read_text(encoding='utf-8'),
        'programme_status_records_new_branch': 'FLAVOUR_ORIENTATION_RESULTS_2026-09-09.md' in (ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md').read_text(encoding='utf-8'),
        'no_full_quantum_or_mass_claim': not selected['claims']['selected_full_312_scalar_vacuum'] and not selected['claims']['physical_second_mass_computed'] and not selected['claims']['anomaly_free_quantum_symmetry_established'],
    }
    paths = sorted(HERE.glob('FLAVOUR_ORIENTATION*2026-09-09*'))+[ROOT/'canon/PROGRAMME_STATUS_2026-09-07.md']
    out = dict(status='PASS_SELECTED_ANGULAR_BRANCH__COUPLED_QUANTUM_VACUUM_OPEN' if all(checks.values()) else 'FAIL',
               generated_utc=datetime.now(timezone.utc).isoformat(), checks=checks, runs=runs,
               scientific_control_count=sum(run['count'] for run in runs),
               reran_scientific_checks='--rerun' in sys.argv,
               historical_preservation=preservation, missing_links=missing,
               artifact_sha256={p.relative_to(ROOT).as_posix(): sha(p) for p in paths if p.is_file() and p != TARGET},
               scope=selected['claims'], new_numbered_gate=False, release_published=False)
    TARGET.write_text(json.dumps(out, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(dict(status=out['status'], checks=checks, scientific_control_count=out['scientific_control_count'],
                         historical_artifact_count=len(preservation), changed_historical_files=[p for p, ok in preservation.items() if not ok],
                         missing_links=missing), indent=2))
    assert all(checks.values()), checks


if __name__ == '__main__':
    main()
