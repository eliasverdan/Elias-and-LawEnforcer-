"""Reproduce this continuation's checks and pin their precise, limited scope."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LOGS = ROOT / 'tmp' / 'continued_construction_2026-09-07'
JOBS = [
    ('angular', 'ANGULAR_DERIVATIVE_CONTROL_2026-09-07.py',
     'ANGULAR_DERIVATIVE_CONTROL_2026-09-07_RESULT.json', None, 6),
    ('other_sectors', 'OTHER_SECTOR_CONTROL_2026-09-07.py',
     'OTHER_SECTOR_CONTROL_2026-09-07.json', 21, None),
    ('protected_phase', 'PROTECTED_PHASE_MATCHING_2026-09-07_CHECKS.py',
     'PROTECTED_PHASE_MATCHING_2026-09-07_CHECKS.json', 21, None),
    ('operator_trace', 'COMMON_OPERATOR_AND_TRACE_CHECKS_2026-09-07.py',
     'COMMON_OPERATOR_AND_TRACE_CHECKS_2026-09-07.json', 15, None),
]
STEMS = ('ANGULAR_DERIVATIVE_CONTROL_', 'OTHER_SECTOR_CONTROL_',
         'PROTECTED_PHASE_MATCHING_', 'COMMON_GRAPH_OPERATOR_DOMAIN_',
         'COMMON_GRAPH_SPECTRAL_IDENTIFICATION_', 'EXACT_WILSON_GRAVITY_TRACE_',
         'COMMON_OPERATOR_AND_TRACE_CHECKS_', 'CONTINUED_CONSTRUCTION_')


def run(job):
    name, script, output, expected_checks, expected_rows = job
    command = [sys.executable, str(HERE / script)]
    completed = subprocess.run(command, cwd=ROOT, capture_output=True,
                               text=True, encoding='utf-8', timeout=300)
    (LOGS / f'{name}.stdout.txt').write_text(completed.stdout, encoding='utf-8')
    (LOGS / f'{name}.stderr.txt').write_text(completed.stderr, encoding='utf-8')
    data = json.loads((HERE / output).read_text(encoding='utf-8')) if completed.returncode == 0 else {}
    checks = data.get('checks', data.get('results', []))
    if isinstance(checks, dict):
        checks = list(checks.values())
    failed = [c for c in checks if isinstance(c, dict)
              and (c.get('passed') is False or c.get('ok') is False)]
    rows = (data.get('diagnostics') or {}).get('rows', [])
    count_ok = (expected_checks is None or len(checks) == expected_checks)
    count_ok = count_ok and (expected_rows is None or len(rows) == expected_rows)
    return dict(name=name, exit_code=completed.returncode,
                passed=completed.returncode == 0 and not failed and count_ok,
                output=output, named_check_count=len(checks), diagnostic_case_count=len(rows),
                expected_counts_met=count_ok, failed_checks=failed,
                reported_status=data.get('result', data.get('status')),
                scope=data.get('scope', data.get('not_certified')),
                log_directory=str(LOGS.relative_to(ROOT)))


def main():
    LOGS.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as executor:
        results = list(executor.map(run, JOBS))
    manifest = HERE / 'CONTINUED_CONSTRUCTION_VALIDATION_2026-09-07.json'
    files = [p for p in HERE.glob('*2026-09-07*')
             if p.name.startswith(STEMS) and p != manifest and p.is_file()]
    files += [ROOT / '../record/README_working_repository.md', ROOT / 'canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md']
    hashes = {str(p.relative_to(ROOT)).replace('\\', '/'):
              hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
    passed = all(r['passed'] for r in results)
    report = dict(status='PASS' if passed else 'FAIL',
                  generated_at=datetime.now(timezone.utc).isoformat(),
                  results=results, hashes=hashes,
                  verification_scope='Finite checks and source integrity accompany independent analytical derivations; samples do not prove continuous bounds.',
                  charged_local_self_adjoint_graph_constructed=True,
                  full_neutral_Card_spectral_identification_proved=False,
                  metric_fibre_to_graph_bridge_derived=False,
                  exact_PQ_protection_is_added_EFT_assumption=True,
                  global_original_Pfaffian_phase_fixed=False,
                  varying_background_residue_computed=False,
                  unique_flavour_selector_derived=False,
                  full_physical_scalar_gravity_action_computed=False,
                  frozen_publication_PDFs_replaced=False)
    manifest.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(json.dumps(dict(status=report['status'], results=results,
                          manifest=str(manifest), hashed_files=len(hashes)), indent=2))
    raise SystemExit(0 if passed else 1)


if __name__ == '__main__':
    main()
