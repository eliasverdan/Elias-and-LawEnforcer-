"""Reproduce the new construction checks; do not relabel them physical closure."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LOGS = ROOT / 'tmp' / 'five_task_construction_2026-09-07'
JOBS = [
    ('determinants', 'CONTINUOUS_DETERMINANT_PROOF_2026-09-07.py', [],
     'CONTINUOUS_DETERMINANT_PROOF_2026-09-07_RESULT.json'),
    ('large_W', 'LARGE_W_ACTUAL_LIMIT_2026-09-07.py', [],
     'LARGE_W_ACTUAL_LIMIT_2026-09-07.json'),
    ('parity_flavour', 'PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07_CHECKS.py', ['--output'],
     'PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07_CHECKS.json'),
    ('scalar_gravity', 'REDUCED_SCALAR_GRAVITY_ACTION_2026-09-07.py', [],
     'REDUCED_SCALAR_GRAVITY_ACTION_2026-09-07.json'),
]


def run(job):
    name, script, args, output = job
    command = [sys.executable, str(HERE / script), *args]
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, encoding='utf-8')
    (LOGS / (name + '.stdout.txt')).write_text(result.stdout, encoding='utf-8')
    (LOGS / (name + '.stderr.txt')).write_text(result.stderr, encoding='utf-8')
    data = json.loads((HERE / output).read_text(encoding='utf-8')) if result.returncode == 0 else {}
    checks = data.get('checks', [])
    if isinstance(checks, dict):
        checks = list(checks.values())
    failed = [c for c in checks if isinstance(c, dict) and
              (c.get('passed') is False or c.get('ok') is False)]
    return dict(name=name, command=command, exit_code=result.returncode,
                output=output, finite_check_count=len(checks), failed_checks=failed,
                analytical_status=data.get('analytical_status', data.get('result', data.get('status', data.get('programme_status')))),
                integrated_limit_status=data.get('integrated_limit_status'),
                scope=data.get('scope'),
                log_directory=str(LOGS.relative_to(ROOT)))


def main():
    LOGS.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as executor:
        results = list(executor.map(run, JOBS))
    files = [p for p in HERE.glob('*2026-09-07*') if any(p.name.startswith(stem) for stem in
             ['CONTINUOUS_DETERMINANT_PROOF_', 'LARGE_W_ACTUAL_LIMIT_',
              'PHYSICAL_CP_FLAVOUR_COMPLETION_', 'OPERATOR_UNITS_MATCHING_CONVENTION_',
              'REDUCED_SCALAR_GRAVITY_ACTION_', 'FIVE_TASK_CONSTRUCTION_']) and
             p.name != 'FIVE_TASK_CONSTRUCTION_VALIDATION_2026-09-07.json']
    files += [ROOT / '../record/README_working_repository.md', ROOT / 'canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md']
    hashes = {str(p.relative_to(ROOT)).replace('\\', '/'):
              hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
    passed = all(r['exit_code'] == 0 and not r['failed_checks'] for r in results)
    report = dict(status='PASS' if passed else 'FAIL',
                  generated_at=datetime.now(timezone.utc).isoformat(),
                  results=results, hashes=hashes,
                  verification_scope='Reproducibility and finite algebraic transcription checks accompany separately written analytical proofs.',
                  physical_parent_operator_constructed=False,
                  quantum_strong_CP_closed=False,
                  unique_flavour_selector_derived=False,
                  complete_physical_scalar_gravity_action_computed=False,
                  frozen_publication_PDFs_replaced=False)
    path = HERE / 'FIVE_TASK_CONSTRUCTION_VALIDATION_2026-09-07.json'
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n', encoding='utf-8')
    print(json.dumps(dict(status=report['status'], results=results,
                          manifest=str(path), hashed_files=len(hashes)), indent=2))
    raise SystemExit(0 if passed else 1)


if __name__ == '__main__':
    main()
