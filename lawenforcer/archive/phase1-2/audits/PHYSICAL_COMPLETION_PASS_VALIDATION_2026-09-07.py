"""Reproduce the physical-completion pass and verify its historical inputs."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib, json
from pathlib import Path
import subprocess, sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
LOGS=ROOT/'tmp/physical_completion_pass_2026-09-07'
JOBS=[
    ('neutral','NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.py','NEUTRAL_DOMAIN_COMPLETION_2026-09-07_CHECKS.json'),
    ('residue','VARYING_BACKGROUND_RESIDUE_2026-09-07.py','VARYING_BACKGROUND_RESIDUE_2026-09-07.json'),
    ('PQ_flavour','PQ_QUALITY_FLAVOUR_SELECTION_2026-09-07.py','PQ_QUALITY_FLAVOUR_SELECTION_2026-09-07_RESULT.json'),
    ('matching_gravity','PHYSICAL_MATCHING_GRAVITY_CHECKS_2026-09-07.py','PHYSICAL_MATCHING_GRAVITY_CHECKS_2026-09-07.json')]
STEMS=('NEUTRAL_DOMAIN_COMPLETION_','VARYING_BACKGROUND_RESIDUE_',
       'PQ_QUALITY_FLAVOUR_SELECTION_','METRIC_GRAPH_MATCHING_',
       'BOSON_SCALAR_GRAVITY_TRACE_','PHYSICAL_MATCHING_GRAVITY_CHECKS_',
       'PHYSICAL_COMPLETION_PASS_')

def run(job):
    name,script,output=job
    command=[sys.executable,str(HERE/script)]
    proc=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,encoding='utf-8',timeout=300)
    (LOGS/f'{name}.stdout.txt').write_text(proc.stdout,encoding='utf-8')
    (LOGS/f'{name}.stderr.txt').write_text(proc.stderr,encoding='utf-8')
    data=json.loads((HERE/output).read_text(encoding='utf-8')) if proc.returncode==0 else {}
    checks=data.get('checks',data.get('results',[]))
    failed=[c for c in checks if isinstance(c,dict) and (c.get('ok') is False or c.get('passed') is False)]
    return dict(name=name,passed=proc.returncode==0 and bool(data) and not failed,
                exit_code=proc.returncode,named_check_count=len(checks),failed=failed,
                status=data.get('result',data.get('status')),scope=data.get('scope',data.get('not_certified')),
                output=output,log_directory=str(LOGS.relative_to(ROOT)),
                proof_assertion_summary={k:data[k] for k in ('old_spectrum_no_go','global_check') if k in data})

def main():
    LOGS.mkdir(parents=True,exist_ok=True)
    # The previous dated proof layer is an immutable input. Only current index
    # documents are authorized to acquire successor links/corrections this pass.
    previous=json.loads((HERE/'CONTINUED_CONSTRUCTION_VALIDATION_2026-09-07.json').read_text())
    mutable_indices={'../record/README_working_repository.md','canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md'}
    historical_changed=[name for name,digest in previous['hashes'].items()
        if name not in mutable_indices and hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest]
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(run,JOBS))
    path=HERE/'PHYSICAL_COMPLETION_PASS_VALIDATION_2026-09-07.json'
    files=[p for p in HERE.glob('*2026-09-07*') if p.name.startswith(STEMS) and p.is_file() and p!=path]
    files += [ROOT/'../record/README_working_repository.md',ROOT/'canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md']
    hashes={str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
    passed=all(r['passed'] for r in results) and not historical_changed
    result=dict(status='PASS' if passed else 'FAIL',generated_at=datetime.now(timezone.utc).isoformat(),
        results=results,historical_proof_files_changed=historical_changed,hashes=hashes,
        verification_scope='Reproducible finite checks and exact arithmetic assertions accompany separately reviewed analytic proofs.',
        finite_length_neutral_spectral_magnitude_identification_proved=True,
        arbitrary_quotient_Pin_Pfaffian_phase_solved=False,
        actual_continuum_physical_residue_computed=False,
        actual_metric_fibre_graph_reduction_derived=False,
        supplied_gauged_PQ_EFT_is_a_new_physical_input=True,
        observed_PQ_quality_and_running_matched=False,
        unique_flavour_coefficients_derived=False,
        complete_physical_scalar_gravity_action_selected=False,
        frozen_Cards_engines_publications_modified=False)
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps(dict(status=result['status'],results=results,historical_proof_files_changed=historical_changed,
                         manifest=str(path),hashed_files=len(hashes)),indent=2))
    raise SystemExit(0 if passed else 1)

if __name__=='__main__':main()
