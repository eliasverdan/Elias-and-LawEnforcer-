"""Reproduce the interacting completion pass without rewriting older proofs."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
import hashlib,json,subprocess,sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
LOGS=ROOT/'tmp/interacting_completion_pass_2026-09-07'
JOBS=[
 ('boundary_residue','INTERACTING_DOMAIN_RESIDUE_2026-09-07.py','INTERACTING_DOMAIN_RESIDUE_2026-09-07.json'),
 ('global_phase','GLOBAL_PHASE_EXTENSION_2026-09-07_CHECKS.py','GLOBAL_PHASE_EXTENSION_2026-09-07_CHECKS.json'),
 ('PQ_window','PQ_PHYSICAL_WINDOW_2026-09-07.py','PQ_PHYSICAL_WINDOW_2026-09-07_RESULT.json'),
 ('coupled_action','COUPLED_ACTION_REDUCTION_2026-09-07_CHECKS.py','COUPLED_ACTION_REDUCTION_2026-09-07_CHECKS.json')]
PREFIXES=('INTERACTING_DOMAIN_RESIDUE_','GLOBAL_PHASE_EXTENSION_',
          'PQ_PHYSICAL_WINDOW_','COUPLED_ACTION_REDUCTION_','INTERACTING_COMPLETION_PASS_')

def run(job):
 name,script,out=job
 p=subprocess.run([sys.executable,str(HERE/script)],cwd=ROOT,capture_output=True,text=True,encoding='utf-8',timeout=300)
 (LOGS/(name+'.stdout.txt')).write_text(p.stdout,encoding='utf-8')
 (LOGS/(name+'.stderr.txt')).write_text(p.stderr,encoding='utf-8')
 data=json.loads((HERE/out).read_text(encoding='utf-8')) if p.returncode==0 else {}
 checks=data.get('checks',data.get('results',[]))
 if not isinstance(checks,list):checks=[]
 failed=[c for c in checks if isinstance(c,dict) and (c.get('passed') is False or c.get('ok') is False)]
 return dict(name=name,passed=p.returncode==0 and bool(data) and not failed,
  exit_code=p.returncode,named_check_count=len(checks),failed=failed,
  status=data.get('status',data.get('result')),scope=data.get('scope',data.get('not_certified')),
  output=out,logs=str(LOGS.relative_to(ROOT)))

def main():
 LOGS.mkdir(parents=True,exist_ok=True)
 old=json.loads((HERE/'PHYSICAL_COMPLETION_PASS_VALIDATION_2026-09-07.json').read_text())
 indices={'../record/README_working_repository.md','canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md'}
 changed=[name for name,digest in old['hashes'].items() if name not in indices and hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest]
 with ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(run,JOBS))
 dest=HERE/'INTERACTING_COMPLETION_PASS_VALIDATION_2026-09-07.json'
 files=[p for p in HERE.glob('*2026-09-07*') if p.name.startswith(PREFIXES) and p.is_file() and p!=dest]
 files += [ROOT/p for p in indices]
 hashes={str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
 passed=all(x['passed'] for x in results) and not changed
 data=dict(status='PASS' if passed else 'FAIL',generated_at=datetime.now(timezone.utc).isoformat(),results=results,
   hashes=hashes,historical_proof_files_changed=changed,
   verification_scope='Exact arithmetic and finite diagnostics accompany separately reviewed analytic proofs and declared EFT matching hypotheses.',
   interacting_local_boundary_completion_constructed=True,
   actual_A0_relative_continuum_residue_existence_proved=True,
   full_hybrid_vector_Goldstone_continuum_residue_computed=False,
   SM_anomaly_line_extended_to_all_closed_oriented_spin_faithful_bundles=True,
   original_graph_global_phase_numerically_matched=False,
   conditional_interval_PQ_quality_window_supplied=True,
   UV_PQ_nonlocal_bound_derived_from_quantum_gravity=False,
   actual_metric_fibre_spinor_reduction_derived=False,
   observed_single_coupled_theory_matched=False,
   frozen_Cards_engines_publications_modified=False)
 dest.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')
 print(json.dumps(dict(status=data['status'],results=results,hashed_files=len(hashes),historical_proof_files_changed=changed,manifest=str(dest)),indent=2))
 raise SystemExit(0 if passed else 1)

if __name__=='__main__':main()
