"""Reproduce the four successor suites and pin all earlier proof artifacts."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
import hashlib,json,subprocess,sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
LOGS=ROOT/'tmp/common_action_uv_pass_2026-09-07'
JOBS=[
 ('hybrid_residue','FULL_HYBRID_RESIDUE_2026-09-07.py','FULL_HYBRID_RESIDUE_2026-09-07.json'),
 ('unified_graph','UNIFIED_GRAPH_HIGGS_2026-09-07_CHECKS.py','UNIFIED_GRAPH_HIGGS_2026-09-07_CHECKS.json'),
 ('PQ_UV','PQ_UV_COMPLETION_2026-09-07.py','PQ_UV_COMPLETION_2026-09-07_RESULT.json'),
 ('spinor_vacuum','SPINOR_COUPLED_VACUUM_2026-09-07_CHECKS.py','SPINOR_COUPLED_VACUUM_2026-09-07_CHECKS.json')]
PREFIXES=('FULL_HYBRID_RESIDUE_','UNIFIED_GRAPH_HIGGS_','PQ_UV_COMPLETION_',
          'SPINOR_COUPLED_VACUUM_','COMMON_ACTION_UV_PASS_')

def run(job):
 name,script,out=job
 p=subprocess.run([sys.executable,str(HERE/script)],cwd=ROOT,capture_output=True,text=True,encoding='utf-8',timeout=300)
 (LOGS/(name+'.stdout.txt')).write_text(p.stdout,encoding='utf-8')
 (LOGS/(name+'.stderr.txt')).write_text(p.stderr,encoding='utf-8')
 data=json.loads((HERE/out).read_text(encoding='utf-8')) if p.returncode==0 else {}
 checks=data.get('checks',data.get('results',[]))
 if not isinstance(checks,list):checks=[]
 failed=[c for c in checks if isinstance(c,dict) and (c.get('passed') is False or c.get('ok') is False)]
 diagnostics=[]
 if name=='hybrid_residue' and p.returncode==0:
  for flag,suffix in [('--continuum','_CONTINUUM_DIAGNOSTIC.json'),('--analytic-band','_ANALYTIC_BAND_DIAGNOSTIC.json')]:
   dp=subprocess.run([sys.executable,str(HERE/script),flag],cwd=ROOT,capture_output=True,text=True,encoding='utf-8',timeout=300)
   (LOGS/(name+flag+'.stdout.txt')).write_text(dp.stdout,encoding='utf-8')
   (LOGS/(name+flag+'.stderr.txt')).write_text(dp.stderr,encoding='utf-8')
   output=HERE/('FULL_HYBRID_RESIDUE_2026-09-07'+suffix)
   parsed=json.loads(output.read_text()) if dp.returncode==0 and output.exists() else None
   diagnostics.append(dict(argument=flag,execution_passed=dp.returncode==0 and bool(parsed),exit_code=dp.returncode,output=output.name,scope='Continuum formulas and analytic errors with provisional floating arithmetic.'))
 return dict(name=name,passed=p.returncode==0 and bool(data) and not failed,
  exit_code=p.returncode,named_check_count=len(checks),failed=failed,
  status=data.get('status',data.get('result')),output=out,
  scope=data.get('scope',data.get('numerical_scope',data.get('not_certified'))),
  logs=str(LOGS.relative_to(ROOT)).replace('\\','/'),diagnostics=diagnostics)

def main():
 LOGS.mkdir(parents=True,exist_ok=True)
 indices={'../record/README_working_repository.md','canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md'}
 old_names=['PHYSICAL_COMPLETION_PASS_VALIDATION_2026-09-07.json','INTERACTING_COMPLETION_PASS_VALIDATION_2026-09-07.json']
 changed=[]
 for old_name in old_names:
  old=json.loads((HERE/old_name).read_text())
  for name,digest in old['hashes'].items():
   if name not in indices and hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:
    changed.append(dict(manifest=old_name,path=name))
 with ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(run,JOBS))
 dest=HERE/'COMMON_ACTION_UV_PASS_VALIDATION_2026-09-07.json'
 files=[p for p in HERE.glob('*2026-09-07*') if p.name.startswith(PREFIXES) and p.is_file() and p!=dest]
 files += [ROOT/p for p in indices]+[HERE/p for p in old_names]
 hashes={str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)}
 passed=all(x['passed'] and all(d['execution_passed'] for d in x['diagnostics']) for x in results) and not changed
 data=dict(status='PASS' if passed else 'FAIL',generated_at=datetime.now(timezone.utc).isoformat(),results=results,hashes=hashes,
  historical_proof_files_changed=changed,
  verification_scope='Exact and finite diagnostics accompany analytic constructions, counterexamples and scoped continuum proofs; no universal UV or observed-vacuum certificate is inferred.',
  a_single_graph_Higgs_PQ_field_domain_action_defined=True,
  full_gauge_Goldstone_ray_continuum_residue_formula_and_tail_bounds_derived=True,
  exact_node_finite_band_quadrature_bound_derived=True,
  continuum_floating_arithmetic_enclosed_by_directed_intervals=False,
  unrestricted_constant_angle_path_on_all_bundles_possible=False,
  Gaussian_PQ_all_harmonic_continuous_momentum_bound_derived=True,
  full_interacting_gauge_gravity_PQ_bound_derived=False,
  selected_positive_twisted_spinor_localization_constructed=True,
  unchanged_indefinite_metric_Dirac_physically_reduced=False,
  benchmark_coupled_vacuum_computed=True,
  actual_Card_observed_coupled_vacuum_determined=False,
  original_Cards_engines_publications_modified=False)
 dest.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n',encoding='utf-8')
 print(json.dumps(dict(status=data['status'],results=results,hashed_files=len(hashes),historical_proof_files_changed=changed,manifest=str(dest)),indent=2))
 raise SystemExit(0 if passed else 1)

if __name__=='__main__':main()
