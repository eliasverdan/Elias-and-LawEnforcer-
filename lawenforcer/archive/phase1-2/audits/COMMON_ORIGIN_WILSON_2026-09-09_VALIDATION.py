"""Independent finite-connector gauge matrix and cap verification."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,json,hashlib,sys,math,importlib.util
sys.dont_write_bytecode=True
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
HERE=Path(__file__).resolve().parent;PFX='COMMON_ORIGIN_WILSON_2026-09-09'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
names=[PFX+'_REGISTRATION.md',PFX+'_CONNECTOR_REGISTRATION.md',PFX+'_VALIDATION_REGISTRATION.md',PFX+'_CHECKS.py',PFX+'_RESULT.json','PROTECTED_PARENT_VACUUM_2026-09-09_MODEL.py']
before={n:sha(HERE/n) for n in names}
spec=importlib.util.spec_from_file_location('preserved_basis',HERE/'PROTECTED_PARENT_VACUUM_2026-09-09_MODEL.py')
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
h,js,gg,rotgen=old.gauge_basis()
def inclusion(theta):
    rot=np.eye(16)*math.cos(theta/2)+rotgen*math.sin(theta/2)
    return np.array([[.5*np.trace(a@(rot@b@rot.conj().T)).real for b in gg] for a in h])
def full(p,theta):
    inc=[js,np.eye(25),np.eye(25),inclusion(theta)]
    edges=[.25,.2,1.];offset=[0,21,46,71,83]
    matrix=np.zeros((83,83))
    for i,L in enumerate(edges):
        c=p/math.tanh(p*L);s=p/math.sinh(p*L)
        left=slice(offset[i],offset[i+1]);right=slice(offset[i+1],offset[i+2])
        a,b=inc[i:i+2]
        matrix[left,left]+=c*a.T@a;matrix[right,right]+=c*b.T@b
        matrix[left,right]-=s*a.T@b;matrix[right,left]-=s*b.T@a
    return matrix
far=np.r_[np.arange(21),np.arange(71,83)];inside=np.arange(21,71)
def reduce(matrix):
    ii=matrix[np.ix_(inside,inside)];ff=matrix[np.ix_(far,far)];fi=matrix[np.ix_(far,inside)]
    return ff-fi@np.linalg.solve(ii,fi.T),ii
def direct(p,theta):
    c=p/math.tanh(1.45*p);s=p/math.sinh(1.45*p);jl=inclusion(theta)
    return np.block([[c*np.eye(21),-s*js.T@jl],[-s*jl.T@js,c*np.eye(12)]])
logdet=lambda m:float(np.linalg.slogdet(m)[1])
records=[]
for p in [.07,.7,2.3]:
    base=full(p,0);basecap=reduce(base)[1]
    for theta in [.4,1.1,2.5]:
        matrix=full(p,theta);eff,cap=reduce(matrix)
        fw=1/(2*math.sinh(1.45*p)**2);y=math.sin(theta)**2
        target=2*math.log1p(y*fw)+math.log1p(1.6*y*fw)
        records.append(dict(p=p,theta=theta,matrix_error=float(np.max(abs(eff-direct(p,theta)))),cap_angle_error=float(np.max(abs(cap-basecap))),retained_cap_logdet_error=logdet(matrix)-logdet(cap)-logdet(eff),relative_logdet_error=logdet(matrix)-logdet(base)-target,min_eigenvalue=float(np.linalg.eigvalsh(matrix)[0])))
checks={
 'both_connector_entrances_retained':full(.7,1.1).shape==(83,83) and len(inside)==50,
 'positive_full_connector_forms':all(r['min_eigenvalue']>0 for r in records),
 'Schur_complement_matches_full_interval':max(r['matrix_error'] for r in records)<1e-8,
 'eliminated_cap_is_angle_independent':max(r['cap_angle_error'] for r in records)<1e-12,
 'full_determinant_retains_internal_cap':max(abs(r['retained_cap_logdet_error']) for r in records)<1e-8,
 'finite_connector_relative_gauge_factor':max(abs(r['relative_logdet_error']) for r in records)<1e-8}
for name,expected in before.items():checks['preserved_'+name]=sha(HERE/name)==expected
assert all(checks.values()),checks
result=dict(status='FINITE_CONNECTOR_GAUGE_VALIDATED',generated_utc=datetime.now(timezone.utc).isoformat(),checks={k:bool(v) for k,v in checks.items()},check_count=len(checks),matrix_controls=records,inputs_sha256=before,source_sha256=sha(Path(__file__)))
(HERE/(PFX+'_VALIDATION.json')).write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(dict(status=result['status'],checks=len(checks),max_schur_matrix_error=max(r['matrix_error'] for r in records),max_relative_logdet_error=max(abs(r['relative_logdet_error']) for r in records),max_cap_error=max(abs(r['retained_cap_logdet_error']) for r in records)),indent=2))
