"""Shared declared inputs and transparent serialisation for benchmark IV."""
import json, pathlib, hashlib
import numpy as np
import sympy as s
import mpmath as mp
O=pathlib.Path('../results'); ROOT=pathlib.Path('..')
I=dict(vEW=246.22, ratio=0.02, w=1e15, epsilon=0.1, lambda_H=0.2,
       kappa=0.2, eta_over_w2=0.2, lambda_d=2., mh=125.20,
       mu0=91.1876, g3=1.2104, g2=0.65100, gY=0.357254,
       up=[0.00123,0.620,168.26], down=[0.00267,0.05316,2.839],
       lepton=[0.00048307,0.101766,1.72856],
       CKM_s=[0.225,0.041,0.0037], CKM_delta=1.20,
       PMNS_s2=[0.307,0.561,0.02195], PMNS_delta_degrees=177.,
       m1_eV=0.01, dm21_eV2=7.49e-5, dm31_eV2=2.459e-3,
       mt_kin=172.5, mb_kin=4.8, MW=80.379, GF=1.1663787e-5,
       charged_search_limit=0.0027)
def encode(x):
 if isinstance(x,np.ndarray):
  return {'real':x.real.tolist(),'imag':x.imag.tolist()} if np.iscomplexobj(x) else x.tolist()
 if isinstance(x,np.generic): return x.item()
 if isinstance(x,complex): return [x.real,x.imag]
 if isinstance(x,s.Basic): return str(x)
 if isinstance(x,s.MatrixBase): return [[str(z) for z in row] for row in x.tolist()]
 if isinstance(x,pathlib.Path): return str(x)
 raise TypeError(type(x).__name__)
def dump(name,obj):
 (O/name).write_text(json.dumps(obj,default=encode,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def sha(path): return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()
def mixing(s12,s23,s13,delta):
 c12,c23,c13=np.sqrt(1-np.array([s12,s23,s13])**2); ep=np.exp(1j*delta)
 return np.array([[c12*c13,s12*c13,s13/ep],
 [-s12*c23-c12*s23*s13*ep,c12*c23-s12*s23*s13*ep,s23*c13],
 [s12*s23-c12*c23*s13*ep,-c12*s23-s12*c23*s13*ep,c23*c13]])
def tomp(A): return mp.matrix([[mp.mpc(str(z.real),str(z.imag)) for z in row] for row in np.array(A,dtype=complex)])
def tonp(A): return np.array(A.tolist(),dtype=complex)
def mpstrings(A): return [[str(z) for z in row] for row in A.tolist()]
def baseline():
 note=ROOT/'RESULTS_2026-09-18_benchmark_IV.md'
 marker='(Results follow below; nothing above this line was edited after the run.)'
 prefix=note.read_text(encoding='utf-8-sig').split(marker)[0]+marker
 paths=list(ROOT.glob('*dynamics_III.md'))+[ROOT/'DYNAMICAL_MODEL_2026-09-18.md']
 paths+=list(pathlib.Path('.').glob('*III.py'))+list(O.glob('*III*'))
 paths+=list((ROOT/'../archive/papers/reading_A').glob('*.tex'))+list((ROOT/'../archive/papers/reading_A').glob('*.pdf'))
 data={'frozen_prefix_sha256':hashlib.sha256(prefix.encode()).hexdigest(),
       'historical_files':{str(p):sha(p) for p in sorted(set(paths)) if p.is_file()}}
 dump('benchmark_IV_baseline.json',data)
 print('FROZEN_PREFIX_SHA256',data['frozen_prefix_sha256'])
 print('HISTORICAL_BASELINE_FILES',len(data['historical_files']))
