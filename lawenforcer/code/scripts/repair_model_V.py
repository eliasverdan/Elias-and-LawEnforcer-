"""Shared repair-V I/O without rerunning historical scripts."""
from benchmark_model_IV import I,O,ROOT,np,s,mp,json,pathlib,hashlib,encode,sha,mixing

def dump(name,obj):
 (O/name).write_text(json.dumps(obj,default=encode,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def readmat(name):
 d=json.loads((O/name).read_text(encoding='utf-8-sig'))
 return s.SparseMatrix(*d['shape'],{(i,j):s.sympify(v) for i,j,v in d['entries']})
def sparse(M):return {'shape':list(M.shape),'entries':[[int(i),int(j),str(v)] for (i,j),v in sorted(s.SparseMatrix(M).todok().items())]}
def baseline():
 old=json.loads((O/'benchmark_IV_delivery_manifest.json').read_text(encoding='utf-8-sig'))
 paths={name:sha(name) for name in old['files']}
 for name,digest in old['files'].items():
  if pathlib.Path(name).name=='benchmark_delivery_IV_run1_output.txt':
   assert 'DELIVERY_AUDIT_PASS' in pathlib.Path(name).read_text(encoding='utf-8-sig')
  else:assert paths[name]==digest,name
 prior=json.loads((O/'benchmark_IV_baseline.json').read_text(encoding='utf-8-sig'))
 for name,digest in prior['historical_files'].items():
  assert sha(name)==digest,name
  paths[name]=digest
 paths[str(O/'benchmark_IV_delivery_manifest.json')]=sha(O/'benchmark_IV_delivery_manifest.json')
 note=ROOT/'RESULTS_2026-09-18_repair_V.md';mark='(Results follow below; nothing above this line was edited after the run.)'
 prefix=note.read_text(encoding='utf-8-sig').split(mark)[0]+mark
 data={'frozen_prefix_sha256':hashlib.sha256(prefix.encode()).hexdigest(),'historical_files':paths}
 dump('repair_V_baseline.json',data);print('BASELINE',len(paths),'FROZEN',data['frozen_prefix_sha256'])

