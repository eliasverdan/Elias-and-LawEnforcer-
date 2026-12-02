"""Preregistered additional searches including gold conversion; bounded, not exhaustive."""
from conversion_model_VII import *
from scipy.optimize import least_squares
rng=np.random.default_rng(20260919)
def haar():
 A=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));Q,R=np.linalg.qr(A);return Q@np.diag(np.diag(R)/abs(np.diag(R)))
records=[];allstarts={}
for eps in [.1,.3]:
 prior=[json.loads((O/f'flavour_VII_search_eps{eps}_start{i}.json').read_text(encoding='utf-8')) for i in range(12)]
 accepted=sorted([r for r in prior if r['result']['accepted']],key=lambda r:r['result']['max_rate_ratio'])[:4]
 starts=[]
 for r in accepted:
  mats=np.load(O/('flavour_VII_search_'+r['key']+'.npz'));starts.append((r['key'],mats['L'],mats['R']))
 starts += [(f'haar{i}',haar(),haar()) for i in range(4)]
 for i,(label,L0,R0) in enumerate(starts):
  key=f'eps{eps}_start{i}';trace=[];allstarts[key+'_L']=L0;allstarts[key+'_R']=R0
  def residual(x):
   L=unitary(x[:9])@L0;R=unitary(x[9:])@R0;meson,_=amplitudes(L,R);au,_=conversion(L,R);zs=np.r_[meson,au];norms,_=coeff(L,R,eps)
   return np.r_[zs.real,zs.imag,1000*np.maximum(np.array(list(norms.values()))/lim-1,0)]
  def callback(x):trace.append(np.array(x).copy())
  fit=least_squares(residual,np.zeros(18),max_nfev=400,ftol=1e-9,xtol=1e-10,gtol=1e-9,callback=callback)
  L=unitary(fit.x[:9])@L0;R=unitary(fit.x[9:])@R0;out,mat=evaluate(L,R,eps);_,au=conversion(L,R)
  combined=bool(out['accepted'] and au['ratio']<=1);score=max(out['max_rate_ratio'],au['ratio'])
  rec=dict(key=key,start=label,epsilon=eps,status=int(fit.status),message=fit.message,nfev=fit.nfev,njev=fit.njev,cost=float(fit.cost),optimality=float(fit.optimality),result=out,conversion=au,combined_max_ratio=score,combined_accepted=combined)
  dump('flavour_VII_joint_'+key+'.json',rec);np.savez_compressed(O/('flavour_VII_joint_'+key+'.npz'),L0=L0,R0=R0,L=L,R=R,x=fit.x,iterates=np.array(trace),residual=fit.fun,**mat);records.append(rec)
  print(key,label,'status',fit.status,'nfev',fit.nfev,'max_ratio',score,'norm',out['largest_norm'],'accepted',combined,flush=True)
np.savez(O/'flavour_VII_joint_starts.npz',**allstarts)
summary={}
for eps in [.1,.3]:
 group=[r for r in records if r['epsilon']==eps];feasible=[r for r in group if r['result']['largest_norm']<=lim*(1+1e-6)];best=min(group,key=lambda r:r['combined_max_ratio'])
 summary[str(eps)]=dict(number_of_starts=len(group),accepted=[r['key'] for r in group if r['combined_accepted']],best_rate_key=best['key'],best_rate_score=best['combined_max_ratio'],best_rate_norm=best['result']['largest_norm'],coupling_feasible_endpoints=len(feasible),best_coupling_feasible_key=None if not feasible else min(feasible,key=lambda r:r['combined_max_ratio'])['key'],best_coupling_feasible_score=None if not feasible else min(r['combined_max_ratio'] for r in feasible))
dump('flavour_VII_joint_summary.json',summary);print(json.dumps(summary,indent=2));print('JOINT_SEARCH_IS_NOT_A_GLOBAL_PROOF');print('CONVERSION_JOINT_VII_COMPLETED')
