"""Preregistered 24 local searches in unitary flavour space; no global-exclusion inference."""
from flavour_model_VII import *
from scipy.optimize import least_squares
P=json.loads((O/'flavour_VII_permutations.json').read_text(encoding='utf-8'))
Pm=np.load(O/'flavour_VII_permutation_matrices.npz')
assert not any(r['models']['0.1']['max_rate_ratio']<=1 for r in P)
basis=[]
for i in range(3):
 B=np.zeros((3,3),complex);B[i,i]=1;basis.append(B)
for i in range(3):
 for k in range(i+1,3):
  B=np.zeros((3,3),complex);B[i,k]=B[k,i]=1/np.sqrt(2);basis.append(B)
  B=np.zeros((3,3),complex);B[i,k]=1j/np.sqrt(2);B[k,i]=-1j/np.sqrt(2);basis.append(B)
basis=np.array(basis)
def unit(x):
 vals,vec=np.linalg.eigh(np.einsum('i,ijk->jk',x,basis));return (vec*np.exp(1j*vals))@vec.conj().T
rng=np.random.default_rng(20260918)
def haar():
 A=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));Q,R=np.linalg.qr(A);return Q@np.diag(np.diag(R)/abs(np.diag(R)))
ranked=sorted(P,key=lambda r:r['models']['0.1']['max_rate_ratio'])[:6]
starts=[(r['key'],Pm[r['key']+'_L'],Pm[r['key']+'_R']) for r in ranked]
starts+=[('oldVI',V.conj().T,np.eye(3))]+[(f'haar{i}',haar(),haar()) for i in range(5)]
np.savez(O/'flavour_VII_search_starts.npz',names=np.array([a for a,_,_ in starts]),L=np.array([a for _,a,_ in starts]),R=np.array([a for _,_,a in starts]),hermitian_basis=basis)
records=[]
for eps in [.1,.3]:
 for index,(label,L0,R0) in enumerate(starts):
  key=f'eps{eps}_start{index}';trace=[]
  def residual(x):
   L=unit(x[:9])@L0;R=unit(x[9:])@R0;zs,_=amplitudes(L,R);norms,_=coeff(L,R,eps)
   penalty=1000*np.maximum(np.array(list(norms.values()))/lim-1,0)
   return np.r_[zs.real,zs.imag,penalty]
  # Save each accepted solver iterate, in addition to its terminal result.
  def callback(x):trace.append(np.array(x).copy())
  fit=least_squares(residual,np.zeros(18),max_nfev=400,ftol=1e-9,xtol=1e-10,gtol=1e-9,callback=callback)
  L=unit(fit.x[:9])@L0;R=unit(fit.x[9:])@R0;out,mat=evaluate(L,R,eps)
  rec=dict(key=key,start=label,epsilon=eps,status=int(fit.status),message=fit.message,nfev=fit.nfev,njev=fit.njev,cost=float(fit.cost),optimality=float(fit.optimality),result=out)
  dump('flavour_VII_search_'+key+'.json',rec)
  np.savez_compressed(O/('flavour_VII_search_'+key+'.npz'),L0=L0,R0=R0,L=L,R=R,x=fit.x,iterates=np.array(trace),residual=fit.fun,**mat)
  records.append(rec)
  print(key,label,'status',fit.status,'nfev',fit.nfev,'max_rate_ratio',out['max_rate_ratio'],'norm',out['largest_norm'],'accepted',out['accepted'],flush=True)
summary={}
for eps in [.1,.3]:
 group=[r for r in records if r['epsilon']==eps];best=min(group,key=lambda r:r['result']['max_rate_ratio']);feasible=[r for r in group if r['result']['largest_norm']<=lim*(1+1e-6)]
 summary[str(eps)]=dict(number_of_starts=len(group),accepted=[r['key'] for r in group if r['result']['accepted']],best_unconstrained_rate_key=best['key'],best_unconstrained_rate_score=best['result']['max_rate_ratio'],best_unconstrained_rate_norm=best['result']['largest_norm'],coupling_feasible_endpoints=len(feasible),best_coupling_feasible_key=None if not feasible else min(feasible,key=lambda r:r['result']['max_rate_ratio'])['key'],best_coupling_feasible_score=None if not feasible else min(r['result']['max_rate_ratio'] for r in feasible))
dump('flavour_VII_search_summary.json',summary);print(json.dumps(summary,indent=2));print('CONTINUOUS_SEARCH_IS_NOT_A_GLOBAL_PROOF');print('FLAVOUR_SEARCH_VII_COMPLETED')
