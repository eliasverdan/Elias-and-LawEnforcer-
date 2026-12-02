"""Exhaustive independent left/right permutations, not all unitary flavour embeddings."""
from flavour_model_VII import *
from itertools import permutations
baseline();rows=[];mats={}
old=json.loads((O/'neutrinos_VI_kaon.json').read_text(encoding='utf-8'))
_,check=amplitudes(V.conj().T,np.eye(3));assert abs(check[0]['BR']/old['BR_total']-1)<1e-13
perms=list(permutations(range(3)))
for i,p in enumerate(perms):
 L=np.eye(3)[list(p)]
 for k,q in enumerate(perms):
  R=np.eye(3)[list(q)];key=f'p{i}_q{k}';mats[key+'_L']=L;mats[key+'_R']=R
  entry=dict(key=key,p=p,q=q,models={})
  for eps in [.1,.3]:
   out,mat=evaluate(L,R,eps);assert out['reconstruction_residual_GeV']<1e-10 and out['unitarity_residual']<1e-10
   entry['models'][str(eps)]=out
   for name,val in mat.items():mats[key+'_eps'+str(eps)+'_'+name]=val
  rows.append(entry)
np.savez_compressed(O/'flavour_VII_permutation_matrices.npz',**mats);dump('flavour_VII_permutations.json',rows)
summary={'number_of_pairs':len(rows),'old_kaon_relative_difference':abs(check[0]['BR']/old['BR_total']-1),'kaon_zero_pairs':sum(r['models']['0.1']['rates'][0]['BR']==0 for r in rows),'rate_only_accepted_pairs':sum(r['models']['0.1']['max_rate_ratio']<=1 for r in rows),'at_epsilon':{}}
for eps in [.1,.3]:
 es=str(eps);accepted=[r['key'] for r in rows if r['models'][es]['accepted']];best=min(rows,key=lambda r:r['models'][es]['max_rate_ratio']);good=[r for r in rows if r['models'][es]['largest_norm']<=lim]
 summary['at_epsilon'][es]=dict(accepted=accepted,coupling_pass_count=len(good),best_rate_pair=best['key'],best_rate_result=best['models'][es],minimum_rate_score_among_coupling_pass=None if not good else min(r['models'][es]['max_rate_ratio'] for r in good))
dump('flavour_VII_permutation_summary.json',summary);print(json.dumps(summary,default=encode,indent=2));print('F1_RECONSTRUCTION_PASS');print('F1_PERMUTATION_VIABILITY','PASS' if any(summary['at_epsilon'][str(e)]['accepted'] for e in [.1,.3]) else 'FAIL');print('FLAVOUR_PERMUTATIONS_VII_COMPLETED')
