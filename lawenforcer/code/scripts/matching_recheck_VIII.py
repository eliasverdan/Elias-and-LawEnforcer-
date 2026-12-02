"""Re-evaluate saved flavour matrices; no fitting or changes to historical data."""
from matching_model_VIII import *
from flavour_model_VII import coeff,amplitudes as old_amplitudes
from conversion_model_VII import conversion as old_conversion
from itertools import permutations
records=[];saved_matrices={}

def evaluate(key,L,R,eps=None,old_accepted=False):
    no=meson_rates(L,R,False);yes=meson_rates(L,R,True)
    au0=conversion(L,R,False);au=conversion(L,R,True)
    _,priorau=old_conversion(L,R)
    assert abs(au0['ratio']-priorau['ratio'])<1e-12*max(1,priorau['ratio'])
    norms=coeff(L,R,eps)[0] if eps is not None else None
    feasible=norms is not None and max(norms.values())<=lim*(1+1e-6)
    maxrate=max(x['ratio'] for x in yes)
    row=dict(key=key,epsilon=eps,old_meson_accepted=old_accepted,norms=norms,coupling_feasible=feasible,no_QCD=no,leading_QCD=yes,conversion_no_QCD=au0,conversion_QCD=au,max_meson_ratio=maxrate,max_combined_ratio=max(maxrate,au['ratio']),meson_screen_pass=bool(maxrate<=1),conversion_screen_pass=bool(au['ratio']<=1),all_stated_screens_pass=bool(feasible and maxrate<=1 and au['ratio']<=1))
    records.append(row);saved_matrices[key+'_L']=L;saved_matrices[key+'_R']=R
    return row

for i,p in enumerate(permutations(range(3))):
 for j,q in enumerate(permutations(range(3))):
    # Rates are epsilon-independent; save coefficient tests at both prior values.
    L=np.eye(3)[list(p)];R=np.eye(3)[list(q)]
    row=evaluate(f'permutation_p{i}_q{j}',L,R,.1)
    row['epsilon_0p3_norms']=coeff(L,R,.3)[0]
for kind,count in [('search',12),('joint',8)]:
 for eps in [.1,.3]:
  for i in range(count):
    name=f'flavour_VII_{kind}_eps{eps}_start{i}'
    mat=np.load(O/(name+'.npz'));prior=json.loads((O/(name+'.json')).read_text(encoding='utf-8-sig'))
    row=evaluate(f'{kind}_eps{eps}_start{i}',mat['L'],mat['R'],eps,kind=='search' and prior['result']['accepted'])
    print(row['key'],'meson',row['max_meson_ratio'],'conversion',row['conversion_QCD']['ratio'],'couplings',row['coupling_feasible'],'all_pass',row['all_stated_screens_pass'])
mat=np.load(O/'flavour_VII_analytic_cancellation.npz');analytic=evaluate('analytic_VII',mat['L'],mat['R'])
probes=[]
for ek in [0j,.002*np.exp(1j*np.pi/4)]:
    rates=meson_rates(mat['L'],mat['R'],True,epsilonK=ek)
    probes.append(dict(epsilonK=ek,kaon=rates[0]))
# Exact analytic leading kaon expression has no scalar-QCD-factor dependence.
sn=mat['L'][0,0];cs=mat['L'][0,1];m,f,tau,_,_,_=MESONS['K'];mi,mj=LEPTONS[:2]
analytic_sp=np.array([(mi-mj)*(cs*cs-sn*sn)/np.sqrt(2),0.])
analytic_br=2*tau*width(analytic_sp,m,f,mi,mj)
assert abs(analytic_br-analytic['leading_QCD'][0]['BR'])<1e-12*analytic_br
assert abs(analytic['no_QCD'][0]['BR']/analytic_br-1)<1e-12
identity_rates=meson_rates(np.eye(3),np.eye(3),False)
_,identity_old=old_amplitudes(np.eye(3),np.eye(3))
# Use identical quark-mass inputs for an isolated normalization comparison.
oldmq=MESONS['K'][3];ab,_=oriented(np.eye(3),np.eye(3),1,0,0,1,m,oldmq)
ba,_=oriented(np.eye(3),np.eye(3),0,1,0,1,m,oldmq)
identity_same_inputs=2*tau*width((ab+ba)/np.sqrt(2),m,f,mi,mj)
normalization_ratio=identity_same_inputs/identity_old[0]['BR']
assert abs(normalization_ratio-4)<1e-12
accepted=[z for z in records if z['old_meson_accepted']]
summary=dict(total_saved_cases=len(records),permutation_count=36,initial_endpoints=24,joint_endpoints=16,old_meson_accepted=len(accepted),old_accepted_still_meson_pass=sum(z['meson_screen_pass'] for z in accepted),old_accepted_still_conversion_pass=sum(z['conversion_screen_pass'] for z in accepted),all_saved_cases_passing_stated_screens=[z['key'] for z in records if z['all_stated_screens_pass']],minimum_new_kaon_ratio_old_accepted=min(z['leading_QCD'][0]['ratio'] for z in accepted),maximum_new_kaon_ratio_old_accepted=max(z['leading_QCD'][0]['ratio'] for z in accepted),minimum_conversion_ratio_old_accepted=min(z['conversion_QCD']['ratio'] for z in accepted),maximum_conversion_ratio_old_accepted=max(z['conversion_QCD']['ratio'] for z in accepted),analytic_kaon_BR=analytic_br,analytic_kaon_limit_ratio=analytic_br/4.7e-12,analytic_conversion_limit_ratio=analytic['conversion_QCD']['ratio'],identity_same_inputs_new_over_VII=normalization_ratio,identity_new_BR_noQCD=identity_rates[0]['BR'],scope='Saved points only. Complete dimension-six X-exchange pseudoscalar amplitudes with specified leading QCD; not a full-theory fit, full neutral-meson mixing calculation or universal exclusion.')
dump('matching_VIII_flavour_records.json',records);dump('matching_VIII_flavour_summary.json',summary)
dump('matching_VIII_kaon_sensitivity.json',probes);np.savez_compressed(O/'matching_VIII_rechecked_matrices.npz',**saved_matrices)
print('RECHECK_SUMMARY',json.dumps(summary,indent=2))
print('KAON_COMPLEX_MIXING_PROBE',[(z['epsilonK'],z['kaon']['BR']) for z in probes])
print('MATCHING_RECHECK_VIII_COMPLETED')
