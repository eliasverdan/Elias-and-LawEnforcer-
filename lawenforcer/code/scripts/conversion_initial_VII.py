"""Held-out conversion test and an analytic version of the meson cancellation."""
from conversion_model_VII import *
content=(ROOT/'RESULTS_2026-09-18_flavour_VII.md').read_text(encoding='utf-8-sig');prefix=MARK.join(content.split(MARK)[:2])+MARK
assert content.count(MARK)==2
dump('flavour_VII_supplement_baseline.json',dict(frozen_through_second_marker_sha256=hashlib.sha256(prefix.encode()).hexdigest()))
checks=[]
for eps in [.1,.3]:
 for i in range(12):
  key=f'eps{eps}_start{i}';record=json.loads((O/('flavour_VII_search_'+key+'.json')).read_text(encoding='utf-8'));mat=np.load(O/('flavour_VII_search_'+key+'.npz'));zs,out=conversion(mat['L'],mat['R']);_,twice=conversion(mat['L'],mat['R'],16000)
  assert abs(twice['conversion_to_capture']/out['conversion_to_capture']-1/16)<1e-14
  checks.append(dict(key=key,meson_accepted=record['result']['accepted'],conversion=out,combined_accepted=bool(record['result']['accepted'] and out['ratio']<=1)))
_,identity=conversion(np.eye(3),np.eye(3));assert identity['conversion_to_capture']==0
accepted=[r for r in checks if r['meson_accepted']]
summary=dict(number_of_endpoints=len(checks),initial_meson_accepted=len(accepted),conversion_accepted_among_them=sum(r['combined_accepted'] for r in accepted),minimum_conversion_ratio_among_initial_accepted=min(r['conversion']['ratio'] for r in accepted),maximum_conversion_ratio_among_initial_accepted=max(r['conversion']['ratio'] for r in accepted),identity_conversion=identity['conversion_to_capture'],w_scaling_ratio=.0625)
dump('flavour_VII_conversion_initial.json',checks);dump('flavour_VII_conversion_initial_summary.json',summary);print('INITIAL_ENDPOINT_CONVERSION',json.dumps(summary,indent=2))
mp.mp.dps=90
Bk=2*mp.mpf('.4976')**2/((mp.mpf('.000510999')+mp.mpf('.105658'))*mp.mpf('.097'))
sn=mp.sqrt((1-mp.sqrt(1-Bk**-2))/2);cs=mp.sqrt(1-sn**2)
# Real 2x2 blocks; the two Eq(B.1) pseudoscalar amplitudes are opposite.
a1=(sn*sn+cs*cs-2*Bk*sn*cs)/2;a2=mp.mpf(0)
assert abs(a1)<mp.mpf('1e-80')
L=np.array([[float(sn),float(cs),0],[-float(cs),float(sn),0],[0,0,1]])
R=np.array([[float(cs),float(sn),0],[-float(sn),float(cs),0],[0,0,1]])
_,rates=amplitudes(L,R);_,conv=conversion(L,R)
# Keep the phase space and matrices fixed while changing only the chiral factor Bk.
probes=[]
for shift in [1e-4,1e-3,1e-2]:
 ratio=0
 for term in rates[0]['terms']:
  mi,mj=LEPTONS[term['i']],LEPTONS[term['j']];m,f,tau,_,_,_=MESONS['K'];fp=1-(mi+mj)**2/m**2;fm=1-(mi-mj)**2/m**2
  pref=tau/(512*np.pi*8000**4)*(mi+mj)**2*m*f*f*np.sqrt(fp*fm)
  A=term['LL']+term['RR']-(1+shift)*term['B']*(term['RL']+term['LR']);B=(1+shift)*term['B']*(term['RL']-term['LR'])
  ratio+=pref*(abs(A)**2*fm+abs(B)**2*fp)/4.7e-12
 probes.append(dict(relative_B_shift=shift,kaon_ratio=ratio))
np.savez(O/'flavour_VII_analytic_cancellation.npz',L=L,R=R)
analytic=dict(Bk=str(Bk),s=str(sn),c=str(cs),kaon_amplitude_90digit=str(a1),two_family_identity='s^2+c^2=1; 2 Bk s c=1; both pseudoscalar amplitudes vanish and both scalar differences vanish',kaon_double_precision_BR=rates[0]['BR'],conversion=conv,kaon_sensitivity=probes,F7_algebra_pass=True,F7_conversion_screen_pass=bool(conv['ratio']<=1))
dump('flavour_VII_analytic_cancellation.json',analytic);print('ANALYTIC_CANCELLATION',json.dumps(analytic,default=encode,indent=2));print('CONVERSION_INITIAL_VII_COMPLETED')
