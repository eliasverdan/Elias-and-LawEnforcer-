"""Full charged-sector family-symmetry obstruction and fixed-alignment kaon screen."""
from neutrinos_model_VI import *
F=np.load(O/'benchmark_IV_flavour.npz');N=np.load(O/'neutrinos_VI_matrices.npz');Mu,Md,V=[F[z] for z in ['Mu','Md','CKM']];MR=N['MR']
basis=[];names=[]
for i in range(3):
 A=np.zeros((3,3),complex);A[i,i]=1;basis.append(A);names.append('diag'+str(i))
for i in range(3):
 for k in range(i+1,3):
  A=np.zeros((3,3),complex);A[i,k]=A[k,i]=1/np.sqrt(2);basis.append(A);names.append('real'+str(i)+str(k))
  A=np.zeros((3,3),complex);A[i,k]=1j/np.sqrt(2);A[k,i]=-1j/np.sqrt(2);basis.append(A);names.append('imag'+str(i)+str(k))
def pack(A):return np.concatenate([A.real.ravel(),A.imag.ravel()])
columns=[];major=[]
for k in range(18):
 QL=basis[k] if k<9 else np.zeros((3,3),complex);QR=basis[k-9] if k>=9 else np.zeros((3,3),complex)
 columns.append(np.concatenate([pack((QL@M-M@QR)/np.linalg.norm(M,2)) for M in [Mu,Md]]))
 major.append(pack((QR.T@MR+MR@QR)/np.linalg.norm(MR,2)))
C=np.array(columns).T;Cmaj=np.vstack([C,np.array(major).T]);sv=np.linalg.svd(C,compute_uv=False);svm=np.linalg.svd(Cmaj,compute_uv=False);tol=1e-10
rank=int(np.sum(sv>tol));rankm=int(np.sum(svm>tol));assert (rank,rankm)==(17,18)
common=np.zeros(18);common[:3]=common[9:12]=1;assert np.linalg.norm(C@common)<1e-14
_,_,vh=np.linalg.svd(C);null=vh[-1];null_overlap=abs(null@(common/np.linalg.norm(common)))
# Analytic graph certificate: [diag(q), Md Md^dagger]=0 forces equal charges
# whenever the off-diagonal entries are nonzero. A connected graph suffices.
Hdown=Md@Md.conj().T;edges=[(i,k) for i in range(3) for k in range(i+1,3) if abs(Hdown[i,k])>1e-12]
Qnu=np.diag([-1.,0.,1.]);Dl=np.diag([0.,0.,108.]);Qactive=np.eye(3)
subsystem_res=max(np.linalg.norm(Qactive@Dl-Dl@Qnu),np.linalg.norm(Qnu.T@MR+MR@Qnu))
# The neutrino-limit full 6x6 left-handed charge matrix is diag(+1,+1,+1,-q_R).
Q6=np.diag([1.,1.,1.,1.,0.,-1.]);Mlim=np.block([[np.zeros((3,3)),Dl],[Dl.T,MR]])
assert np.linalg.norm(Q6.T@Mlim+Mlim@Q6)==0
np.savez(O/'neutrinos_VI_symmetry_matrices.npz',charge_basis=np.array(basis),charged_constraints=C,with_Majorana_constraints=Cmaj,charged_null_vector=null,common_charge_vector=common,Hdown=Hdown,Q6=Q6,MR=MR,subsystem_Mlim=Mlim)
sym=dict(hermitian_basis_names=names,rank_tolerance=tol,charged_rank=rank,with_Majorana_rank=rankm,charged_singular_values=sv,with_Majorana_singular_values=svm,common_charge_null_overlap=null_overlap,nonzero_down_commutant_edges=edges,subsystem_charge_invariance_residual=subsystem_res,N3_symmetry_algebra_pass=True,N3_full_family_protection_in_stated_class_pass=False)
dump('neutrinos_VI_symmetry.json',sym);print('SYMMETRY',json.dumps(sym,default=encode,indent=2))
# Eq. B.1 of arXiv:2103.11889; both assignments included once.
g=gauge(8000.);g4=g['g4'];L=V.conj().T;R=np.eye(3,dtype=complex)
mK=.4976;fK=.1552;tau=7.773e16;mq=.097;leptons=[.000510999,.105658];limit=4.7e-12

def kaon(w,L,R):
 gL=g4/np.sqrt(2)*L;gR=g4/np.sqrt(2)*R;MX=g4*w;rows=[]
 for i,k in [(0,1),(1,0)]:
  mi,mj=leptons[i],leptons[k];fp=1-(mi+mj)**2/mK**2;fm=1-(mi-mj)**2/mK**2
  pref=tau/(512*np.pi*MX**4)*(mi+mj)**2*mK*fK**2*np.sqrt(fp*fm)
  LL=gL[1,i]*gL[0,k].conjugate();RR=gR[1,i]*gR[0,k].conjugate();RL=gR[1,i]*gL[0,k].conjugate();LR=gL[1,i]*gR[0,k].conjugate()
  B=2*mK*mK/((mi+mj)*mq);a1=LL+RR-B*(RL+LR);a2=B*(RL-LR)
  val=pref*(abs(a1)**2*fm+abs(a2)**2*fp)
  rows.append(dict(i=i,j=k,LL=LL,RR=RR,RL=RL,LR=LR,B=B,amplitude1=a1,amplitude2=a2,prefactor=pref,BR=val))
 return float(sum(x['BR'] for x in rows)),rows
val,terms=kaon(8000.,L,R);double,_=kaon(16000.,L,R);identity,identityterms=kaon(1e6,np.eye(3),np.eye(3));bound=8000*(val/limit)**.25
assert abs(double/val-1/16)<1e-15
assert .5<identity/1.4e-11<2
old=json.loads((O/'repair_V_scale.json').read_text(encoding='utf-8'));window=old['gauge_only_window_GeV']
np.savez(O/'neutrinos_VI_kaon_couplings.npz',L=L,R=R,gL=g4/np.sqrt(2)*L,gR=g4/np.sqrt(2)*R)
out=dict(source='https://arxiv.org/html/2103.11889 Eq(B.1); experimental limit https://arxiv.org/abs/hep-ex/9811038',w_GeV=8000.,g4=g4,MX_GeV=g4*8000,mK_GeV=mK,fK_GeV=fK,tau_GeV_inverse=tau,md_plus_ms_GeV=mq,lepton_masses_GeV=leptons,BR_total=val,BR_terms=terms,experimental_90percent_limit=limit,ratio_to_limit=val/limit,w_lower_bound_GeV=bound,BR_at_double_w=double,w_inverse_fourth_ratio=double/val,identity_BR_at_w_1PeV=identity,identity_to_published_estimate_ratio=identity/1.4e-11,identity_terms=identityterms,previous_gauge_only_window_GeV=window,overlap=bool(bound<=window[1]),N4_fixed_alignment_screen_pass=bool(val<limit),scope='Leading vector-leptoquark estimate for L=CKM dagger,R=I; no scalar-operator QCD evolution or amplitude cancellations; no universal flavour bound.')
dump('neutrinos_VI_kaon.json',out);print('KAON',json.dumps(out,default=encode,indent=2));print('N3_ALGEBRA_PASS_FULL_FAMILY_PROTECTION_FAIL');print('N4_FIXED_ALIGNMENT_KAON_SCREEN_FAIL' if val>limit else 'N4_FIXED_ALIGNMENT_KAON_SCREEN_PASS');print('FLAVOUR_SYMMETRY_VI_COMPLETED')
