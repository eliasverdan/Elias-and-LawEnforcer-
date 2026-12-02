"""Shared, side-effect-free flavour-VII calculations in declared fixed-scale conventions."""
from neutrinos_model_VI import I,O,ROOT,np,s,mp,json,pathlib,hashlib,encode,sha,dump,gauge,MARK
F=np.load(O/'benchmark_IV_flavour.npz');N=np.load(O/'neutrinos_VI_matrices.npz')
Mu,Md,V=[F[k] for k in ['Mu','Md','CKM']];De=np.diag(I['lepton']);MDphys=N['MD'];MR=N['MR']
fEW=I['vEW']/np.sqrt(2);u=fEW/np.sqrt(1+I['ratio']**2);v=u*I['ratio'];den=u*u-v*v;lim=np.sqrt(4*np.pi)
Yq1=(u*Mu-v*Md)/den;Yq2=(u*Md-v*Mu)/den
# All units GeV, except lifetimes GeV^-1. Numerical hadronic approximations are frozen.
MESONS={'K':(.4976,.1552,7.773e16,.097,1,0),'Bd':(5.280,.1920,2.323e12,4.185,2,0),'Bs':(5.367,.2284,2.293e12,4.273,2,1)}
LEPTONS=[.000510999,.105658,1.77686]
CHANNELS=[('K_emu','K',0,1,4.7e-12),('Bd_emu','Bd',0,1,1.3e-9),('Bs_emu','Bs',0,1,7.2e-9),('Bd_etau','Bd',0,2,2.8e-5),('Bd_mutau','Bd',1,2,1.4e-5),('Bs_etau','Bs',0,2,1.4e-3),('Bs_mutau','Bs',1,2,4.2e-5),('Bd_ee','Bd',0,0,3e-9),('Bs_ee','Bs',0,0,11.2e-9),('Bd_mumu_loose','Bd',1,1,1e-8),('Bs_mumu_loose','Bs',1,1,1e-7)]

def baseline():
 paths={}
 for filename,key in [('neutrinos_VI_delivery_manifest.json','files'),('neutrinos_VI_baseline.json','historical_files')]:
  data=json.loads((O/filename).read_text(encoding='utf-8-sig'))
  for name,digest in data[key].items():assert sha(name)==digest,name;paths[name]=digest
  paths[str(O/filename)]=sha(O/filename)
 p=O/'neutrinos_delivery_VI_run1_output.txt';paths[str(p)]=sha(p)
 note=ROOT/'RESULTS_2026-09-18_flavour_VII.md';prefix=note.read_text(encoding='utf-8-sig').split(MARK)[0]+MARK
 out={'frozen_prefix_sha256':hashlib.sha256(prefix.encode()).hexdigest(),'historical_files':paths};dump('flavour_VII_baseline.json',out);print('BASELINE_FILES',len(paths),'FROZEN_PREFIX_SHA256',out['frozen_prefix_sha256'])

def coeff(L,R,eps):
 A=V@L;Me=A@De@R.conj().T;MD=A@MDphys
 Yl1=(u*MD-v*Me)/den;Yl2=(u*Me-v*MD)/den
 co=dict(Y1=(3*Yq1+Yl1)/4,Y2=(3*Yq2+Yl2)/4,Z1=(Yl1-Yq1)/eps,Z2=(Yl2-Yq2)/eps)
 norms={k:float(np.linalg.norm(z,2)) for k,z in co.items()}
 return norms,dict(A=A,Me=Me,MD=MD,MR=MR,**co)

def reconstruction(L,R,eps):
 norms,m=coeff(L,R,eps);A=m['A'];Me=m['Me'];MD=m['MD'];errs=[np.linalg.norm(A.conj().T@Me@R-De),np.linalg.norm(A.conj().T@MD-MDphys)]
 for x,B,C in [(-eps/4,Mu,Md),(3*eps/4,MD,Me)]:
  errs +=[np.linalg.norm(u*m['Y1']+v*m['Y2']+x*(u*m['Z1']+v*m['Z2'])-B),np.linalg.norm(v*m['Y1']+u*m['Y2']+x*(v*m['Z1']+u*m['Z2'])-C)]
 return max(errs)

def amplitudes(L,R,w=8000.):
 # Setting g4=1 is exact here: four vertices and MX^4 cancel the gauge coupling.
 gL=L/np.sqrt(2);gR=R/np.sqrt(2);pieces=[];rows=[]
 for name,meson,ii,jj,cap in CHANNELS:
  mass,f,tau,mq,a,b=MESONS[meson];complex_pieces=[];terms=[]
  for i,k in ([(ii,jj),(jj,ii)] if ii!=jj else [(ii,jj)]):
   mi,mj=LEPTONS[i],LEPTONS[k];fp=1-(mi+mj)**2/mass**2;fm=1-(mi-mj)**2/mass**2
   if fp<=0:continue
   pref=tau/(512*np.pi*w**4)*(mi+mj)**2*mass*f*f*np.sqrt(fp*fm)
   LL=gL[a,i]*gL[b,k].conjugate();RR=gR[a,i]*gR[b,k].conjugate();RL=gR[a,i]*gL[b,k].conjugate();LR=gL[a,i]*gR[b,k].conjugate()
   B=2*mass*mass/((mi+mj)*mq);a1=LL+RR-B*(RL+LR);a2=B*(RL-LR)
   z1=np.sqrt(pref*fm/cap)*a1;z2=np.sqrt(pref*fp/cap)*a2;complex_pieces.extend([z1,z2])
   terms.append(dict(i=i,j=k,LL=LL,RR=RR,RL=RL,LR=LR,B=B,a1=a1,a2=a2,BR=pref*(abs(a1)**2*fm+abs(a2)**2*fp)))
  ratio=float(sum(abs(z)**2 for z in complex_pieces));pieces.extend(complex_pieces)
  rows.append(dict(channel=name,BR=ratio*cap,screen=cap,ratio=ratio,terms=terms))
 return np.array(pieces),rows

def evaluate(L,R,eps,w=8000.):
 norms,m=coeff(L,R,eps);_,rates=amplitudes(L,R,w);recon=reconstruction(L,R,eps);unit=max(np.linalg.norm(U.conj().T@U-np.eye(3)) for U in [L,R]);score=max(z['ratio'] for z in rates)
 return dict(epsilon=eps,w_GeV=w,norms=norms,largest_norm=max(norms.values()),max_rate_ratio=score,w_minimum_from_declared_rates_GeV=w*score**.25,largest_channel=max(rates,key=lambda z:z['ratio'])['channel'],rates=rates,reconstruction_residual_GeV=recon,unitarity_residual=unit,accepted=bool(score<=1 and max(norms.values())<=lim*(1+1e-6) and recon<1e-10 and unit<1e-10)),m
