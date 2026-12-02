"""A frozen low-scale three-singlet construction; then conditional loop diagnostics."""
from neutrinos_model_VI import *
from benchmark_model_IV import tonp,mpstrings
baseline()
mp.mp.dps=90
D=mp.mpf;j=mp.j
s12,s23,s13=[mp.sqrt(D(str(x))) for x in I['PMNS_s2']]
c12,c23,c13=[mp.sqrt(1-x*x) for x in (s12,s23,s13)]
delta=mp.pi*177/180;ep=mp.exp(j*delta)
V=mp.matrix([[c12*c13,s12*c13,s13/ep],[-s12*c23-c12*s23*s13*ep,c12*c23-s12*s23*s13*ep,s23*c13],[s12*s23-c12*c23*s13*ep,-c12*s23-s12*c23*s13*ep,c23*c13]])
ml=[D('.01'),mp.sqrt(D('.01')**2+D('.0000749')),mp.sqrt(D('.01')**2+D('.002459'))]
a=[V[2,k]**2/ml[k] for k in range(3)];C=-a[2];r1,r2,c=abs(a[0]),abs(a[1]),abs(C)
assert abs(r1-r2)<c<r1+r2
opening=mp.acos((c*c+r1*r1-r2*r2)/(2*c*r1));A1=r1*mp.exp(j*(mp.arg(C)+opening));A2=C-A1
alpha=[mp.arg(A1/a[0]),mp.arg(A2/a[1]),mp.mpf(0)]
U=V*mp.diag([mp.exp(j*x/2) for x in alpha]);mnu=U.conjugate()*mp.diag([x*D('1e-9') for x in ml])*U.H
MN=D(3000);w=D(8000);big=D(108);MR=mp.matrix([[0,0,MN],[0,MN,0],[MN,0,0]])
f0=mp.sqrt(-MN*mnu[0,0]);f1=-MN*mnu[0,1]/f0
MD=mp.matrix([[-MN*mnu[0,2]/big,f0,0],[-MN*mnu[1,2]/big,f1,0],[-MN*mnu[2,2]/(2*big),0,big]])
res=mp.norm(mnu+MD*MR**-1*MD.T)/mp.norm(mnu)
minor=abs(mnu[0,0]*mnu[1,1]-mnu[0,1]**2)/mp.norm(mnu)**2
triangle_res=abs(sum(a[k]*mp.exp(j*alpha[k]) for k in range(3)))/(r1+r2+c)
assert res<D('1e-60')
full=mp.zeros(6)
for i in range(3):
 for k in range(3):
  full[i,k+3]=MD[i,k];full[k+3,i]=MD[i,k];full[i+3,k+3]=MR[i,k]
eig,T=mp.eighe(full.H*full);mass=[mp.sqrt(x) for x in eig]
for k in range(6):
 z=(T[:,k].T*full*T[:,k])[0]
 phase=mp.exp(-j*mp.arg(z)/2)
 for i in range(6):T[i,k]*=phase
fullres=mp.norm(T.T*full*T-mp.diag(mass))/mp.norm(full)
light=[mass[k]*D('1e9') for k in range(3)];rel=[abs(light[k]/ml[k]-1) for k in range(3)]
assert max(rel)<D('.01');assert fullres<D('1e-60')
# Exact symmetry-limit characteristic polynomial and nullity.
x=s.symbols('x');zero=s.zeros(6);zero[2,5]=zero[5,2]=108;zero[3,5]=zero[5,3]=3000;zero[4,4]=3000
char=s.factor(zero.charpoly(x).as_expr());assert char==x**3*(x-3000)*(x*x-3000**2-108**2)
# Fitted Wilson coefficients, using unchanged saved charged-fermion matrices.
old=np.load(O/'benchmark_IV_flavour.npz');Mu,Md,Me=[old[z] for z in ['Mu','Md','Me']]
md=tonp(MD);mr=tonp(MR);fEW=I['vEW']/np.sqrt(2);u=fEW/np.sqrt(1+I['ratio']**2);v=u*I['ratio'];den=u*u-v*v;eps=.1
Yq1=(u*Mu-v*Md)/den;Yq2=(u*Md-v*Mu)/den;Yl1=(u*md-v*Me)/den;Yl2=(u*Me-v*md)/den
co=dict(Y1=(3*Yq1+Yl1)/4,Y2=(3*Yq2+Yl2)/4,Z1=(Yl1-Yq1)/eps,Z2=(Yl2-Yq2)/eps,f_Delta=mr/float(w))
norms={k:float(np.linalg.norm(z,2)) for k,z in co.items()};limit=np.sqrt(4*np.pi);cutoff=float(w)/np.sqrt(eps)
fit=[]
for xl,A,B in [(-eps/4,Mu,Md),(3*eps/4,md,Me)]:
 fit += [np.linalg.norm(u*co['Y1']+v*co['Y2']+xl*(u*co['Z1']+v*co['Z2'])-A),np.linalg.norm(v*co['Y1']+u*co['Y2']+xl*(v*co['Z1']+u*co['Z2'])-B)]
assert max(norms.values())<limit;assert float(max(mass))<cutoff;assert max(fit)<1e-12
Theta=md@np.linalg.inv(mr);eta=Theta@Theta.conj().T/2
exact_eta=(tonp(T)[:3,3:]@tonp(T)[:3,3:].conj().T)/2
# MR Takagi basis is explicit and handles the exact threefold singular degeneracy.
sq=np.sqrt(2);TR=np.array([[0,1/sq,1j/sq],[1,0,0],[0,1/sq,-1j/sq]])
assert np.linalg.norm(TR.T@mr@TR-3000*np.eye(3))<1e-11
YD=(md/fEW)@TR;weights=np.real(np.diag(YD.conj().T@YD));ref=I['mh']**2/2
loops=[]
for scale in [8000.,3000.]:
 val=-np.sum(3000.**2*weights*(np.log(3000.**2/scale**2)-1))/(8*np.pi**2)
 slope=np.sum(3000.**2*weights)/(4*np.pi**2)
 loops.append(dict(mu_GeV=scale,delta_mass2_GeV2=val,log_scale_slope_GeV2=slope,threshold_ratio=abs(val)/ref,slope_ratio=abs(slope)/ref,both_at_most_10=bool(max(abs(val),abs(slope))/ref<=10)))
np.savez(O/'neutrinos_VI_matrices.npz',MR=mr,MD=md,mnu=tonp(mnu),PMNS=tonp(U),full=tonp(full),full_Takagi=tonp(T),MR_Takagi=TR,Theta=Theta,eta=eta,exact_eta=exact_eta,YD=YD,**co)
hp={'dps':90,'PMNS':mpstrings(U),'MD':mpstrings(MD),'MR':mpstrings(MR),'mnu':mpstrings(mnu),'full_Takagi':mpstrings(T),'masses_GeV':[str(z) for z in mass],'phases_rad':[str(z) for z in alpha]}
dump('neutrinos_VI_high_precision.json',hp)
out=dict(w_GeV=float(w),epsilon=eps,cutoff_GeV=cutoff,MR_masses_GeV=[3000]*3,dominant_Dirac_mass_GeV=108,Majorana_phases_degrees=[float(x*180/mp.pi) for x in alpha],triangle_sides=[float(r1),float(r2),float(c)],triangle_relative_residual=str(triangle_res),rank1_minor_relative_residual=str(minor),seesaw_relative_residual=str(res),full_Takagi_relative_residual=str(fullres),target_light_masses_eV=[float(z) for z in ml],full_light_masses_eV=[float(z) for z in light],relative_light_mass_deviations=[float(z) for z in rel],full_heavy_masses_GeV=[float(z) for z in mass[3:]],small_Dirac_column_norms_GeV=[float(mp.norm(MD[:,i])) for i in range(2)],symmetry_limit_characteristic_polynomial=str(char),symmetry_limit_nullity=6-zero.rank(),coupling_norms=norms,coupling_norm_limit=limit,charged_and_Dirac_reconstruction_max_abs_GeV=float(max(fit)),eta=eta,eta_tau_tau=float(eta[2,2].real),exact_half_heavy_projector_tau_tau=float(exact_eta[2,2].real),indicative_eta_tau_limit=.00089,indicative_eta_tau_screen_pass=bool(eta[2,2].real<.00089),neutrino_CW_weights=weights,neutrino_CW=loops,gauge_CW=gauge(float(w)),N1_tree_construction_pass=True,scope='Leading-seesaw fit, fixed-scale charged inputs, conditional one-loop coefficients; not a full RG, oscillation, or radiative mass fit.')
dump('neutrinos_VI_results.json',out);print(json.dumps(out,default=encode,indent=2));print('N1_TREE_CONSTRUCTION_PASS');print('NEUTRINOS_VI_COMPLETED')
