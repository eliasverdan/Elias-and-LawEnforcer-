"""Exact scalar identities, mass matching, seesaw and collider screening."""
from benchmark_model_IV import *
from scipy.optimize import brentq
from dynamics_model_III import PB, norm2, dagger
baseline(); dump('benchmark_IV_inputs.json',I)
print('VERSIONS',np.__version__,s.__version__,mp.__version__)
u,v,rho,ld=s.symbols('u v rho lambda_d',positive=True)
x=s.symbols('x0:8',real=True)
p=s.zeros(2)
for z,basis in zip(x,PB):p+=z*basis
phi=s.diag(u,v)+p
# Independent expansion of the actual fixed-H potential; x=sqrt(2)*delta real field.
V=rho*norm2(dagger(phi)*phi-s.diag(u*u,v*v))+ld*norm2(s.Matrix([[phi.det()-u*v]]))
H=s.simplify(s.hessian(V,x).subs(dict.fromkeys(x,0))/2)
even=H.extract([0,6],[0,6]); odd=H.extract([1,7],[1,7]); charged=H.extract([2,4],[2,4])
assert even==s.Matrix([[4*rho*u*u+ld*v*v,ld*u*v],[ld*u*v,4*rho*v*v+ld*u*u]])
assert odd.det()==0 and s.expand(s.trace(odd)-ld*(u*u+v*v))==0
assert charged.det()==0 and s.expand(s.trace(charged)-2*rho*(u*u+v*v))==0
assert H.extract([3,5],[3,5]).det()==0
r1,r2=s.symbols('r1 r2',real=True)
r=s.Matrix([r1,r2]); gap=s.expand((r.T*even*r)[0]-2*rho*(u*r1+v*r2)**2)
positive=2*rho*(u*r1-v*r2)**2+ld*(v*r1+u*r2)**2
assert s.expand(gap-positive)==0
print('B1 EXACT_HESSIAN_AND_BOUND PASS; bound_gap =',positive)
dump('benchmark_IV_scalar_exact.json',{'basis':[str(p) for p in PB],'canonical_Hessian':H,'CP_even':even,'CP_odd':odd,'charged_real':charged,'bound_gap':positive})
f=I['vEW']/np.sqrt(2); un=f/np.sqrt(1+I['ratio']**2); vn=I['ratio']*un
ldn=I['lambda_d']
def even_num(rhon):return np.array([[4*rhon*un**2+ldn*vn**2,ldn*un*vn],[ldn*un*vn,4*rhon*vn**2+ldn*un**2]])
rhon=brentq(lambda z:np.linalg.eigvalsh(even_num(z))[0]-I['mh']**2,1e-8,1.,xtol=1e-14)
me2,re=np.linalg.eigh(even_num(rhon)); rh=re[:,0]
if np.dot(rh,[un,vn])<0:rh=-rh
kv=np.dot(rh,[un,vn])/f; mC=np.sqrt(2*rhon*f*f); mA=np.sqrt(ldn)*f
CKM=mixing(*I['CKM_s'],I['CKM_delta'])
PMNS=mixing(*np.sqrt(I['PMNS_s2']),np.deg2rad(I['PMNS_delta_degrees']))
Mu=np.diag(I['up']);Md=CKM@np.diag(I['down']);Me=np.diag(I['lepton']);MD=Mu.copy()
den=un**2-vn**2
Yq1=(un*Mu-vn*Md)/den;Yq2=(un*Md-vn*Mu)/den
Yl1=(un*MD-vn*Me)/den;Yl2=(un*Me-vn*MD)/den
eps=I['epsilon'];xq=-eps/4;xl=3*eps/4
Z1=(Yl1-Yq1)/eps;Z2=(Yl2-Yq2)/eps;Y1=(3*Yq1+Yl1)/4;Y2=(3*Yq2+Yl2)/4
reconstructed=[un*Y1+vn*Y2+xq*(un*Z1+vn*Z2),vn*Y1+un*Y2+xq*(vn*Z1+un*Z2),un*Y1+vn*Y2+xl*(un*Z1+vn*Z2),vn*Y1+un*Y2+xl*(vn*Z1+un*Z2)]
res=[np.linalg.norm(a-b)/np.linalg.norm(b) for a,b in zip(reconstructed,[Mu,Md,MD,Me])]
unitarity=[np.linalg.norm(a.conj().T@a-np.eye(3)) for a in [CKM,PMNS]]
assert max(res+unitarity)<1e-10
mp.mp.dps=90
Ump=tomp(PMNS);Dmp=tomp(MD)
light=[mp.mpf(str(I['m1_eV'])),mp.sqrt(mp.mpf(str(I['m1_eV']))**2+mp.mpf(str(I['dm21_eV2']))),mp.sqrt(mp.mpf(str(I['m1_eV']))**2+mp.mpf(str(I['dm31_eV2'])))]
mnu=Ump.conjugate()*mp.diag([z*mp.mpf('1e-9') for z in light])*Ump.H
MR=-Dmp.T*mnu**-1*Dmp
# High precision avoids squared-hierarchy loss in the lightest heavy singular value.
vals,W=mp.eighe(MR.H*MR); masses=[mp.sqrt(z) for z in vals]
C=W.T*MR*W
phases=mp.diag([mp.exp(-mp.j*mp.arg(C[k,k])/2) for k in range(3)])
T=W*phases;Takagi=T.T*MR*T
seesaw_res=mp.norm(-Dmp*MR**-1*Dmp.T-mnu)/mp.norm(mnu)
takagi_res=mp.norm(Takagi-mp.diag(masses))/mp.norm(MR)
sym_res=mp.norm(MR-MR.T)/mp.norm(MR)
assert max(seesaw_res,takagi_res,sym_res)<mp.mpf('1e-60')
MRnp=tonp(MR);Tnp=tonp(T);MN=np.array([float(z) for z in masses]);fD=MRnp/I['w']
norms={name:float(np.linalg.norm(mat,2)) for name,mat in [('Y1',Y1),('Y2',Y2),('Z1',Z1),('Z2',Z2),('f_Delta',fD)]}
control=abs(kv)>=.95 and max(norms.values())<np.sqrt(4*np.pi) and max(rhon,ldn,.2)<4*np.pi
A=(un*un+vn*vn)/den; B=2*un*vn/den
CR=(A*np.diag(I['up'])-B*CKM@np.diag(I['down']))/f
CL=(B*np.diag(I['up'])@CKM-A*np.diag(I['down']))/f
CRlepton=(A*MD-B*Me)/f
# Verify against original phi/tilde-phi vertices, including mass basis rotations.
assert np.linalg.norm(CR-(un*Yq1-vn*Yq2)/f)<1e-12
assert np.linalg.norm(CL-((vn*Yq1-un*Yq2).conj().T@CKM)/f)<1e-12
neutral_ratios={'up':f*np.diag(rh[0]*Yq1+rh[1]*Yq2)/I['up'],
                'down':f*np.diag(CKM.conj().T@(rh[1]*Yq1+rh[0]*Yq2))/I['down'],
                'lepton':f*np.diag(rh[1]*Yl1+rh[0]*Yl2)/I['lepton']}
def lam(a,b,c):return a*a+b*b+c*c-2*(a*b+a*c+b*c)
def t_width(mi,cR,cL):
 mt=I['mt_kin']
 if mi+mC>=mt:return 0.
 return np.sqrt(lam(mt*mt,mi*mi,mC*mC))/(32*np.pi*mt**3)*((abs(cR)**2+abs(cL)**2)*(mt*mt+mi*mi-mC*mC)+4*mt*mi*np.real(cR*np.conj(cL)))
topH=[t_width(m,CR[2,k],CL[2,k]) for k,m in enumerate([0.,0.,I['mb_kin']])]
xW=(I['MW']/I['mt_kin'])**2
topW=I['GF']*I['mt_kin']**3/(8*np.pi*np.sqrt(2))*(1-xW)**2*(1+2*xW) # summed down flavours
Br_t_bH=topH[2]/(topW+sum(topH))
def h_width(mi,mj,cR,cL,nc):
 if mi+mj>=mC:return 0.
 xi,xj=(mi/mC)**2,(mj/mC)**2
 return nc*mC/(16*np.pi)*np.sqrt(lam(1,xi,xj))*((abs(cR)**2+abs(cL)**2)*(1-xi-xj)-4*mi*mj/mC**2*np.real(cR*np.conj(cL)))
qwidth=np.array([[h_width(mi,mj,CR[i,j],CL[i,j],3) for j,mj in enumerate(I['down'])] for i,mi in enumerate(I['up'])])
lwidth=np.array([mC/(16*np.pi)*np.sum(abs(CRlepton[:,j])**2)*(1-(m/mC)**2)**2 for j,m in enumerate([.000511,.105658,1.77686])])
assert min(MN)>mC and mA>mC and min(np.sqrt(me2))>mC
htotal=qwidth.sum()+lwidth.sum();Br_tau=lwidth[2]/htotal;product=Br_t_bH*Br_tau
collider_pass=product<=I['charged_search_limit'] if 80<=mC<=160 else None
out={'rho':rhon,'u_GeV':un,'v_GeV':vn,'f_GeV':f,'b_alignment':den/I['w']**2,
     'CP_even_masses_GeV':np.sqrt(me2),'CP_even_light_vector':rh,'mA_GeV':mA,'mC_GeV':mC,'kappa_V':kv,
     'charged_bound_for_kappa095_GeV':I['mh']/.95,'Yukawa_spectral_norms':norms,'tree_coefficient_screen_pass':control,
     'mass_reconstruction_residuals':res,'mixing_unitarity_residuals':unitarity,
     'light_neutrino_masses_eV':[float(z) for z in light],'heavy_neutrino_masses_GeV':MN,
     'seesaw_relative_residual':str(seesaw_res),'Takagi_relative_residual':str(takagi_res),'MR_symmetry_residual':str(sym_res),
     'heavy_light_mixing_norm':float(mp.norm(Dmp*MR**-1)),
     'neutral_Higgs_fermion_ratios':neutral_ratios,
     'top_to_H_down_widths_GeV':topH,'top_to_W_width_GeV':topW,'BR_top_bH':Br_t_bH,
     'H_quark_widths_GeV':qwidth,'H_lepton_widths_GeV':lwidth,'H_total_two_body_width_GeV':htotal,
     'BR_H_tau_nu':Br_tau,'BR_product':product,'collider_screen_pass':collider_pass,'ratio_to_weakest_limit':product/I['charged_search_limit']}
dump('benchmark_IV_tree.json',out)
dump('benchmark_IV_neutrino_high_precision.json',{'precision_digits':mp.mp.dps,'mnu_GeV':mpstrings(mnu),'MR_GeV':mpstrings(MR),'Takagi_unitary':mpstrings(T),'heavy_masses_GeV':[str(z) for z in masses]})
np.savez(O/'benchmark_IV_flavour.npz',Mu=Mu,Md=Md,Me=Me,MD=MD,CKM=CKM,PMNS=PMNS,Y1=Y1,Y2=Y2,Z1=Z1,Z2=Z2,Yq1=Yq1,Yq2=Yq2,Yl1=Yl1,Yl2=Yl2,MR=MRnp,Takagi=Tnp,MN=MN,f_Delta=fD,CR=CR,CL=CL,CRlepton=CRlepton,scalar_Hessian=np.array(H.subs({u:un,v:vn,rho:rhon,ld:ldn})).astype(float))
print(json.dumps(out,default=encode,indent=2))
print('B2 TREE_MATCHING_AND_COEFFICIENT_SCREEN', 'PASS' if control else 'FAIL')
print('B3 PHENOMENOLOGICAL_SCREEN', 'PASS' if collider_pass else 'FAIL')
print('TREE_SCRIPT_COMPLETED')
