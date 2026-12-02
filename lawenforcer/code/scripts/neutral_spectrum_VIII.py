"""Finite-w neutral scalar block and explicitly partial leading-log sensitivity."""
from matching_model_VIII import *
from benchmark_model_IV import mpstrings,tonp
mp.mp.dps=80
note=ROOT/'RESULTS_2026-09-18_matching_VIII.md';content=note.read_text(encoding='utf-8-sig');assert content.count(MARK)==2
prefix=MARK.join(content.split(MARK)[:2])+MARK
dump('matching_VIII_supplement_baseline.json',{'frozen_through_second_marker_sha256':hashlib.sha256(prefix.encode()).hexdigest()})
a,ax,b,by,c,cz=s.symbols('a ax b by c cz',real=True)
us,vs,ws,rr,ll,ms=s.symbols('u v w rho lambda_H M2',positive=True,real=True)
f2=us*us+vs*vs;D=us*us-vs*vs
x=us+(a+s.I*ax)/s.sqrt(2);y=vs+(b+s.I*by)/s.sqrt(2);z=ws+(c+s.I*cz)/s.sqrt(2)
xx=s.expand(x*s.conjugate(x));yy=s.expand(y*s.conjugate(y));zz=s.expand(z*s.conjugate(z))
V=ll*(zz-ws*ws)**2+rr*((xx-vs*vs-D*zz/(ws*ws))**2+(yy-vs*vs)**2)+2*rr*s.expand((x*y-us*vs)*s.conjugate(x*y-us*vs))
V+=ms*zz/(f2*ws*ws)*(vs*vs*xx+us*us*yy-2*us*vs*s.re(s.expand(x*y)))
coords=[a,b,c,ax,by,cz];zero={q:0 for q in coords}
hessian=s.simplify(s.hessian(V,coords).subs(zero));gradient=[s.simplify(s.diff(V,q).subs(zero)) for q in coords]
assert gradient==[0]*6
rot=s.Matrix([[us/s.sqrt(f2),vs/s.sqrt(f2),0],[vs/s.sqrt(f2),-us/s.sqrt(f2),0],[0,0,1]])
even=s.simplify(rot*hessian[:3,:3]*rot.T)
expected=s.Matrix([[4*rr*f2,0,-4*rr*us*us*D/(s.sqrt(f2)*ws)],[0,ms+2*rr*f2,-4*rr*us*vs*D/(s.sqrt(f2)*ws)],[-4*rr*us*us*D/(s.sqrt(f2)*ws),-4*rr*us*vs*D/(s.sqrt(f2)*ws),4*ll*ws*ws+4*rr*D*D/(ws*ws)]])
assert s.simplify(even-expected)==s.zeros(3)
odd=hessian[3:,3:];Avec=s.Matrix([vs,us,0])/s.sqrt(f2)
assert s.simplify(odd*Avec-(ms+2*rr*f2)*Avec)==s.zeros(3,1)
assert s.simplify(odd*s.Matrix([us,-vs,0]))==s.zeros(3,1)
assert odd*s.Matrix([0,0,1])==s.zeros(3,1)
assert hessian[:3,3:]==s.zeros(3)
f=mp.mpf('246.22')/mp.sqrt(2);r=mp.mpf('.02');un=f/mp.sqrt(1+r*r);vn=un*r;wn=mp.mpf(8000);rhon=mp.mpf('125.20')**2/(4*f*f);lam=mp.mpf('.2');M2=mp.mpf(2000)**2;dd=un*un-vn*vn
E=mp.matrix([[4*rhon*f*f,0,-4*rhon*un*un*dd/(f*wn)],[0,M2+2*rhon*f*f,-4*rhon*un*vn*dd/(f*wn)],[-4*rhon*un*un*dd/(f*wn),-4*rhon*un*vn*dd/(f*wn),4*lam*wn*wn+4*rhon*dd*dd/(wn*wn)]])
evals,evec=mp.eigsy(E);assert min(evals)>0
massA2=M2+2*rhon*f*f;idx=max(range(3),key=lambda j:abs(evec[1,j]));split=(evals[idx]-massA2)/massA2
res=mp.norm(E*evec-evec*mp.diag(list(evals)))/mp.norm(E);assert res<mp.mpf('1e-70')
neutral=dict(even_mass2_GeV2=[str(x) for x in evals],even_masses_GeV=[float(mp.sqrt(x)) for x in evals],odd_physical_mass_GeV=float(mp.sqrt(massA2)),odd_inertia=[1,2,0],even_inertia=[3,0,0],predominantly_h2_mode_index=idx,h2_mass2_minus_A_mass2_GeV2=str(evals[idx]-massA2),fractional_h2_A_mass2_split=str(split),light_mass_shift_GeV=float(mp.sqrt(evals[0])-mp.mpf('125.20')),eigen_residual=str(res),even_eigenvectors=mpstrings(evec),symbolic_Hessian=hessian,symbolic_even_Higgs_basis=even,N3_pass=True)
dump('matching_VIII_finite_w_neutral.json',neutral)
# Deliberately partial two-loop-order leading log: no physical prediction is promoted.
prior=json.loads((O/'matching_VIII_neutral_doublet.json').read_text(encoding='utf-8'))
beta=complex(*prior['charged_fermion_Z5']['beta_Z5_charged_total']);ma=mp.sqrt(massA2)
change=beta*float(mp.log(ma/wn));d=mp.mpf(str(change.real))*2*f*f/massA2
F=lambda x:x*mp.log(mp.mpf(3000)**2/x)/(mp.mpf(3000)**2-x)
loops=np.load(O/'matching_VIII_neutral_doublet_matrices.npz');T=mp.matrix([[0,1/mp.sqrt(2),mp.j/mp.sqrt(2)],[1,0,0],[0,1/mp.sqrt(2),-mp.j/mp.sqrt(2)]])
keys=['original_VI']+[z['key'] for z in prior['old_meson_accepted_endpoints']];records=[];matrices={}
for key in keys:
    rho=loops['rho_nu' if key=='original_VI' else key+'_rho'];Y=rho@tonp(T)
    delta=Y@Y.T*3000/(32*np.pi**2)*float(F(massA2*(1+d))-F(massA2))
    val=np.linalg.norm(delta)*1e9
    records.append(dict(key=key,selected_leading_log_norm_eV=float(val),relative_to_tree=float(val/prior['original_VI']['tree_norm_eV'])))
    matrices[key+'_selected_leading_log']=delta
out=dict(boundary_Z5_at_w=0.,running_from_GeV=8000.,running_to_GeV=float(ma),charged_only_delta_Z5=change,fractional_mass2_split_probe=str(d),records=records,full_beta_or_two_loop_mass_prediction=False)
dump('matching_VIII_leading_log_probe.json',out)
np.savez_compressed(O/'matching_VIII_finite_w_and_probe_matrices.npz',even_Hessian=tonp(E),even_eigenvectors=tonp(evec),**matrices)
print('FINITE_W_NEUTRAL_SPECTRUM',json.dumps({k:v for k,v in neutral.items() if not k.startswith('symbolic_')},indent=2))
print('PARTIAL_LEADING_LOG_PROBE',json.dumps(out,default=encode,indent=2))
print('N3_FINITE_W_NEUTRAL_HESSIAN_PASS');print('N4_INFORMATIVE_NOT_A_FULL_TWO_LOOP_PREDICTION')
print('NEUTRAL_SPECTRUM_VIII_COMPLETED')
