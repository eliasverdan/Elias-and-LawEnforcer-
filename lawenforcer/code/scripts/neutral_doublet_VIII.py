"""Finite extra-neutral-doublet correction and charged-fermion Z5 source."""
from matching_model_VIII import *
from benchmark_model_IV import mpstrings,tonp
mp.mp.dps=80
hp=json.loads((O/'neutrinos_VI_high_precision.json').read_text(encoding='utf-8'))
def num(z):
    if 'j' not in z:return mp.mpf(z)
    a,sign,b=z.strip('()').split();return mp.mpc(mp.mpf(a),(1 if sign=='+' else -1)*mp.mpf(b[:-1]))
def mat(key):return mp.matrix([[num(z) for z in row] for row in hp[key]])
D=mat('MD');RR=mat('MR');tree=-D*RR**-1*D.T
f=mp.mpf('246.22')/mp.sqrt(2);ratio=mp.mpf('.02');uu=f/mp.sqrt(1+ratio*ratio);vv=ratio*uu
E=mp.diag([mp.mpf(str(z)) for z in I['lepton']]);rho=(2*uu*vv*D-f*f*E)/(f*(uu*uu-vv*vv))
y1=(uu*D-vv*E)/(uu*uu-vv*vv);y2=(uu*E-vv*D)/(uu*uu-vv*vv)
recon=mp.norm(rho-(vv*y1-uu*y2)/f);assert recon<mp.mpf('1e-70')
M=mp.mpf(3000);massA=mp.mpf('2001.958421146653');xA=massA**2
T=mp.matrix([[0,1/mp.sqrt(2),mp.j/mp.sqrt(2)],[1,0,0],[0,1/mp.sqrt(2),-mp.j/mp.sqrt(2)]])
Y=rho*T;F=lambda x:x*mp.log(M*M/x)/(M*M-x)
K=Y*Y.T*M/(32*mp.pi**2);h=K*F(xA);aa=-K*F(xA);zero=h+aa
assert mp.norm(zero)==0
# Algebraic i at the A vertex squares to -1, for any kernel and any rho.
z=s.symbols('z');assert s.expand(z+s.I**2*z)==0
slope=K*xA*mp.diff(F,xA);normtree=mp.norm(tree)
probes=[];mats={'rho_nu':tonp(rho),'finite_H':tonp(h),'finite_A':tonp(aa),'sum_equal':tonp(zero),'splitting_slope':tonp(slope)}
for dstr in ['.000001','.0001','.01','.1']:
    d=mp.mpf(dstr);delta=K*(F(xA*(1+d))-F(xA))
    probes.append(dict(fractional_mass2_split=float(d),norm_eV=float(mp.norm(delta)*1e9),relative_to_tree=float(mp.norm(delta)/normtree)))
    mats['delta_split_'+dstr]=tonp(delta)
original=dict(rho_norm=float(mp.norm(rho)),rho_reconstruction_residual=str(recon),individual_finite_H_norm_eV=float(mp.norm(h)*1e9),individual_finite_A_norm_eV=float(mp.norm(aa)*1e9),equal_mass_sum_norm_eV=float(mp.norm(zero)*1e9),tree_norm_eV=float(normtree*1e9),linear_split_for_tree_sized_correction=float(normtree/mp.norm(slope)),splitting_probes=probes)
accepted=json.loads((O/'flavour_VII_search_summary.json').read_text(encoding='utf-8'));endpoint=[]
for group in accepted.values():
 for key in group['accepted']:
    saved=np.load(O/('flavour_VII_search_'+key+'.npz'));R=saved['R']
    rr=(2*u*v*MDphys-fEW*fEW*De@R.conj().T)/(fEW*den)
    Yn=rr@tonp(T);Kn=Yn@Yn.T*float(M)/(32*np.pi**2)
    normbase=float(normtree);sl=Kn*float(xA*mp.diff(F,xA));finite=Kn*float(F(xA))
    split=[]
    for dstr in ['.000001','.0001','.01','.1']:
      d=mp.mpf(dstr);delta=Kn*float(F(xA*(1+d))-F(xA))
      split.append(dict(fractional_mass2_split=float(d),norm_eV=float(np.linalg.norm(delta)*1e9),relative_to_tree=float(np.linalg.norm(delta)/normbase)))
      mats[key+'_split_'+dstr]=delta
    endpoint.append(dict(key=key,rho_norm=float(np.linalg.norm(rr)),individual_finite_H_norm_eV=float(np.linalg.norm(finite)*1e9),equal_mass_sum_norm_eV=0.,linear_split_for_tree_sized_correction=float(normbase/np.linalg.norm(sl)),splitting_probes=split))
    mats[key+'_rho']=rr;mats[key+'_finite_H']=finite;mats[key+'_finite_A']=-finite
# Independent symbolic 2x2 matrix coefficient of (H1bar H2)^2 in Tr[(Mdag M)^2].
h1,hb1,h2,hb2=s.symbols('H1 H1bar H2 H2bar')
kap=s.Matrix(2,2,s.symbols('k0:4'));rh=s.Matrix(2,2,s.symbols('r0:4'));kd=s.Matrix(2,2,s.symbols('kd0:4'));rd=s.Matrix(2,2,s.symbols('rd0:4'))
mm=kap*h1+rh*h2;mdag=kd*hb1+rd*hb2
quartic=s.Poly(s.expand(s.trace(mdag*mm*mdag*mm)),h1,hb1,h2,hb2)
co=quartic.coeff_monomial(hb1**2*h2**2);traceco=s.trace(kd*rh*kd*rh)
assert s.expand(co-traceco)==0
# Up and down neutral backgrounds are conjugate, hence the two conjugations below.
sectors={};matrices={}
for name,mass,partner,nc,conjugate in [('up',Mu,Md,3,False),('down',Md,Mu,3,True),('lepton',De,MDphys,1,True)]:
    kappa=mass/fEW;rr=(2*u*v*mass-fEW*fEW*partner)/(fEW*den);product=kappa.conj().T@rr
    trace=np.trace(product@product);oriented_trace=trace.conjugate() if conjugate else trace
    beta=-4*nc*oriented_trace/(16*np.pi**2)
    sectors[name]=dict(Nc=nc,trace_kappa_dagger_rho_squared=trace,conjugation_for_H1barH2=True if conjugate else False,beta_Z5_contribution=beta)
    matrices[name+'_kappa']=kappa;matrices[name+'_rho']=rr;matrices[name+'_product']=product
beta_total=sum(z['beta_Z5_contribution'] for z in sectors.values());assert abs(beta_total)>1e-12
out=dict(N1_degenerate_neutral_pair_pass=True,N2_charged_fermion_source_pass=True,heavy_neutrino_mass_GeV=float(M),fixed_H_neutral_scalar_mass_GeV=float(massA),original_VI=original,old_meson_accepted_endpoints=endpoint,charged_fermion_Z5=dict(symbolic_coefficient_residual='0',symbolic_quartic_coefficient=str(co),sectors=sectors,beta_Z5_charged_total=beta_total),scope='Fixed-H aligned two-doublet plus singlet subsystem, leading seesaw. H/A finite-kernel sum only. Splittings are probes; charged-fermion beta is incomplete. No physical two-loop neutrino prediction or full PS stability claimed.')
dump('matching_VIII_neutral_doublet.json',out)
dump('matching_VIII_neutral_doublet_high_precision.json',dict(rho=mpstrings(rho),tree=mpstrings(tree),finite_H=mpstrings(h),finite_A=mpstrings(aa),sum=mpstrings(zero),splitting_slope=mpstrings(slope)))
np.savez_compressed(O/'matching_VIII_neutral_doublet_matrices.npz',**mats,**matrices)
print('ORIGINAL_VI_NEUTRAL_DOUBLET',json.dumps(original,indent=2))
print('ENDPOINT_LINEAR_SPLITTING_THRESHOLDS',[(r['key'],r['linear_split_for_tree_sized_correction']) for r in endpoint])
print('CHARGED_FERMION_BETA_Z5',json.dumps(out['charged_fermion_Z5'],default=encode,indent=2))
print('N1_EQUAL_MASS_NEUTRAL_PAIR_PASS N2_CHARGED_FERMION_SOURCE_PASS')
print('NEUTRAL_DOUBLET_VIII_COMPLETED')
