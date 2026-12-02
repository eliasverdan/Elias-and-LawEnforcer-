"""Positive decoupling interaction, exact all-field vacuum and threshold checks."""
from repair_model_V import *
from dynamics_model_III import B,PB,HB,E,dagger,norm2,inner,partial_c,gram,coord,variation,GG
baseline()
u,v,w,t,r1,r2=s.symbols('u v w t r1 r2',positive=True)
C=s.diag(u*u*t-(u*u-v*v)*r1,u*u*t-(u*u-v*v)*r2)
detdiff=s.factor((C.det()-u*u*v*v*t*t-(u*u-v*v)**2*r1*r2).subs(t,r1+r2));assert detdiff==0
un,vn,wn=s.Integer(2),s.Integer(1),s.Integer(3);f2=un**2+vn**2;D=un**2-vn**2;M2=s.Integer(4)
c=M2/(f2*wn**2);H0=wn*E(8,6,6);phi0=s.diag(un,vn)
def dec(phi,H):
 P=dagger(phi)*phi;G=H*dagger(H);tt=s.trace(G);R=partial_c(G)
 return s.expand(c*(un**2*tt*s.trace(P)-D*s.trace(P*R)-2*un*vn*tt*s.re(phi.det())))
def jac(p,h):
 values=[wn*(vn*p[0,0]-un*s.conjugate(p[1,1])),wn*(vn*p[1,0]+un*s.conjugate(p[0,1]))-D*h[6,7]]
 values += [D*h[i,j] for i in [1,3,5,7] for j in range(8) if (i,j)!=(7,6)]
 return s.Matrix(values)
J=[jac(p,h) for p,h in B];Hdec=2*c*gram(J)
Hprior=readmat('dynamics_III_joint_hessian.json')+readmat('dynamics_III_hessian_determinant.json')
Hfull=Hprior+Hdec;metric=readmat('dynamics_III_kinetic_gram.json');orbit=readmat('dynamics_III_joint_orbit.json')
assert Hfull*orbit==s.zeros(80,21) and Hfull.rank()==68 and orbit.rank()==12
S=np.diag(1/np.sqrt(2*np.array(metric.diagonal(),float).ravel()))
eigen=np.linalg.eigvalsh(S@np.array(Hfull,float)@S)
assert np.sum(eigen>1e-8)==68 and np.max(abs(eigen[:12]))<1e-12
z=s.symbols('z',real=True);directional=[]
for k in range(8):
 cs=[s.Integer((i*(k+3)+k*k)%7-3) for i in range(80)]
 pp=sum((a*p for a,(p,h) in zip(cs,B)),s.zeros(2));hh=sum((a*h for a,(p,h) in zip(cs,B)),s.zeros(8))
 poly=s.Poly(dec(phi0+z*pp,H0+z*hh),z);expect=(s.Matrix(cs).T*Hdec*s.Matrix(cs))[0]
 assert poly.nth(0)==0 and poly.nth(1)==0 and 2*poly.nth(2)==expect
 directional.append({'direction':cs,'polynomial':str(poly.as_expr()),'hessian_form':str(expect)})
dump('repair_V_full_Hessian.json',sparse(Hfull));dump('repair_V_dec_Hessian.json',sparse(Hdec))
dump('repair_V_dec_jacobian.json',sparse(s.Matrix.hstack(*J)))
dump('repair_V_directional_checks.json',directional)
print('R1 EXACT_GLOBAL_POSITIVITY_IDENTITY PASS; FULL_INERTIA 68 12 0; DIRECTION_CHECKS',len(directional))
# Direct general phi-polynomial identity at H0 in symbolic u,v.
x=s.symbols('x0:8',real=True);phi=s.zeros(2)
for a,b in zip(x,PB):phi+=a*b
rho,ms=s.symbols('rho M2',positive=True);f2=u*u+v*v
P=dagger(phi)*phi;eps2=s.Matrix([[0,1],[-1,0]])
A=phi[:,0];Bc=eps2*phi[:,1].conjugate()
h1=(u*A+v*Bc)/s.sqrt(f2);h2=(v*A-u*Bc)/s.sqrt(f2)
Vold=rho*norm2(P-s.diag(u*u,v*v))+2*rho*norm2(s.Matrix([[phi.det()-u*v]]))
Vnewdec=ms/f2*(v*v*P[0,0]+u*u*P[1,1]-2*u*v*s.re(phi.det()))
Vh=rho*(norm2(h1)+norm2(h2)-f2)**2+(ms+2*rho*f2)*norm2(h2)
assert s.simplify(s.expand(Vold+Vnewdec-Vh))==0
# Exact light-Higgs alignment, using the unchanged input Yukawa matrices.
f=I['vEW']/np.sqrt(2);un=float(f/np.sqrt(1+I['ratio']**2));vn=un*I['ratio'];M=2000.
rhon=I['mh']**2/(4*f*f);heavy=np.sqrt(M*M+2*rhon*f*f);lightvec=np.array([un,vn])/f
F=np.load(O/'benchmark_IV_flavour.npz');Up=f*(lightvec[0]*F['Yq1']+lightvec[1]*F['Yq2'])
Down=f*F['CKM'].conj().T@(lightvec[1]*F['Yq1']+lightvec[0]*F['Yq2'])
Lep=f*(lightvec[1]*F['Yl1']+lightvec[0]*F['Yl2'])
res=[np.linalg.norm(mat-np.diag(masses))/np.linalg.norm(masses) for mat,masses in [(Up,I['up']),(Down,I['down']),(Lep,I['lepton'])]]
ratios=[np.diag(mat)/masses for mat,masses in [(Up,I['up']),(Down,I['down']),(Lep,I['lepton'])]]
assert max(res)<1e-10 and max(np.max(abs(z-1)) for z in ratios)<1e-10
# Scalar one-loop coefficient and scale slope, independently differentiated.
p1,mass,mu,rr=s.symbols('p1 M mu rho',positive=True);zz=mass**2+2*rr*p1
V1=4*zz**2*(s.log(zz/mu**2)-s.Rational(3,2))/(64*s.pi**2)
delta=s.simplify(s.diff(V1,p1).subs(p1,0));expect=rr*mass**2*(s.log(mass**2/mu**2)-1)/(4*s.pi**2)
assert s.simplify(delta-expect)==0
delta_num=-rhon*M*M/(4*np.pi**2);slope=-rhon*M*M/(2*np.pi**2);ref=I['mh']**2/2
# Charged mixing restores the finite-H gauge orbit, as in III/IV.
finite=(un*un-vn*vn)**2/(2*I['w']**2*f*f)
out={'rho':rhon,'lambda_d':2*rhon,'M_input_GeV':M,'w_GeV':I['w'],
 'light_mass_GeV':I['mh'],'four_heavy_bidoublet_masses_GeV':[heavy]*4,
 'kappa_V':float(np.dot(lightvec,[un,vn])/f),'light_Yukawa_ratios':ratios,
 'Yukawa_matrix_relative_residuals':res,'BR_top_bH':0.,'only_previous_top_channel_removed':True,
 'finite_w_charged_relative_mass2_correction':finite,
 'decoupling_quartic_coefficients_t_p_PR_t_ReDet':[M*M*un*un/(f*f*I['w']**2),-M*M*(un*un-vn*vn)/(f*f*I['w']**2),-2*M*M*un*vn/(f*f*I['w']**2)],
 'full_exact_test_inertia':[68,12,0],'full_zero_residual':float(np.max(abs(eigen[:12]))),
 'full_min_positive_mass2':float(eigen[12]),'V_dec_Hessian_rank':Hdec.rank(),
 'heavy_doublet_threshold_mass2_GeV2':delta_num,'heavy_doublet_scale_slope_GeV2':slope,
 'threshold_over_EW':abs(delta_num)/ref,'slope_over_EW':abs(slope)/ref,
 'heavy_doublet_diagnostic_pass':bool(max(abs(delta_num),abs(slope))/ref<=10),
 'scalar_loop_symbolic_coefficient':delta,
 'Higgs_basis_potential':'rho (|h1|^2+|h2|^2-f^2)^2 + (M^2+2rho f^2)|h2|^2'}
dump('repair_V_scalar.json',out)
np.savez(O/'repair_V_scalar_matrices.npz',canonical_Hessian=S@np.array(Hfull,float)@S,eigenvalues=eigen,light_vector=lightvec,light_Up_vertex_times_vEW=Up,light_Down_vertex_times_vEW=Down,light_Lepton_vertex_times_vEW=Lep)
print(json.dumps(out,default=encode,indent=2));print('SCALAR_REPAIR_V_COMPLETED')
