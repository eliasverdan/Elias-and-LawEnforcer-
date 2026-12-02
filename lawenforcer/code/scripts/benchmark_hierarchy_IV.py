"""Control finite-H mixing neglected in the leading hierarchy expansion."""
from benchmark_model_IV import *
from dynamics_model_III import dagger, norm2, partial_c
T=json.loads((O/'benchmark_IV_tree.json').read_text(encoding='utf-8'))
u,v,w,b,rho,lh=s.symbols('u v w b rho lambda_H',positive=True)
x,y,z,ep=s.symbols('x y z epsilon',real=True)
H0=s.zeros(8);H0[6,6]=w
hh=s.zeros(8);hh[6,7]=hh[7,6]=z/s.sqrt(2)
phi0=s.diag(u,v);pp=s.Matrix([[0,x],[y,0]])
# This real slice has the same rank-one Hermitian charged form as the complex fields.
linP=dagger(pp)*phi0+dagger(phi0)*pp
linR=partial_c(hh*dagger(H0)+H0*dagger(hh))
q=s.expand(rho*norm2(linP-b*linR))
assert s.simplify(q-2*rho*(u*x+v*y-b*w*z/s.sqrt(2))**2)==0
MC=s.hessian(q,[x,y,z])/2
assert s.simplify(s.trace(MC)-(2*rho*(u*u+v*v)+rho*b*b*w*w))==0
assert MC.rank()==1
# Neutral coordinates are real canonical fields (delta scalar = field/sqrt(2)).
a,c,h,ld=s.symbols('a c h lambda_d',real=True)
pp=s.diag(a,c)/s.sqrt(2);hh=s.zeros(8);hh[6,6]=h/s.sqrt(2)
linP=dagger(pp)*phi0+dagger(phi0)*pp
linR=partial_c(hh*dagger(H0)+H0*dagger(hh))
q=lh*(s.sqrt(2)*w*h)**2+rho*norm2(linP-b*linR)+ld*(v*a+u*c)**2/2
MN=s.simplify(s.hessian(q,[a,c,h]))
assert MN[0,2]==-4*rho*u*b*w
assert s.simplify(MN[2,2]-4*lh*w*w-4*rho*b*b*w*w)==0
un,vn,wn,rn,bn=T['u_GeV'],T['v_GeV'],I['w'],T['rho'],T['b_alignment']
C=4*I['lambda_H']*wn**2+4*rn*bn**2*wn**2
mix=-4*rn*un*bn*wn
upper=T['CP_even_masses_GeV'][1]**2
neutral_bound=mix*mix/(C-upper)
charged_relative=bn*bn*wn*wn/(2*(un*un+vn*vn))
assert neutral_bound/I['mh']**2<1e-20 and charged_relative<1e-20
out={'charged_canonical_matrix':MC,'neutral_canonical_matrix':MN,
 'charged_relative_squared_mass_correction':charged_relative,
 'neutral_light_squared_mass_shift_upper_bound_GeV2':neutral_bound,
 'neutral_relative_squared_mass_shift_bound':neutral_bound/I['mh']**2,
 'benchmark_hierarchy_approximation_pass':True}
dump('benchmark_IV_hierarchy.json',out)
print(json.dumps(out,default=encode,indent=2));print('B1a FINITE_HIERARCHY_CHECK PASS')

