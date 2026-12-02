"""Exact matching and field map for the canonical Higgs route (2026-09-21)."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'_deps'))
import sympy as sp
import json
from dynamics_model_III import DE, E

OUT=Path('../results')
record={}
checks={}

def show(name,value):
    record[name]=str(value)
    print(name,'=',value,flush=True)

def check(name,residual):
    residual=sp.simplify(residual)
    checks[name]=(residual==0)
    show(name+'_residual',residual)

h,s,v,w=sp.symbols('h s v w',positive=True)
L,P,S=sp.symbols('lambda_h lambda_hs lambda_s',real=True)
muH,muS=sp.symbols('muH2 muS2',real=True)
V=-(muH*h*h+muS*s*s)/2+(L*h**4+2*P*h*h*s*s+S*s**4)/4
s2=(muS-P*h*h)/S
Veff=sp.expand(V).xreplace({s**4:s2**2,s**2:s2}).expand()
check('A1_reduced_quartic',4*Veff.coeff(h,4)-(L-P*P/S))
Hess=sp.hessian(V,(h,s)).subs({h:v,s:w,muH:L*v*v+P*w*w,muS:P*v*v+S*w*w})
show('stationary_Hessian',Hess)
show('stationary_determinant',sp.factor(Hess.det()))
check('A1_Schur_complement',Hess[0,0]-Hess[0,1]**2/Hess[1,1]-2*v*v*(L-P*P/S))
g,n=sp.symbols('g n',positive=True)
bound={L:4*g*g*(3+n*n)/(3+n)**2,P:8*g*g*n/(3+n),S:8*g*g}
check('A1_spectral_boundary',sp.factor((L-P*P/S).subs(bound))-4*g*g*(3-n*n)/(3+n)**2)
show('bounded_quartic_condition','lambda_h>0, lambda_s>0, lambda_hs > -sqrt(lambda_h*lambda_s); positive portal has no upper bound for copositivity')
show('local_mixed_vacuum_condition','lambda_h>0, lambda_s>0, lambda_h*lambda_s-lambda_hs^2>0, with positive v^2,w^2 and stationary masses')

a,b,z=sp.symbols('a b z',real=True)
phi=sp.diag(a,b);major=z*E(8,6,6)
D=DE(phi,major);D2=D*D
T2=sp.expand(sp.trace(D2));T4=sp.expand(sp.trace(D2*D2))
show('D1_trace2',T2);show('D1_trace4',T4)
check('D1_trace2_formula',T2-16*(a*a+b*b)-2*z*z)
check('D1_trace4_formula',T4-16*(a**4+b**4)-8*a*a*z*z-2*z**4)
k=sp.symbols('k',real=True)
normalized={a:h/4,b:k/4,z:s/sp.sqrt(2)}
check('D1_Frobenius_canonical_metric',T2.subs(normalized)-h*h-k*k-s*s)
V4=sp.expand(4*g*g*T4.subs(normalized))
show('D1_normalized_spectral_quartic',V4)
check('D1_h_portal',2*V4.coeff(h,2).coeff(s,2)-2*g*g)
check('D1_k_portal',2*V4.coeff(k,2).coeff(s,2))
check('D1_h_quartic',4*V4.coeff(h,4)-g*g)
check('D1_s_quartic',4*V4.coeff(s,4)-8*g*g)
show('normalization_scope','This uses the established spectral trace kinetic convention 1/2 Tr(dPhi)^2. It is not the independently chosen EFT kinetic metric Tr(dphi^dagger dphi)+Tr(dH^dagger dH).')

c2,c4,eps=sp.symbols('c2 c4 eps',positive=True)
DZ=DE(sp.zeros(2),z*E(8,6,6)+eps*E(8,0,0));DZ2=DZ*DZ
VZ=sp.expand(c4*sp.trace(DZ2*DZ2)-c2*sp.trace(DZ2))
quadZ=sp.expand(VZ).coeff(eps,2).subs(z*z,c2/(2*c4))
check('D2_transverse_instability',quadZ+2*c2)
show('D2_transverse_quadratic_coefficient',quadZ)
common=sp.symbols('m_common_squared',real=True)
ma=common+2*g*g*w*w;mb=common
show('D2_portal_doublet_mass_squared',ma)
show('D2_uncoupled_doublet_mass_squared',mb)
show('D2_partner_when_portal_doublet_tuned_massless',mb.subs(common,-2*g*g*w*w))
check('D2_splitting',ma-mb-2*g*g*w*w)
q=sp.symbols('q',nonnegative=True)
show('D3_projected_portal_if_light_direction_is_changed',2*g*g*q)
show('D3_projected_quartic_if_light_direction_is_changed',g*g*(q*q+(1-q)**2))
show('D3_projected_tree_threshold_shift',g*g*q*q/2)
show('D3_projection_scope','q is the squared overlap with the portal-coupled doublet. It is an extra vacuum/mass-matrix input unless derived. At q=0 the tree singlet correction vanishes. At q=1 it is the usual n=1 canonical correction. Generic running can generate additional interactions, so tree zero is not an all-orders theorem.')
record['checks']=checks
OUT.joinpath('canonical_higgs_geometry.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
print('CHECKS',json.dumps(checks),flush=True)
if not all(checks.values()):raise SystemExit('An exact frozen identity FAILED')

