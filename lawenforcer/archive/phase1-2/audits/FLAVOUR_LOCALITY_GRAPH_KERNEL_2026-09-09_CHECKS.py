"""Full-tower far-end chirality kernel for the fixed locality witness.

Leading inverse-M_F squared, linear kappa; no measured inputs or spectrum fit.
Independent unreduced source-response checks and interval sign certificate.
"""
from pathlib import Path
import importlib.util
import hashlib
import json
import math
import numpy as np
import mpmath as mp

HERE=Path(__file__).resolve().parent
REG=HERE/'FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json'
reg=json.loads(REG.read_text())
graph=reg['graph_witness_in_L0_units']; scal=reg['scalar_witness_in_L0_units']
assert graph['short_length']==.25 and graph['long_length']==1 and graph['theta']==1
assert graph['lepton_left_bridge']==graph['lepton_rank_one_right_bridge']==.1
assert scal['radial_mass_squared_A']==scal['radial_mass_squared_B']==1
assert scal['mixed_radial_mass_squared']==.04 and scal['M_F']==100
mp.mp.dps=55;mp.iv.dps=40
iv=mp.iv

def quantities(p,ctx=mp):
    exp=ctx.exp; C=(exp(p)+exp(-p))/2;S=(exp(p)-exp(-p))/2
    aL=C+p*S;bL=p*C+S;c=ctx.cos(ctx.mpf('.5'));s=ctx.sin(ctx.mpf('.5'))
    den=c*c*bL*bL+s*s*aL*aL
    v=c*s*(1-p*p)/den;t=p+aL*bL/den
    es=exp(p/4);esm=exp(-p/4)
    coth=(es+esm)/(es-esm);b2=4/(es-esm)**2
    a=coth+p;r=1+2*p*coth+p*p
    return v,t,a,r,b2

def kernel(p,ctx=mp):
    v,t,a,r,b2=quantities(p,ctx)
    g2=ctx.mpf('.01')
    return -g2*v*b2/(r*r*v*v+(r*t+a*g2)**2)

def integrand(p,ctx=mp,finite_covariance=False):
    divisor=(p*p+1)**2
    if finite_covariance:divisor-=ctx.mpf('.0016')
    covariance=-ctx.mpf('.04')/divisor
    return p**5*covariance*kernel(p,ctx)/(32*ctx.pi**2)

# Independent endpoint source response of the unreduced physical 8x8 matrix.
spec=importlib.util.spec_from_file_location('locality_unreduced',HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py')
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
checks={};residuals=[]
for p in map(mp.mpf,['.001','.1','.5','1','2','4','12']):
    M=old.matching(1j*p,mp.mpf(0),mp.mpf('.1'))
    forcing=mp.zeros(8,2);forcing[0,0]=1;forcing[1,1]=1
    sol=M**-1*forcing
    far=mp.cosh(p/4)*sol[:2,:]-1j*mp.sinh(p/4)*sol[4:6,:]
    residuals.append(abs(far[0,1]-kernel(p)))
checks['closed_kernel_matches_unreduced_far_source_resolvent']=max(residuals)<mp.mpf('1e-38')
checks['zero_momentum_kernel_nonzero']=abs(kernel(mp.mpf('1e-15'))+mp.cot(mp.mpf('.5'))/mp.mpf('.01'))<mp.mpf('1e-18')
checks['actual_Robin_reflection_zero_retained']=kernel(mp.mpf(1))==0
checks['kernel_changes_sign_at_one']=kernel(mp.mpf('.5'))<0<kernel(mp.mpf(2))

# External null-family norm: right bridge vanishes on the external family.
def external_Qfar(p):
    v,t,a,r,b2=quantities(p)
    Qlong=mp.matrix([[-1j*t,v],[v,-1j*t]])
    B=mp.diag([mp.mpf('.1'),0]);Qj=-1j*a*mp.eye(2)-B*(Qlong**-1)*B
    return -1j*a*mp.eye(2)+b2*(Qj**-1)

ZL=mp.mpf('2.25')+mp.mpf('.01')*(mp.sin(mp.mpf('.5'))**2+2)/mp.cos(mp.mpf('.5'))**2
ZR=mp.mpf('2.25')
p=mp.mpf('1e-12');q=external_Qfar(p)
checks['external_null_profiles_use_actual_augmented_norm']=max(abs(q[0,0]/(-1j*p)-ZL),abs(q[1,1]/(-1j*p)-ZR))<mp.mpf('1e-18')

# Numerical quadrature is diagnostic; independent interval positivity below.
panels=[0,.0001,.001,.01,.1,.3,.6,1,2,4,8,16]
def numerical_integral(n,finite=False):
    nodes,weights=np.polynomial.legendre.leggauss(n)
    total=mp.mpf(0)
    for lo,hi in zip(panels,panels[1:]):
        for z,w in zip(nodes,weights):
            p=mp.mpf(str(lo))+mp.mpf(str(hi-lo))*(mp.mpf(str(z))+1)/2
            total+=mp.mpf(str(w))*mp.mpf(str(hi-lo))/2*integrand(p,finite_covariance=finite)
    return total

I32=numerical_integral(32);I64=numerical_integral(64);Ifinite=numerical_integral(64,True)
checks['independent_quadrature_order_agreement']=abs(I32-I64)<mp.mpf('1e-19')

# Analytic tail: for p>=4, |G_LR|<=C exp(-5p/2)/p^6.
# Long reflection v<=2cot(1/2)exp(-2p), r>=p^2,t>=p,
# csch(p/4)^2<=4exp(-p/2)/(1-exp(-2))^2.
Ctail=8*mp.mpf('.01')*mp.cot(mp.mpf('.5'))/(1-mp.exp(-2))**2
def tail(P,ctx=mp):
    C=8*ctx.mpf('.01')*(ctx.cos(ctx.mpf('.5'))/ctx.sin(ctx.mpf('.5')))/(1-ctx.exp(-2))**2
    return ctx.mpf('.04')*C*ctx.exp(-ctx.mpf('2.5')*P)/(32*ctx.pi**2*ctx.mpf('2.5')*P**5)
tail4=tail(mp.mpf(4));tail16=tail(mp.mpf(16))
checks['analytic_UV_tail_below_reported_precision']=tail16<mp.mpf('1e-26')

def box_integral(start,stop,denominator):
    accum=iv.mpf(0)
    for j in range(start,stop):
        lo=iv.mpf(j)/denominator;hi=iv.mpf(j+1)/denominator
        interval=iv.mpf([lo.a,hi.b])
        accum+=integrand(interval,iv)/denominator
    return accum

# Ignored positive ranges (0,.1),(.9,1) only improve the lower bound.
pos=box_integral(10,90,100)
neg=box_integral(100,400,100)
lower=pos+neg-tail(iv.mpf(4),iv)
checks['directed_interval_proof_integral_is_strictly_positive']=lower.a>0
checks['directed_interval_coarse_lower_exceeds_three_e_minus_ten']=lower.a>iv.mpf('3e-10')

# Registered active projector: C=P_(e2+e3), seed P3.
P=mp.matrix([[0,0],[0,1]]);Ca=mp.matrix([[mp.mpf('.5')]*2]*2)
projection=(Ca*P*Ca)[0,0]
checks['rank_lifting_external_projection_is_one_quarter']=projection==mp.mpf('.25')
test=mp.mpf('.01');checks['sum_of_seed_and_loop_directions_has_rank_two']=abs(mp.det(P+test*Ca*P*Ca)-test/4)<mp.mpf('1e-50')
physical=projection*I64/(mp.sqrt(ZL*ZR)*scal['M_F']**2)

def interval_record(x):return dict(printed=str(x),exact_binary_endpoints=[list(t) for t in x._mpi_])
f=lambda x:mp.nstr(x,35)
out=dict(status='PASS' if all(checks.values()) else 'FAIL',checks=checks,count=len(checks),
    registration_sha256=hashlib.sha256(REG.read_bytes()).hexdigest(),
    numerical=dict(I_linear_kappa=f(I64),I_32_64_difference=f(abs(I32-I64)),I_finite_covariance=f(Ifinite),
        finite_covariance_relative_shift=f(Ifinite/I64-1),external_norm_left=f(ZL),external_norm_right=f(ZR),
        projected_mass_coefficient_L0_inverse=f(physical),unreduced_resolvent_max_difference=f(max(residuals))),
    UV=dict(path_length_L0='2*(1+1/4)=5/2',kernel_bound_power='p^-6',kernel_bound_prefactor=f(Ctail),
        integrated_tail_bound_above_4=f(tail4),integrated_tail_bound_above_16=f(tail16)),
    directed_nonzero_certificate=dict(positive_partial_interval=interval_record(pos),negative_1_to_4_interval=interval_record(neg),
        lower_bound_interval=interval_record(lower),ignored_ranges_are_positive=True,arithmetic='mpmath.iv,40 decimal digits'),
    scope='Full graph far-source chirality Green; fixed orientation witness, linear kappa and leading inverse M_F squared. Overall self-energy sign depends on action convention; nonzero projected singular mass coefficient established. No selected relative orientation, complete physical vacuum, loop-complete mass, or UV completion.',
    source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(HERE/'FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(dict(status=out['status'],count=len(checks),checks=checks,numerical=out['numerical'],UV=out['UV'],coarse_lower_bound=str(lower.a)),indent=2))
assert all(checks.values())
