"""Physical charged gauge interval determinant; no old engine outputs are written."""
from pathlib import Path
import importlib.util, json, math, hashlib
import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('photon_actual_gauge',HERE/'GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py')
gauge=importlib.util.module_from_spec(spec);spec.loader.exec_module(gauge)
card=json.loads((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_text())
arr=gauge.electroweak_arrays(card,2/3)
slots=list(range(7))+list(range(7,13))+[17]
R=np.eye(18)[:,slots]
j=R.T@gauge.electroweak_junction_embedding(0)
Z=R.T@arr['Z_j0']@R
Zi=np.linalg.inv(Z)
B=Zi-Zi@j@np.linalg.solve(j.T@Zi@j,j.T@Zi)
B=(B+B.T)/2

# Actual real charged pairs: L1,L2; R1,R2; H1,H2. A common choice
# of charge orientation turns each real two-plane into one complex line.
def charged_frames():
    basis=gauge.so5_basis()
    Q=gauge.antisymmetric_generator(0,1)
    ad=np.array([[gauge.generator_inner(Y,Q@X-X@Q) for X in basis] for Y in basis])
    val,vec=np.linalg.eigh(1j*ad)
    Wlong=np.zeros((11,3),complex);Wlong[:10]=vec[:,val>.5]
    # Use the +1 eigenspace on the actual first six short generators too.
    vals,vs=np.linalg.eigh(1j*ad[:6,:6])
    Wshort=np.zeros((7,2),complex);Wshort[:6]=vs[:,vals>.5]
    W=np.zeros((18,5),complex);W[:7,:2]=Wshort;W[7:,2:]=Wlong
    return W,ad

W,ad=charged_frames()
# Constrained junction coordinates exclude long coset; choose charged space
# in the allowed 14-dimensional support, and independently at long far.
charge14=np.zeros((14,14),complex)
charge14[:6,:6]=1j*ad[:6,:6]
charge14[7:13,7:13]=1j*ad[:6,:6]
vals,vec=np.linalg.eigh(charge14)
Wj=vec[:,vals>.5]
Bc=Wj.conj().T@B@Wj
J= W.conj().T@R@Wj
Far0=np.zeros((18,2),complex)
Far0[7:13]=W[:6,:2]

def safe_logdet(a):
    sign,value=np.linalg.slogdet(a)
    assert abs(sign-1)<1e-7,(sign,value)
    return float(value)

def dt_coeff(p,length):
    if p==0:return 1/length,1/length
    u=p*length
    if u>350:return p,0.
    return p/math.tanh(u),p/math.sinh(u)

def boundary_matrix(p,theta,b=1.):
    """Exact DtN action at both ends, short far retained then integrated."""
    # Dimensions: complex junction4, short far2, long far2.
    U=np.eye(18);U[7:,7:]=gauge.long_wilson_rotation(theta)
    Far=W.conj().T@U@Far0
    H=np.zeros((8,8),complex);H[:4,:4]=Bc
    cs,ss=dt_coeff(p,b/4);cl,sl=dt_coeff(p,b)
    density=np.diag([4.,4.,1.,1.,1.])
    C=np.diag([cs,cs,cl,cl,cl])@density
    S=np.diag([ss,ss,sl,sl,sl])@density
    short=np.eye(5,dtype=complex)[:,:2]
    F=np.column_stack([short,Far])
    H[:4,:4]+=J.conj().T@C@J
    H[4:,4:]=F.conj().T@C@F
    H[:4,4:]=-J.conj().T@S@F
    H[4:,:4]=H[:4,4:].conj().T
    return H

def log_sinhc(x):
    if abs(x)<1e-5:return math.log1p(x*x/6+x**4/120)
    if x>350:return x-math.log(2*x)+math.log1p(-math.exp(-2*x))
    return math.log(math.sinh(x)/x)

def ew_log_product(p,theta,b=1.):
    """log prod_complex(1+p_J^2/lambda_J); all interval modes."""
    return (2*log_sinhc(p*b/4)+3*log_sinhc(p*b)
            +safe_logdet(boundary_matrix(p,theta,b))
            -safe_logdet(boundary_matrix(0.,theta,b)))

def lepto_log_product(p,b=1.):
    # Three complex SU4 off-diagonals, charge 2/3; short DN spectrum.
    x=p*b/4
    return x+math.log1p(math.exp(-2*x))-math.log(2) if x>350 else math.log(math.cosh(x))

def weighted_log_product(p,theta,b=1.):
    return ew_log_product(p,theta,b)+(4/3)*lepto_log_product(p,b)

def inverse_mass_sum(theta,b=1.):
    """Analytic p² jet of (3), converted to Einstein squared masses."""
    U=np.eye(18);U[7:,7:]=gauge.long_wilson_rotation(theta)
    Far=W.conj().T@U@Far0
    F=np.column_stack([np.eye(5,dtype=complex)[:,:2],Far])
    H2=np.zeros((8,8),complex)
    # derivative of p*coth(p ell) is ell/3; p*csch(p ell) is -ell/6.
    C2=np.diag([b/3,b/3,b/3,b/3,b/3])
    S2=-C2/2
    H2[:4,:4]=J.conj().T@C2@J
    H2[4:,4:]=F.conj().T@C2@F
    H2[:4,4:]=-J.conj().T@S2@F
    H2[4:,:4]=H2[:4,4:].conj().T
    ew=2*(b/4)**2/6+3*b*b/6+np.trace(np.linalg.solve(boundary_matrix(0,theta,b),H2)).real
    return b*(ew+(4/3)*(b/4)**2/2)

def momentum_shift(Q,theta,b=1.,order=48):
    """Background Feynman-gauge minimal gauge piece, R4/zero-base-image.
    Q is Einstein momentum; physical masses have lambda_E=lambda_J/b.
    """
    x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2
    return sum(wi*(5+12*xi*(1-xi))*weighted_log_product(math.sqrt(b*xi*(1-xi))*Q,theta,b)
               for xi,wi in zip(x,w))/(16*math.pi**2)

def main():
    checks={}
    def check(name,ok):
        checks[name]=bool(ok)
        assert ok,name
    check('physical_B_charged_Hermitian',np.linalg.norm(Bc-Bc.conj().T)<1e-12)
    check('physical_B_charged_rank3',np.linalg.matrix_rank(Bc,tol=1e-8)==3)
    check('junction_frame_isometry',np.linalg.norm(J.conj().T@J-np.eye(4))<1e-12)
    check('photon_commutes_Wilson',np.linalg.norm(ad@gauge.long_wilson_rotation(.9)[:10,:10]-gauge.long_wilson_rotation(.9)[:10,:10]@ad)<1e-12)
    checks['charged_complex_counts_2_plus_3']=W.shape==(18,5)
    errors=[]
    for b in [.7,1.,1.8]:
        for t in [.2,1.,1.2,2.7]:
            diff=safe_logdet(boundary_matrix(0,t,b))-safe_logdet(boundary_matrix(0,math.pi/2,b))
            errors.append(abs(diff-2*math.log(math.sin(t))))
    check('zero_product_sine_ratio',max(errors)<2e-11)
    pp=[0,.01,.1,1.,5.,20.]
    values=[weighted_log_product(p,1.) for p in pp]
    check('positive_monotone_full_product',all(x<y for x,y in zip(values,values[1:])))
    check('zero_product_is_one',abs(values[0])<1e-12)
    x=sp.symbols('x',real=True)
    kernel=8-3*(1-2*x)**2
    check('spin_vector_kernel_integral_7',sp.integrate(kernel,(x,0,1))==7)
    check('vector_small_momentum_coefficient_37_over_30',sp.integrate(kernel*x*(1-x),(x,0,1))==sp.Rational(37,30))
    rows=[]
    for q in [.01,.1,.5,1.]:
        a=momentum_shift(q,1.,order=32);bb=momentum_shift(q,1.,order=64)
        rows.append({'Q_E_L0':q,'delta_Z_gauge_32':a,'delta_Z_gauge_64':bb,'quadrature_change':abs(a-bb)})
    check('quadrature_stability',max(r['quadrature_change'] for r in rows)<1e-11)
    check('finite_momentum_gauge_antiscreening',all(r['delta_Z_gauge_64']>0 for r in rows))
    invsum=inverse_mass_sum(1.)
    check('analytic_inverse_mass_sum',abs(weighted_log_product(1e-4,1.)/1e-8-invsum)<1e-5)
    theta=1.
    delta=7/(16*math.pi**2)*2*math.log(math.sin(theta))
    derivative=7/(8*math.pi**2)/math.tan(theta)
    radius={str(h):(momentum_shift(.1,1.,1+h,64)-momentum_shift(.1,1.,1-h,64))/(2*h) for h in [1e-3,1e-4]}
    result={'status':'PASS_FINITE_CHECKS__SCOPE_AND_CONTINUUM_ARGUMENT_IN_NOTE',
        'registration':{'theta_reference_family':[1.,math.pi/2],'b':1.,'L0_units':1.,'base':'zero Poisson image / local R4 prescription','action':'same S2 coefficients; comparison is minimal gauge block, full off-shell selector Hessian is separate'},
        'checks':checks,'count':len(checks),'zero_ratio_max_error':max(errors),
        'relative_zero_momentum_gauge_shift':delta,'minimal_block_theta_derivative':derivative,
        'charge_weighted_inverse_Einstein_mass_squared':invsum,
        'DeltaZ_derivative_wrt_QE_squared':37*invsum/(480*math.pi**2),
        'fixed_parameter_radius_derivative_at_QE0p1L0':radius,
        'products':dict(zip(map(str,pp),values)),'momentum_rows':rows,
        'input_sha256':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in ['GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json','GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py']},
        'scope':'Exact interval determinant with floating matrix/quadrature diagnostics, not certified floating bounds or absolute Thomson matching; minimal one-loop gauge/sigma/ghost background block at stationary reference.'}
    (HERE/'PHOTON_GAUGE_MATCHING_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
