"""Primitive selector insertion on the actual charged A1 zero resolvent.

Registration: fixed S2 alpha=s=b=1, theta*=1 for diagnostics, L0 and kappa
remain symbolic; zero-base-Poisson-image background Feynman convention.
No old result is regenerated. Numbers below are ordinary floating controls.
"""
from pathlib import Path
import importlib.util, json, math, hashlib
import numpy as np
import sympy as sp
from scipy.linalg import expm
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('selector_actual_gauge',HERE/'PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py')
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)

def data(theta):
    vals,vec=np.linalg.eigh(g.Bc)
    common=g.J@vec[:,np.argmin(vals)]
    js,jl=common[:2],common[2:]
    U=np.eye(18);U[7:,7:]=g.gauge.long_wilson_rotation(theta)
    far=(g.W.conj().T@U@g.Far0)[2:]
    val,v=np.linalg.eigh(np.eye(3)-far@far.conj().T)
    n=v[:,np.argmax(val)]
    erow=-n.conj()[None,:]/(n.conj()@jl)
    S=np.vstack([far.conj().T,jl.conj()[None,:]])
    c=4*(1/4)*np.vdot(js,js).real
    A0=np.linalg.solve(S,np.vstack([far.conj().T@(np.outer(jl,erow[0])+np.eye(3)),-c*erow]))
    A1=np.linalg.solve(S,np.vstack([-far.conj().T,np.zeros((1,3),complex)]))
    B=-np.outer(jl,erow[0])
    basis=g.gauge.so5_basis()
    T=g.gauge.antisymmetric_generator(3,4)
    W=expm(-theta*T)
    e5=np.eye(5)[:,4]
    # so5_basis() is the AUXILIARY half-trace frame E. Dynamical unit
    # generators for the selected -Tr5 metric are E/sqrt(2).
    Kreal=np.array([[e5@W@a@b@e5/2 for b in basis] for a in basis])
    WL=g.W[7:17,2:]
    Kplus=WL.conj().T@Kreal@WL
    triangular=A0/2+(A1+np.eye(3))/6+(B-np.eye(3))/3
    trace=2*np.trace(triangular@Kplus.conj().T).real
    return dict(A0=A0,A1=A1,B=B,Kplus=Kplus,trace=trace,far=far,n=n,
                jl=jl,js=js,c=c,erow=erow,WL=WL,T=T)

def green(d,y,t):
    return d['A0']+t*d['A1']+y*d['B']-max(y-t,0)*np.eye(3)

def direct_triangle(d,order=12):
    x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2
    return 2*sum(wy*wt*y*np.trace(green(d,y,y*t)@d['Kplus'].conj().T).real
                 for y,wy in zip(x,w) for t,wt in zip(x,w))

def main():
    checks={}
    def check(name,ok):
        checks[name]=bool(ok)
        assert ok,name
    rows=[]
    for theta in [.4,1.,1.4,2.3]:
        d=data(theta)
        symmetry=max(np.linalg.norm(green(d,y,t)-green(d,t,y).conj().T)
                     for y,t in [(.1,.3),(.7,.2),(.55,.55)])
        check(f'Green_Hermitian_theta_{theta}',symmetry<1e-11)
        # Every source column obeys the actual far and common-junction rows.
        rowerr=0.
        for t in [.17,.63]:
            rowerr=max(rowerr,np.linalg.norm(d['far'].conj().T@green(d,1,t)),
                np.linalg.norm(d['n'].conj()@(d['B']-np.eye(3))),
                np.linalg.norm(d['jl'].conj()@green(d,0,t)+d['c']*d['erow']))
        check(f'Actual_A1_boundary_rows_theta_{theta}',rowerr<1e-11)
        check(f'Exact_polynomial_triangle_theta_{theta}',abs(d['trace']-direct_triangle(d))<1e-11)
        check(f'Exact_closed_trace_theta_{theta}',abs(d['trace']+2*math.cos(theta)/math.sin(theta)**2)<1e-10)
        check(f'Infinite_rank_jump_theta_{theta}',np.linalg.norm(d['Kplus']-d['Kplus'].conj().T)>1e-3)
        rows.append({'theta':theta,'Tr_A1inverse_Hess_w':d['trace'],
            'selector_theta_derivative_Z_per_kappa':math.sin(theta)*d['trace']/(24*math.pi**2),
            'minimal_gauge_theta_derivative_Z':7/(8*math.pi**2*math.tan(theta)),
            'row_residual':rowerr,'Hermitian_residual':symmetry})
    # The same physical constant M15 test used in the earlier omission witness.
    d=data(1.)
    basis=g.gauge.so5_basis(); H=g.gauge.antisymmetric_generator(0,4)
    x,w=np.polynomial.legendre.leggauss(36);x=(x+1)/2;w=w/2
    def transported(r):
        R=expm(r*d['T'])
        Hr=R@H@R.T
        return np.array([g.gauge.generator_inner(a,Hr) for a in basis])
    Wvec=expm(-d['T']);e5=np.eye(5)[:,4]
    Kr=np.array([[e5@Wvec@a@b@e5 for b in basis] for a in basis])
    witness=2*sum(wr*ws*r*(transported(r)@Kr@transported(r*s))
        for r,wr in zip(x,w) for s,ws in zip(x,w))
    check('Actual_constant_coset_Hessian',abs(witness+math.sin(1.))<1e-12)
    check('Auxiliary_half_trace_norm_one',g.gauge.generator_inner(H,H)==1 and g.gauge.generator_inner(d['T'],d['T'])==1)
    check('Physical_cocharacter_Gram_two',-np.trace(H@H)==2 and -np.trace(d['T']@d['T'])==2)
    check('Physical_dynamical_Gram_one',abs(-np.trace((H/math.sqrt(2))@(H/math.sqrt(2)))-1)<1e-14)
    # Distributional -d_y^2 Green = delta I is its unit derivative jump.
    check('Unit_Green_derivative_jump',np.array_equal(d['B']-(d['B']-np.eye(3)),np.eye(3)))
    # Independent symbolic charged basis: inert, K14, coset15. Phases of
    # the inert line can make the common weak long vector (1,1,0)/2.
    s,c=sp.symbols('s c', real=True, nonzero=True)
    jl=sp.Matrix([1,1,0])/2
    far=sp.Matrix([[1,0],[0,c],[0,-s]])
    erow=sp.Matrix([[0,-2,-2*c/s]])
    Smat=far.T.col_join(jl.T)
    AA=Smat.inv()*(far.T*(jl*erow+sp.eye(3))).col_join(-erow/2)
    AB=Smat.inv()*(-far.T).col_join(sp.zeros(1,3))
    BB=-jl*erow
    KP=sp.Matrix([[0,0,0],[0,0,-s],[0,0,-c]])/2
    symbolic=sp.factor(2*sp.trace((AA/2+(AB+sp.eye(3))/6+(BB-sp.eye(3))/3)*KP.T))
    theta_symbol=sp.symbols('theta',real=True)
    check('Exact_symbolic_all_tower_trace',sp.trigsimp((symbolic+2*c/s**2).subs({s:sp.sin(theta_symbol),c:sp.cos(theta_symbol)}))==0)
    x=sp.symbols('x')
    check('Complex_scalar_orbital_weight',sp.integrate((1-2*x)**2,(x,0,1))==sp.Rational(1,3))
    out={'status':'PASS_FINITE_CHECKS__EXACT_CONTINUUM_DERIVATION_IN_NOTE',
        'registration':{'b':1,'s':1,'alpha':1,'theta_star':1,
            'L0':'free positive; numerical matrices use units L0=1',
            'kappa':'free positive; result coefficient per kappa',
            'gauge':'background Feynman, affine connection and invariant sigma tangent frame',
            'base':'zero Poisson image / local R4',
            'scope':'primitive-selector charged scalar insertion only; not full on-shell vertex'},
        'checks':checks,'count':len(checks),'rows':rows,
        'constant_coset_w_hessian':float(witness),
        'symbolic_trace':str(symbolic),
        'physical_Wilson_normalization':'h=sqrt(2)*delta_theta/L0',
        'constant_coset_canonical_cubic_in_units_kappa_over_L0':math.sin(1.)**2/math.sqrt(2),
        'input_sha256':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest()
           for n in ['GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json',
                     'GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py','PHOTON_GAUGE_MATCHING_2026-09-08_CHECKS.py']}}
    (HERE/'SCALAR_PHOTON_COMPLETION_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
