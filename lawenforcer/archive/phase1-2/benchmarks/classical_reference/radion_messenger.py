"""S2 radion/messenger light pole with directed arithmetic and full-tower bounds.

Main solver uses only the Python standard library. An optional NumPy check
compares a finite symmetric mass matrix and the exact profile's cosine moments.
It never substitutes the finite matrix for the infinite-tower enclosure.
"""
from pathlib import Path
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
import argparse
import datetime
import hashlib
import json
import math

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PREC=72


def rounded(fn, upward=False):
    with localcontext() as ctx:
        ctx.prec=PREC
        ctx.rounding=ROUND_CEILING if upward else ROUND_FLOOR
        return +fn()


class Interval:
    def __init__(self, lo, hi=None):
        self.lo=D(lo)
        self.hi=D(lo if hi is None else hi)
        assert self.lo<=self.hi

    def __add__(self, other):
        other=interval(other)
        return Interval(rounded(lambda:self.lo+other.lo),
                        rounded(lambda:self.hi+other.hi,True))

    __radd__=__add__

    def __neg__(self):
        return Interval(self.hi.copy_negate(),self.lo.copy_negate())

    def __sub__(self,other):return self+-interval(other)
    def __rsub__(self,other):return interval(other)+-self

    def __mul__(self,other):
        other=interval(other)
        pairs=[(x,y) for x in (self.lo,self.hi) for y in (other.lo,other.hi)]
        return Interval(min(rounded(lambda:x*y) for x,y in pairs),
                        max(rounded(lambda:x*y,True) for x,y in pairs))

    __rmul__=__mul__

    def reciprocal(self):
        assert not self.lo<=0<=self.hi
        return Interval(rounded(lambda:D(1)/self.hi),rounded(lambda:D(1)/self.lo,True))

    def __truediv__(self,other):return self*interval(other).reciprocal()
    def __rtruediv__(self,other):return interval(other)*self.reciprocal()

    def square(self):
        vals=[self.lo,self.hi]
        lower=D(0) if self.lo<=0<=self.hi else min(rounded(lambda:x*x) for x in vals)
        return Interval(lower,max(rounded(lambda:x*x,True) for x in vals))

    def sqrt(self):
        assert self.lo>=0
        # Decimal.sqrt is correctly rounded HALF_EVEN regardless of rounding
        # mode. Expand by one adjacent representable number on each side.
        with localcontext() as ctx:
            ctx.prec=PREC
            lower=self.lo.sqrt().next_minus() if self.lo else D(0)
            upper=self.hi.sqrt().next_plus() if self.hi else D(0)
        return Interval(lower,upper)

    def mid(self):return rounded(lambda:(self.lo+self.hi)/2)
    def width(self):return rounded(lambda:self.hi-self.lo,True)
    def out(self):return {"lower":str(self.lo),"upper":str(self.hi),"width":str(self.width())}


def interval(x):return x if isinstance(x,Interval) else Interval(x)


def fraction_interval(q):
    return Interval(rounded(lambda:D(q.numerator)/D(q.denominator)),
                    rounded(lambda:D(q.numerator)/D(q.denominator),True))


def atan_bounds(inverse, count):
    x=F(1,inverse)
    partial=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(count)),F(0))
    next_term=(-1)**count*x**(2*count+1)/F(2*count+1)
    return min(partial,partial+next_term),max(partial,partial+next_term)


def pi_interval():
    a,b=atan_bounds(5,80)
    c,d=atan_bounds(239,25)
    lower,upper=16*a-4*d,16*b-4*c
    return Interval(fraction_interval(lower).lo,fraction_interval(upper).hi)


def spectrum(params, nmax, pi):
    M=interval(params["M_L0"])
    mass=interval(params["m_L0"])
    mr=interval(params["m_r_L0"])
    J0=interval(params["J0_L0_power_5_over_2"])
    J1=interval(params["J1_L0_power_5_over_2"])
    assert M.lo>0 and mass.lo>0 and mr.lo>0 and J0.lo>=0 and J1.lo>=0
    A=interval("1.5")*M.square()
    nu0=mass.square()
    target=mr.square()
    assert target.hi<nu0.lo, "This benchmark uses m_r < m."
    modes=[]
    pi2=pi.square()
    for n in range(nmax+1):
        t=pi2*(n*n)
        e2=(2 if n==0 else 4)*(J0+((-1)**n)*J1).square()
        nu=nu0+t
        w2=e2*(t-nu0).square()/nu.square().square()
        modes.append((nu,w2))
    # |w_n|^2 <= 4(J0+J1)^2/(pi^4 n^4), n>=1.
    C=4*(J0+J1).square()/pi2.square()
    Wtail=C/(3*nmax**3)
    nu_next=nu0+pi2*((nmax+1)**2)
    ratio=nu_next/(nu_next-target)
    return A,nu0,target,modes,Wtail,ratio


def secular(x,A,target,modes):
    summation=interval(0)
    for nu,w2 in modes:
        if w2.hi:
            summation+=w2*nu/(nu-x)
    return A*(target-x)-x*summation


def truncated_root(A,target,modes,steps):
    if all(not w2.hi for _,w2 in modes):return target
    lo,hi=D(0),target.hi
    assert secular(interval(lo),A,target,modes).lo>0
    assert secular(interval(hi),A,target,modes).hi<0
    for _ in range(steps):
        mid=rounded(lambda:(lo+hi)/2)
        value=secular(interval(mid),A,target,modes)
        if value.lo>0:lo=mid
        elif value.hi<0:hi=mid
        else:
            # With |D_N'|>=A, this is an enclosure even when rounded signs overlap.
            lo=max(lo,rounded(lambda:mid+min(value.lo,D(0))/A.lo))
            hi=min(hi,rounded(lambda:mid+max(value.hi,D(0))/A.lo,True))
            break
    return Interval(lo,hi)


def calculate(params,nmax,steps,pi):
    A,nu0,target,modes,Wtail,ratio=spectrum(params,nmax,pi)
    cutoff=truncated_root(A,target,modes,steps)
    error=target*Wtail*ratio/A
    light=Interval(max(D(0),rounded(lambda:cutoff.lo-error.hi)),cutoff.hi)
    W=sum((w2 for _,w2 in modes),interval(0))+Interval(0,Wtail.hi)
    adiabatic=target/(1+W/A)
    normal=A
    for nu,w2 in modes:
        if w2.hi:normal+=w2*(nu/(nu-light)).square()
    normal+=Interval(0,(Wtail*ratio.square()).hi)
    Z=A/normal
    light_mass=light.sqrt()
    mr=target.sqrt()
    result={
        "maximum_mode_index":nmax,
        "cutoff_lambda_L0_squared":cutoff.out(),
        "full_lambda_L0_squared":light.out(),
        "full_mass_L0":light_mass.out(),
        "potential_curvature_mass_L0":mr.out(),
        "adiabatic_mass_L0":adiabatic.sqrt().out(),
        "canonical_radion_spectral_weight":Z.out(),
        "beta_positive_pole_coefficient_over_L0_squared":(1/normal).out(),
        "profile_kinetic_increment_L0_squared":W.out(),
        "full_mass_shift_fraction_from_potential":(1-light_mass/mr).out(),
        "adiabatic_mass_overestimate_fraction":(adiabatic.sqrt()/light_mass-1).out(),
        "omitted_profile_norm_upper":str(Wtail.hi),
        "full_vs_cutoff_lambda_error_upper":str(error.hi),
        "arithmetic_only_cutoff_bracket_width":str(cutoff.width()),
        "light_below_adiabatic_certified":light.hi<adiabatic.lo if W.lo else True,
        "positive_weight_certified":0<Z.lo<=Z.hi<=1,
    }
    return result


def numpy_diagnostics(params,pi):
    try:import numpy as np
    except ImportError:return {"available":False,"scope":"Optional check; directed solver is independent."}
    M=float(params["M_L0"]); m=float(params["m_L0"]); mr=float(params["m_r_L0"])
    J0=float(params["J0_L0_power_5_over_2"]);J1=float(params["J1_L0_power_5_over_2"])
    A=1.5*M*M;nmax=32
    n=np.arange(nmax+1); t=(np.pi*n)**2;nu=m*m+t
    e=np.sqrt(2)*(J0+(-1.)**n*J1)*np.where(n==0,1.,np.sqrt(2))
    w=e*(t-m*m)/(t+m*m)**2
    K=np.diag(np.r_[mr*mr+np.sum(nu*w*w)/A,nu])
    K[0,1:]=K[1:,0]=-nu*w/np.sqrt(A)
    values,vectors=np.linalg.eigh(K)
    exact=calculate(params,nmax,72,pi)
    ref=float(exact["cutoff_lambda_L0_squared"]["lower"])
    nodes,weights=np.polynomial.legendre.leggauss(160)
    r=(nodes+1)/2;weights=weights/2
    x=m
    numerator=J0*np.cosh(x*(1-r))+J1*np.cosh(x*r)
    numer_d=J0*(1-r)*np.sinh(x*(1-r))+J1*r*np.sinh(x*r)
    wp=np.sqrt(2)*(numer_d/np.sinh(x)-numerator*np.cosh(x)/np.sinh(x)**2)
    errors=[]
    for j in range(13):
        phi=np.ones_like(r) if j==0 else np.sqrt(2)*np.cos(j*np.pi*r)
        errors.append(abs(float(np.sum(weights*wp*phi))-float(w[j])))
    checks={
        "finite_matrix_pole_difference":abs(float(values[0])-ref),
        "finite_matrix_spectral_weight":float(vectors[0,0]**2),
        "first_13_profile_coefficient_max_error":max(errors),
        "finite_matrix_minimum_eigenvalue":float(values[0]),
        "finite_matrix_weight_sum":float(np.sum(vectors[0,:]**2)),
    }
    assert checks["finite_matrix_pole_difference"]<1e-9
    assert checks["first_13_profile_coefficient_max_error"]<1e-11
    assert checks["finite_matrix_minimum_eigenvalue"]>0
    return {"available":True,"scope":"Floating independent algebra/profile controls; not a continuum enclosure.",**checks}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=HERE/"radion_messenger_input.json")
    parser.add_argument("--output",type=Path,default=HERE/"radion_messenger_result.json")
    args=parser.parse_args()
    data=json.loads(args.input.read_text(encoding="utf-8"))
    global PREC
    PREC=int(data["calculation"]["decimal_precision"])
    assert PREC>=50
    params=data["parameters"];calc=data["calculation"]
    pi=pi_interval();steps=int(calc["bisection_steps"])
    convergence=[calculate(params,int(n),steps,pi) for n in calc["convergence_cutoffs"]]
    main_result=calculate(params,int(calc["maximum_mode_index"]),steps,pi)
    sensitivity=[]
    for source in calc["symmetric_source_amplitudes"]:
        p=dict(params,J0_L0_power_5_over_2=source,J1_L0_power_5_over_2=source)
        sensitivity.append({"symmetric_source_amplitude":source,
                            **calculate(p,128,steps,pi)})
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    notes=["FOUNDATION_ACTION_VARIATION_2026-09-07.md",
           "FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md"]
    result={
        "status":"PASS_DIRECTED_CLASSICAL_BENCHMARK",
        "generated_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "input_sha256":sha(args.input),"solver_sha256":sha(Path(__file__)),
        "proof_input_sha256":{n:sha(ROOT/"audits"/n) for n in notes},
        "parameters":params,"pi_enclosure":pi.out(),"decimal_precision":PREC,
        "main":main_result,"convergence":convergence,"source_sensitivity":sensitivity,
        "independent_diagnostics":numpy_diagnostics(params,pi),
        "error_budget":{
            "arithmetic":"Directed Decimal interval operations; square roots widened by one representable neighbour. Pi uses exact rational alternating bounds in Machin's identity.",
            "tower":"Full omitted cosine tail bounded by 4(J0+J1)^2/(3*pi^4*N^3), followed by the positive resolvent factor and |D_N'|>=A.",
            "inputs":"Displayed decimal inputs are exact selected rationals; there is no measured-input uncertainty model.",
            "physics":"Tree quadratic response only; finite amplitude, loops, higher derivatives, global stability and absolute matching scale have not been included."
        },
        "interpretation":"m_r fixes static potential curvature before profile kinetics. The full light pole and its positive canonical radion weight are outputs for these supplied inputs, not a mass prediction from metric geometry.",
    }
    assert main_result["positive_weight_certified"] and main_result["light_below_adiabatic_certified"]
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"status":result["status"],"main":main_result,
                      "diagnostics":result["independent_diagnostics"]},indent=2))


if __name__=="__main__":main()
