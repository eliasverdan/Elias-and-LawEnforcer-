"""Independent two-scalar-branch reduction and conditional interval root count.

Does not certify the nonlinear calibration. It proves the local pole count
for every x in the stated boxes around its diagnostic fitted parameters.
"""
from pathlib import Path
import importlib.util
import json
import hashlib
import mpmath as mp

HERE=Path(__file__).resolve().parent
source=HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py'
spec=importlib.util.spec_from_file_location('localization_parent',source)
parent=importlib.util.module_from_spec(spec);spec.loader.exec_module(parent)
saved=json.loads((HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_RESULT.json').read_text())
mp.mp.dps=65;mp.iv.dps=60
iv=mp.iv
checks={}; data=[]

def scalar(z,x,e,eta,ctx=mp):
    m=4*x;k=ctx.sqrt(m*m-z*z)
    C=(ctx.exp(k/4)+ctx.exp(-k/4))/2
    S=(ctx.exp(k/4)-ctx.exp(-k/4))/(2*k)
    Cp=-z*S/4
    Sp=-z*(C/4-S)/(k*k)
    # Exact m-k=z^2/(m+k) removes a cancellation of order exp(2x).
    d=-ctx.exp(-k/4)+z*z*(1+1/(m+k))*S
    dp=-Cp+(m+z*z)*Sp+2*z*S
    h=-z*(2*C+(1-z*z)*S)
    hp=-(2*C+(1-z*z)*S)-z*(2*Cp-2*z*S+(1-z*z)*Sp)
    A=ctx.cos(z)-z*ctx.sin(z);B=z*ctx.cos(z)+ctx.sin(z)
    Ap=-2*ctx.sin(z)-z*ctx.cos(z);Bp=2*ctx.cos(z)-z*ctx.sin(z)
    c=ctx.cos(ctx.mpf('0.5'));s=ctx.sin(ctx.mpf('0.5'))
    N=c*A-eta*s*B;D=-c*B-eta*s*A
    Np=c*Ap-eta*s*Bp;Dp=-c*Bp-eta*s*Ap
    g=N+z*D;gp=Np+D+z*Dp
    return h*g-e*e*d*D, hp*g+h*gp-e*e*(dp*D+d*Dp)

def str_interval(value):
    return {'printed':str(value),'exact_binary_endpoints':[list(v) for v in value._mpi_]}

e=mp.mpf('.05');eiv=iv.mpf('.05')
xs=[mp.mpf(x) for x in saved['candidate_calibration']['x_values_light_to_heavy']]
roots=[mp.mpf(x) for x in saved['candidate_calibration']['pole_masses_L0_units']]
for i,(x,root) in enumerate(zip(xs,roots),1):
    ratios=[]
    for z in map(mp.mpf,['0','.00001','.0002','.01']):
        product=scalar(z,x,e,-1)[0]*scalar(z,x,e,1)[0]
        ratios.append(mp.det(parent.matching(z,x,e))/product)
    checks[f'family_{i}_independent_two_branch_transcription']=max(abs(q-ratios[0]) for q in ratios)<mp.mpf('1e-50')
    checks[f'family_{i}_transcription_has_unit_constant']=abs(abs(ratios[0])-1)<mp.mpf('1e-50')
    # Parent JSON prints 45 significant figures, below its internal precision.
    checks[f'family_{i}_tracked_root_on_positive_branch']=abs(scalar(root,x,e,-1)[0]/scalar(0,x,e,-1)[0])<mp.mpf('1e-38')
    # The boxes are declared rational intervals, not certified fitted x values.
    radius=mp.mpf('1e-10')
    xlo=mp.nstr(x-radius,55);xhi=mp.nstr(x+radius,55)
    xi=iv.mpf([xlo,xhi]); zi=iv.mpf(['0','.001'])
    derivative={}
    for eta in (-1,1):
        derivative[eta]=scalar(zi,xi,eiv,eta,iv)[1]
        checks[f'family_{i}_branch_{eta}_strictly_decreasing_on_zero_to_001']=derivative[eta].b<0
    minus0=scalar(iv.mpf(0),xi,eiv,-1,iv)[0]
    plus0=scalar(iv.mpf(0),xi,eiv,1,iv)[0]
    minusend=scalar(iv.mpf('.001'),xi,eiv,-1,iv)[0]
    checks[f'family_{i}_one_and_only_one_positive_root_below_001_in_parameter_box']=minus0.a>0 and plus0.b<0 and minusend.b<0
    lo=mp.nstr(root*mp.mpf('.999999'),55);hi=mp.nstr(root*mp.mpf('1.000001'),55)
    flo=scalar(iv.mpf(lo),xi,eiv,-1,iv)[0]
    fhi=scalar(iv.mpf(hi),xi,eiv,-1,iv)[0]
    checks[f'family_{i}_unique_root_in_tracked_bracket_throughout_parameter_box']=flo.a>0 and fhi.b<0
    data.append(dict(family=i,x_box=[xlo,xhi],root_bracket=[lo,hi],
        branch_derivative_intervals={str(k):str_interval(v) for k,v in derivative.items()},
        lower_bracket_value=str_interval(flo),upper_bracket_value=str_interval(fhi),
        determinant_constant=mp.nstr(ratios[0],10)))

out=dict(status='PASS' if all(checks.values()) else 'FAIL',checks=checks,count=len(checks),families=data,
    source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
    scope='Independent exact scalar reduction; conditional interval uniqueness of one positive pole per family below .001 for all declared x boxes, theta=1 and epsilon=.05. Nonlinear calibration itself remains uncertified. No quantum error estimate.')
(HERE/'FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(dict(status=out['status'],checks=checks,count=len(checks)),indent=2))
assert all(checks.values())
