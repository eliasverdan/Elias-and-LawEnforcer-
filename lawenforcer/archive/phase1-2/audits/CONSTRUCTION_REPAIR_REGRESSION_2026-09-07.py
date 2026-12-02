"""Independent finite witnesses for the 7 September repair; no physics closure.

Run from any directory. Quadrature is used only to check a finite spectral
mixture, not to certify a continuum spectrum, tail or uniform limit.
"""
from pathlib import Path
from collections import Counter
from math import factorial, atan
import json,re,hashlib
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
CHECKS=[]
def check(name,condition,evidence):
    CHECKS.append(dict(name=name,passed=bool(condition),evidence=evidence))

# Laplace/Mellin identity checked independently against Laguerre quadrature.
x,w=np.polynomial.laguerre.laggauss(80)
eigen=np.array([1.,2.,4.]);multiplicity=np.array([2.,3.,5.])
ratios=[]
for tau in [.25,.75]:
    weights=multiplicity*np.exp(-tau*eigen);weights/=weights.sum()
    profile=np.exp(-np.outer(x,eigen))@weights
    raw=[];hat=[]
    for k in (5,6):
        integral=float(np.sum(w*x**(k-1)*np.exp(x)*profile))
        exact=float(weights@eigen**(-k))
        err=abs(integral/factorial(k-1)-exact)
        check(f'finite_heat_mixture_tau_{tau}_k_{k}',err<2e-12,
              dict(raw_quadrature=integral,heat_identity=exact,error=err))
        raw.append(integral);hat.append(exact)
    check(f'adjacent_Gamma_conversion_tau_{tau}',
          abs((raw[1]/raw[0])/5-hat[1]/hat[0])<2e-12,
          dict(raw_ratio=raw[1]/raw[0],heat_ratio=hat[1]/hat[0]))
    ratios.append(hat[1]/hat[0])
check('admissible_profile_family_is_not_unique',abs(ratios[0]-ratios[1])>1e-3,ratios)

# Exact heat factorization on a finite product spectrum: constant internal
# eigenvalues contribute to every power of t, even when base curvature is zero.
internal=[1,2,4]
terms=[sum((-a)**n for a in internal) for n in range(7)]
check('nonzero_higher_internal_heat_terms',all(a!=0 for a in terms),terms)

# A fixed equal positive matter metric does not select a Yukawa off-diagonal.
c1,c2=1/12,1/6
theta1,theta2=.5*atan(2*c1),.5*atan(2*c2)
check('equal_matter_norms_do_not_select_yukawa',theta1!=theta2,
      dict(matter_metric='I_2 for both',Y='[[1,c],[c,2]]',
           angles=[theta1,theta2],couplings=[c1,c2]))

# In a fixed EH product both terms have the same V; Lambda has dimension two.
RF=-9;ell=2;volumes=[1,7,103]
Lambda=[-(v*RF/ell**2)/(2*v) for v in volumes]
check('product_volume_cancels',len(set(Lambda))==1 and Lambda[0]==9/8,Lambda)

# Mechanical preservation checks are deliberately distinct from theorem checks.
source=ROOT/'paper/sm_from_lorentzian_metrics_standalone_clean.tex'
baseline=ROOT/'tmp/whole_construction_repair_2026-09-07/root/paper'/source.name
s=source.read_text(encoding='utf-8');old=baseline.read_text(encoding='utf-8')
labels=lambda z:Counter(re.findall(r'\\label\{([^}]+)\}',z))
newL,oldL=labels(s),labels(old)
missing=sorted(set(oldL)-set(newL))
new_duplicates={k:v for k,v in newL.items() if v>1 and v>oldL[k]}
check('all_old_monolith_labels_retained',not missing,missing)
check('no_new_duplicate_labels',not new_duplicates,new_duplicates)
bad_control=[(i,ord(c)) for i,c in enumerate(s) if ord(c)<32 and c not in '\n\t\r']
check('no_forbidden_TeX_control_characters',not bad_control,bad_control[:10])
for name in ['FOUNDATION_CONTRACT_v94.md','PREDICTIONS_LEDGER_v94.md']:
    t=(ROOT/'canon'/name).read_text(encoding='utf-8')
    check(name+'_no_tabs', '\t' not in t, dict(tab_count=t.count('\t')))

report=dict(status='PASS_REPAIR_REGRESSION' if all(c['passed'] for c in CHECKS)
            else 'FAIL_REPAIR_REGRESSION',physical_closure=False,
            scope='Finite witnesses and source preservation only',checks=CHECKS,
            source_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
out=Path(__file__).with_suffix('.json')
out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
print(json.dumps(report,indent=2))
raise SystemExit(0 if report['status'].startswith('PASS') else 1)
