"""Independent vectorized full-image messenger sum, not the author's engine."""
import itertools,json,math
from pathlib import Path
import numpy as np
from scipy.special import kv
HERE=Path(__file__).resolve().parent
j=np.array(list(itertools.product(range(-10,11),repeat=3)),dtype=float)
r2=np.sum(j*j,axis=1)
def energy(b=1.,P=2*math.pi):
    ell=b**1.5;mu=2/math.sqrt(b)
    ans=0.
    # Both signs of k are explicitly enumerated, independently of grouped multiplicities.
    for k in range(-10,11):
        dd=ell*ell*k*k+P*P*r2/4
        d=np.sqrt(dd[dd>0])
        f=np.exp(-2*mu*d)*(mu**2/d**3+1.5*mu/d**4+.75/d**5)
        ans-=ell*np.sum(f)/(32*math.pi**2)
    d=P*np.sqrt(r2[r2>0])/2
    ans-=np.sum(2*mu**2*kv(2,2*mu*d)/d**2)/(32*math.pi**2)
    return float(ans)
def main():
    src=json.loads((HERE/'NEUTRAL_VACUUM_COMPLETION_2026-09-08_RESULT.json').read_text())['cube_N10']
    V=energy(); h=1e-5;P=2*math.pi
    db=(energy(1+h)-energy(1-h))/(2*h)
    pdp=P*(energy(P=P+h)-energy(P=P-h))/(2*h)
    checks={'independent_full_image_energy':abs(V-float(src['V']))<2e-18,
            'independent_radius_difference':abs(db-float(src['db']))<2e-11,
            'independent_period_difference':abs(pdp-float(src['P_dP']))<2e-12,
            'residual_stress_sign':pdp>0}
    out={'status':'PASS' if all(checks.values()) else 'FAIL','checks':checks,'values':{'V':V,'db':db,'sum_P_dP':pdp},
         'method':'Explicit signed k and ungrouped integer j images, NumPy/SciPy binary64 Bessel; symmetric background differences; no imported author evaluator.'}
    (HERE/'NEUTRAL_VACUUM_COMPLETION_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));assert all(checks.values())
if __name__=='__main__':main()
