"""Full mixed radion/real-Q and conditional imaginary-Q spatial Casimir."""
from pathlib import Path
import hashlib,itertools,json,math
import numpy as np
import mpmath as mp
from scipy.special import kv
HERE=Path(__file__).resolve().parent
mp.mp.dps=55
L=mp.mpf(1);A=mp.mpf('1.5');a=mp.mpf(4);t=mp.mpf('.36')
def R(s):
    k=mp.sqrt(a-s)
    return 2*mp.coth(k/2)/k
r0=R(0);r1=mp.diff(R,0,1);r2=mp.diff(R,0,2)
E=2*(r0-4*a*r1+2*a*a*r2)
def schur(P):
    W=2*((1+2*a/P)**2*R(-P)+(-4*a/P-4*a*a/P**2)*r0+4*a*a/P*r1)
    return mp.re(P+t+(E-W)/A)
def bisect(f,lo,hi):
    fl=f(lo);fh=f(hi)
    assert fl*fh<0
    for _ in range(190):
        mid=(lo+hi)/2;fm=f(mid)
        if fm*fl>0:lo=mid;fl=fm
        else:hi=mid
    return (lo+hi)/2
def eigenvalues(shifted_count=4):
    poles=[a+(2*n*mp.pi)**2 for n in range(shifted_count)]
    eps=mp.mpf('1e-35')
    roots=[]
    for i,hi in enumerate(poles):
        lo=mp.mpf('1e-20') if i==0 else poles[i-1]+eps
        roots.append(bisect(lambda x:schur(-x),lo,hi-eps))
    dark=[a+((2*n+1)*mp.pi)**2 for n in range(shifted_count-1)]
    return sorted(roots+dark),roots
def counts(N):
    result={}
    for j in itertools.product(range(-N,N+1),repeat=3):
        n=sum(x*x for x in j)
        if n:result[n]=result.get(n,0)+1
    return result
def scalar_sum(masses,N,period=2*math.pi):
    cc=counts(N); rr=period*np.sqrt(np.array(list(cc),dtype=float))
    mult=np.array(list(cc.values()),dtype=float)
    vs=[];ds=[]
    for mu in masses:
        vs.append(float(np.sum(mult*(-mu**2/(4*math.pi**2))*kv(2,mu*rr)/rr**2)))
        ds.append(float(np.sum(mult*(mu**3/(4*math.pi**2))*kv(3,mu*rr)/rr)))
    return sum(vs),sum(ds),vs,ds
def image_tail(mu,N,period):
    q=math.exp(-mu*period)
    ce=26*mu**2/(4*math.pi**2*period**2)*math.sqrt(2*math.pi/(mu*period))*math.exp(2/(mu*period))
    cd=26*mu**3/(4*math.pi**2*period)*math.sqrt(2*math.pi/(mu*period))*math.exp(4.5/(mu*period))
    return {'energy':ce*q**(N+1)/(1-q),
            'period_derivative_sum':cd*q**(N+1)*((N+1)/(1-q)+q/(1-q)**2)}
def graph_tail(n0,period):
    # Interlacing: omitted mixed eigenmass j>=J is >= pi(j-1).
    # Single-neumann eigenmass n >= pi n; use decreasing mass kernels.
    # R>=period*k, shells <=26 k², Knu Gaussian bound.
    alpha=math.pi*period;q=math.exp(-alpha)
    x=q**n0
    # Sum n^r q^n, n>=n0; upper replace n^(3/2) by n² etc.
    s2=x*(n0*n0/(1-q)+2*n0*q/(1-q)**2+q*(1+q)/(1-q)**3)
    s3=x*(n0**3/(1-q)+3*n0*n0*q/(1-q)**2+
          3*n0*q*(1+q)/(1-q)**3+q*(1+4*q+q*q)/(1-q)**4)
    ce=26/(4*period**2)*math.sqrt(2/period)*math.exp(2/(alpha*n0))
    cd=26*math.pi/(4*period)*math.sqrt(2/period)*math.exp(4.5/(alpha*n0))
    # Sum k>=1 e^-alpha*n*k; energy k^-1/2<=1,
    # pressure k^1/2<=k. Uniform denominator at n0.
    return {'energy':ce*s2/(1-x),
            'period_derivative_sum':cd*s3/(1-x)**2}
def main():
    checks={}
    def check(name,value):checks[name]=bool(value);assert value,name
    vals,roots=eigenvalues();mu=np.sqrt(np.array([float(x) for x in vals]))
    neu=np.sqrt(np.array([float(a+(n*mp.pi)**2) for n in range(7)]))
    check('seven_ordered_mixed_eigenvalues',len(vals)==7 and all(vals[i]<vals[i+1] for i in range(6)))
    check('full_secular_residuals',max(abs(schur(-x)) for x in roots)<mp.mpf('1e-42'))
    check('exact_dark_odd_modes',all(any(abs(x-(a+(n*mp.pi)**2))<mp.mpf('1e-40') for x in vals) for n in [1,3,5]))
    check('codimension_one_interlacing',all(vals[n]<=a+(n*mp.pi)**2<=vals[n+1] for n in range(6)))
    old=json.loads((HERE/'UV_DEFINITION_NEXT_2026-09-08_RESULT.json').read_text())
    check('prior_full_light_eigenvalue',abs(vals[0]-mp.mpf(old['graph_benchmark']['full_light_s']))<mp.mpf('1e-17'))
    data={}
    for N in [10,14,18]:
        vc,dc,vcm,dcm=scalar_sum(mu,N);vn,dn,vnm,dnm=scalar_sum(neu,N)
        data[str(N)]={'coupled_real_V':vc,'coupled_real_PdP':dc,'imaginary_Q_V':vn,'imaginary_Q_PdP':dn,
          'complete_block_V':vc+vn,'complete_block_PdP':dc+dn,
          'complex_Q_V':2*vn,'complex_Q_PdP':2*dn,
          'complementary_radion_V':vc-vn,'complementary_radion_PdP':dc-dn,
          'individual_coupled_V':vcm,'individual_coupled_PdP':dcm}
    final=data['18'];period=2*math.pi
    image=image_tail(mu[0],18,period)
    # Both seven-mode sums bounded by lightest-mass kernel for each omitted image.
    graph_c=graph_tail(6,period);graph_q=graph_tail(7,period)
    tail={k:14*image[k]+graph_c[k]+graph_q[k] for k in image}
    check('all_complete_block_terms_negative',final['complete_block_V']<0 and all(x<0 for x in final['individual_coupled_V']))
    check('all_complete_block_period_terms_positive',final['complete_block_PdP']>0 and all(x>0 for x in final['individual_coupled_PdP']))
    check('complement_adds_pressure',final['complementary_radion_PdP']>0)
    check('complement_adds_negative_Casimir',final['complementary_radion_V']<0)
    check('image_refinement_stability',abs(data['14']['complete_block_V']-final['complete_block_V'])<1e-17)
    prior=json.loads((HERE/'NEUTRAL_VACUUM_COMPLETION_2026-09-08_RESULT.json').read_text())
    check('conditional_Q_pressure_recovered',abs(final['complex_Q_PdP']-float(prior['cube_N10']['P_dP']))<1e-18)
    # Validate derivative kernel by central period variation; masses fixed.
    h=1e-4
    vplus=scalar_sum(mu,14,period*math.exp(h))[0]+scalar_sum(neu,14,period*math.exp(h))[0]
    vminus=scalar_sum(mu,14,period*math.exp(-h))[0]+scalar_sum(neu,14,period*math.exp(-h))[0]
    check('period_derivative_finite_difference',abs((vplus-vminus)/(2*h)-final['complete_block_PdP'])<1e-9)
    # Sample heat-trace interlacing bound with a sufficiently long dense form Ritz check.
    # Exact proof in note uses the minmax principle rather than this finite sample.
    for ss in [.1,.5,1.,3.]:
        diff=sum(math.exp(-ss*float(x)) for x in vals)-sum(math.exp(-ss*x*x) for x in neu)
        check('positive_heat_difference_'+str(ss),0<diff<=math.exp(-ss*float(vals[0]))+1e-12)
    out={'status':'PASS','checks':checks,'count':len(checks),
      'scope':'Full spatial finite-volume Casimir of the decoupled radion/real-Q Hessian block. The separately displayed imaginary-Q determinant remains conditional on fixed PQ gauge/phase fields. No full PQ determinant, absolute vacuum potential, off-reference tadpole, graviton/other sectors or UV completion.',
      'inputs':{'L0':1,'ML0':1,'mL0':2,'mrL0':'.6','J0':1,'J1':1,'P_i_over_L0':'2*pi','b':1,'no_new_fit':True},
      'mixed_eigenvalues':[str(x) for x in vals],'mixed_masses':[str(mp.sqrt(x)) for x in vals],
      'summations':data,'analytic_omitted_bounds':tail,
      'analytic_bound_components':{'per_mode_base_images':image,'mixed_graph_modes':graph_c,'imaginary_Q_graph_modes':graph_q},
      'each_direction_Pi_dPi':final['complete_block_PdP']/3,
      'each_pressure_after_energy_matching':-final['complete_block_PdP']/3,
      'arithmetic':'55-digit ordinary root evaluation, binary64 SciPy Bessel sums. Analytic truncation bounds exclude arithmetic and input errors.',
      'input_sha256':{n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in [
        'UV_DEFINITION_NEXT_2026-09-08_RESULT.json','NEUTRAL_VACUUM_COMPLETION_2026-09-08_RESULT.json',
        'GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json']},
      'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'COUPLED_SCALAR_CASIMIR_2026-09-08_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
