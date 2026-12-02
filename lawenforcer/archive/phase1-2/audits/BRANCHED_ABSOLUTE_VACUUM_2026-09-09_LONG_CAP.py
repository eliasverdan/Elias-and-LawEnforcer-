import argparse,importlib.util,json,pathlib,sys,warnings
parser=argparse.ArgumentParser();parser.add_argument('--deps');args=parser.parse_args()
if args.deps:sys.path.insert(0,args.deps)
import numpy as np
from scipy.integrate import quad,IntegrationWarning
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('absolute',HERE/'BRANCHED_ABSOLUTE_VACUUM_2026-09-09_MODEL.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
n=2;delta=128*m.T
a=m.evaluate(n,delta,0,96);b=m.evaluate(n,delta,0,192)
warnings_seen=[];direct=[];errors=[]
for idx,degree in [(1,5),(2,6)]:
    # Derivative remainders have their new support at p~1/delta; use v=p delta.
    def fn(v):return float(m.remainder(v/delta,n,delta,0)[idx])*v**3/delta**4
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always',IntegrationWarning)
        val,err=quad(fn,0,np.inf,epsabs=2e-10/delta**degree,epsrel=2e-11,limit=400)
    warnings_seen.extend(str(w.message) for w in caught)
    local=(-4*m.coefficient(n)/delta**5) if idx==1 else (20*m.coefficient(n)/delta**6)
    direct.append(val+local);errors.append(err)
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter('always',IntegrationWarning)
    shape,serr=quad(lambda v:float(m.shape_kernel(v,n,delta,0))*v**3,0,np.inf,
                    epsabs=2e-10/delta**6,epsrel=2e-11,limit=400)
warnings_seen.extend(str(w.message) for w in caught)
checks=[]
for key,val,degree in [('V_delta',direct[0],5),('V_delta_delta',direct[1],6),('shape_coefficient',shape,6)]:
    err=abs(b[key]-val)*delta**degree
    refinement=abs(a[key]-b[key])*delta**degree
    checks.append(dict(quantity=key,scaled_error=err,refinement=refinement,passed=err<2e-7 and refinement<2e-7))
out=dict(registration='BRANCHED_ABSOLUTE_VACUUM_2026-09-09_LONG_CAP_REGISTRATION.md',
    order96=a,order192=b,adaptive_common_derivatives=direct,adaptive_errors=errors,
    adaptive_shape=shape,adaptive_shape_error=serr,checks=checks,warnings=warnings_seen,
    passed=all(c['passed'] for c in checks) and not warnings_seen,
    scope='A conditional common-length stationary point would still have a negative physical branch-shape direction; no matching coefficient is derived.')
(HERE/'BRANCHED_ABSOLUTE_VACUUM_2026-09-09_LONG_CAP.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2))
if not out['passed']:sys.exit(1)
