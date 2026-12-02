"""Independent source-norm derivation and quadrature review of the locality witness."""
from pathlib import Path
import ast
import hashlib
import json
import mpmath as mp
import sympy as s

HERE=Path(__file__).resolve().parent
source=HERE/'FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_CHECKS.py'
saved=json.loads((HERE/'FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_RESULT.json').read_text())
mp.mp.dps=45
# Load only the three pure functions, avoiding the author's run and output writes.
tree=ast.parse(source.read_text(encoding='utf-8'))
functions=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['quantities','kernel','integrand']]
namespace={'mp':mp}
exec(compile(ast.Module(body=functions,type_ignores=[]),str(source),'exec'),namespace)
integrand=namespace['integrand']
panels=list(map(mp.mpf,['1e-12','.0001','.001','.01','.1','.3','.6','1','2','4','8','16']))
# This uses mpmath's tanh-sinh rule, independently of the author's float-node Gauss rule.
independent=mp.quad(integrand,panels)
checks={}
checks['different_quadrature_rule_agrees_to_twenty_two_absolute_places']=abs(independent-mp.mpf(saved['numerical']['I_linear_kappa']))<mp.mpf('1e-22')

# Exact zero-mode source solve using the original long-edge polarizations.
c,t,g=s.symbols('c t g',nonzero=True,real=True)
PJ=s.Matrix([[0,0,1,0],[0,1,0,0],[1,0,0,0],[0,0,0,-1]])
PF=s.Matrix([[1,0,0,0],[0,0,0,1],[0,0,1,0],[0,-1,0,0]])
R=s.Matrix([[c,t],[-t,c]])
T=PF*s.diag(R,R)*PJ.T
N=T[2:,:2];D=T[2:,2:]
y=s.Matrix([-g,0]);x=-N.inv()*D*y
far=s.simplify(T*x.col_join(y))
checks['left_external_long_junction_source']=x==s.Matrix([0,-g*t/c])
checks['actual_long_far_complement_vanishes']=far[2:,0]==s.zeros(2,1)
bulk=(x.T*x+y.T*y)[0]
far_norm=(far.T*far)[0]
full=s.expand(bulk+(x.T*x)[0]+far_norm)
full=s.factor(full.subs(t**4,(1-c*c)**2).subs(t*t,1-c*c))
checks['augmented_long_norm_includes_bulk_junction_and_far']=s.simplify(full-g*g*(3-c*c)/(c*c))==0

ZL=mp.mpf('2.25')+mp.mpf('.01')*(mp.sin(mp.mpf('.5'))**2+2)/mp.cos(mp.mpf('.5'))**2
ZR=mp.mpf('2.25')
physical=independent/(4*100**2*mp.sqrt(ZL*ZR))
checks['independently_normalized_projected_coefficient_agrees']=abs(physical-mp.mpf(saved['numerical']['projected_mass_coefficient_L0_inverse']))<mp.mpf('1e-26')
checks['radial_measure_times_actual_vertices']=s.simplify((2*s.pi**2)/(2*s.pi)**4/s.Integer(4)-1/(32*s.pi**2))==0

out={'status':'PASS' if all(checks.values()) else 'FAIL','count':len(checks),'checks':checks,
     'independent_integral_tanh_sinh':mp.nstr(independent,32),'independent_normalized_coefficient_L0_inverse':mp.nstr(physical,32),
     'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
     'scope':'Independent quadrature is diagnostic, with endpoints 1e-12 and16. The author directed lower-bound certificate proves nonzero sign. Exact original-polarization zero-mode norm is independently derived here. No total-mass or vacuum-selection claim.'}
(HERE/'FLAVOUR_LOCALITY_INDEPENDENT_REVIEW_2026-09-09_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2));assert all(checks.values()),checks
