"""Independent structural and arithmetic controls for the narrow prediction paper."""
from pathlib import Path
import importlib.util,json
import sympy as s
import mpmath as mp
HERE=Path(__file__).resolve().parent
def module(name,filename):
    spec=importlib.util.spec_from_file_location(name,HERE/filename)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj
checks={}
J=s.Matrix([[0,1],[-1,0]])
I=s.eye(2)
PLj=s.diag(1,-1);PLf=I
PRj=s.Matrix([[0,1],[1,0]]);PRf=J
checks['short_left_polarization_orientation']=PLj*J*PLj.T==-J and PLf*J*PLf.T==J
checks['short_right_polarization_orientation']=PRj*J*PRj.T==-J and PRf*J*PRf.T==J
Z=s.zeros(2);J4=Z.row_join(I).col_join((-I).row_join(Z))
PJ=s.Matrix([[0,0,1,0],[0,1,0,0],[1,0,0,0],[0,0,0,-1]])
PF=s.Matrix([[1,0,0,0],[0,0,0,1],[0,0,1,0],[0,-1,0,0]])
checks['long_junction_polarization_orientation']=PJ*J4*PJ.T==-J4
checks['long_far_polarization_orientation']=PF*J4*PF.T==J4
t=s.symbols('t',real=True)
rot=s.Matrix([[s.cos(t),s.sin(t)],[-s.sin(t),s.cos(t)]])
rr=s.diag(rot,rot)
checks['long_rotation_preserves_green_form']=s.simplify(rr*J4*rr.T-J4)==s.zeros(4)
x,b=s.symbols('x b',real=True)
cut=s.integrate(x*(1-x),(x,(1-b)/2,(1+b)/2))
checks['cut_normalization_exact']=s.simplify(cut-b*(3-b*b)/12)==0
r,e=s.symbols('r e',positive=True)
checks['ratio_upper_monotone_in_correction']=s.simplify(s.diff(r*(1+e)/(1-e),e)-2*r/(1-e)**2)==0
brackets=[(s.Rational('.005757447708'),s.Rational('.005757447710')),
          (s.Rational('.008284624390'),s.Rational('.008284624393')),
          (s.Rational('.009770543460'),s.Rational('.009770543463'))]
rem=s.Integer(55230)-sum(hi**-2 for _,hi in brackets)
checks['exact_rational_remainder_below17p43']=bool(rem<s.Rational('17.43'))
checks['exact_rational_additional_root_gap_above0p239']=bool(s.Rational('17.43')<s.Rational('.239')**-2)
checks['exact_rational_ratio_below1p44']=bool(brackets[1][1]/brackets[0][0]<s.Rational('1.44'))
moment=module('review_moment','PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08.py')
roots=module('review_roots','PREDICTION_ROOT_CERTIFICATE_2026-09-08.py')
mp.iv.dps=70
M0,M1,M2=moment.matrix_jets(moment.exact_config());inv=M0**-1
B1=inv*M1;B2=inv*M2;S=sum((B2-B1*B1/2)[i,i] for i in range(24))
f0=mp.iv.det(M0);cs=roots.config()
anchors=[]
for text in ['.00000001','.00000002']:
    lam=mp.iv.mpf(text)
    residual=roots.determinant(lam,cs)/f0-(1-S*lam**2)
    good=bool(abs(residual)<mp.iv.mpf('1e-20'))
    checks['independent_physical_axis_taylor_anchor_'+text]=good
    anchors.append({'lambda':text,'absolute_residual_upper_diagnostic':str(abs(residual).b)})
result={'status':'PASS' if all(checks.values()) else 'FAIL','count':len(checks),
        'checks':checks,'physical_vs_euclidean_transcription_anchors':anchors,
        'scope':'Exact symbolic Green-form and cut controls; exact rational gap bound; interval numerical transcription anchors. Operator self-adjointness and global Hadamard product remain analytic proof inputs.'}
(HERE/'PREDICTION_FINAL_REVIEW_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2));assert all(checks.values()),checks
