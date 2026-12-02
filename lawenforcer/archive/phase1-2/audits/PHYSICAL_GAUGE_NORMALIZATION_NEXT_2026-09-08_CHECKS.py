"""Exact tree gauge normalization; reads immutable Card/package and checks matrices."""
import hashlib, importlib.util, json, math
from pathlib import Path
from fractions import Fraction as F
import sympy as s
root=Path(__file__).resolve().parent
cardpath=root/'GATE761A_SYNTHETIC_VALIDATION_CARD.json'
packagepath=root/'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json'
card=json.loads(cardpath.read_text(encoding='utf-8'))
package=json.loads(packagepath.read_text(encoding='utf-8'))
assert hashlib.sha256(cardpath.read_bytes()).hexdigest()=='b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65'
assert hashlib.sha256(packagepath.read_bytes()).hexdigest()=='453616da00700dc44b10be256d4a9e73b8cefb906dc27d699e65b9449b6c6a85'
checks={}
def check(name, test):
    checks[name]=bool(test)
    assert test,name
check('all_six_bulk_coefficients_one',all(v==1 for side in card['bulk_gauge'].values() for v in side['coefficients'].values()))
check('all_tangential_coefficients_zero',all(v==0 for side in card['boundary_gauge']['tangential'].values() for k,v in side.items() if k!='support'))
# Exact Hermitian short-edge matrices, with the package's 2 tr form.
X=s.diag(s.Rational(1,6),s.Rational(1,6),s.Rational(1,6),-s.Rational(1,2))
t3=s.diag(s.Rational(1,2),-s.Rational(1,2))
check('short_X_Gram_2_over_3',2*s.trace(X*X)==s.Rational(2,3))
check('short_SU2_Gram_one',2*s.trace(t3*t3)==1)
# Embedded conventional t^3 colour generator.
tc=s.diag(s.Rational(1,2),-s.Rational(1,2),0)
tc4=s.diag(s.Rational(1,2),-s.Rational(1,2),0,0)
check('colour_embedding_index_one',2*s.trace(tc*tc)==2*s.trace(tc4*tc4)==1)
def M(i,j):
    out=s.zeros(5);out[i,j]=1;out[j,i]=-1;return out
L3=(M(0,1)+M(2,3))/2
R3=(M(0,1)-M(2,3))/2
Q=L3+R3
check('long_left_right_unit_Gram',-s.trace(L3*L3)==-s.trace(R3*R3)==1)
check('long_left_right_orthogonal',s.trace(L3*R3)==0)
check('photon_commutes_with_Wilson',Q*M(3,4)-M(3,4)*Q==s.zeros(5))
check('long_photon_Spin5_Gram_two',-s.trace(Q*Q)==2)
# Native vectors are exactly the actual assembly's common weak+hypercharge column.
vshort=s.Matrix([0,0,1,0,0,1,1]);vlong=s.Matrix([0,0,1,0,0,1,0,0,0,0,1])
rhos=s.diag(4,4,4,4,4,4,s.Rational(8,3));rhol=s.eye(11)
gamma_short=(vshort.T*rhos*vshort)[0]/4
gamma_long=(vlong.T*rhol*vlong)[0]
check('photon_total_17_over_3',gamma_short+gamma_long==s.Rational(17,3))
check('weak_total_two',s.Rational(1,4)*rhos[2,2]+rhol[2,2]==2)
check('hypercharge_total_11_over_3',gamma_short+gamma_long-2==s.Rational(11,3))
# Exact physical sigma B reconstruction on the colour pair.
normal=s.Matrix([[s.Rational(1,5),s.Rational(3,100)],[s.Rational(3,100),s.Rational(6,25)]])
O=s.diag(1,-1);rho=s.diag(4,1);Zi=(rho.inv()*O*normal*O*rho.inv()).inv()
j=s.ones(2,1);Bg=Zi-Zi*j*(j.T*Zi*j).inv()*j.T*Zi
check('colour_sigma_kernel_diagonal',Bg*j==s.zeros(2,1))
check('colour_sigma_coefficient_400_over_107',Bg==s.Rational(400,107)*s.Matrix([[1,-1],[-1,1]]))
# Read actual numeric assembler independently; no mutations or main invocation.
spec=importlib.util.spec_from_file_location('norm_actual_assembly',root/'GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
import numpy as np
arr=mod.electroweak_arrays(card,2/3)
q=mod.electroweak_junction_embedding(0)@np.array([0,0,1,1.])
for theta in [.2,1.2,2.8]:
    qr=mod.electroweak_junction_embedding(theta)@np.array([0,0,1,1.])
    check('actual_Wilson_photon_theta_'+str(theta),np.linalg.norm(qr-q)<1e-14)
check('actual_hypercharge_readout',abs(mod.hypercharge_readout(card,2/3,'representation-successor-sidecar')['inverse_gY_squared']-11/3)<1e-14)
result={'status':'PASS','scope':'exact normalization identities plus labelled numerical transcription controls; no running or empirical fit',
 'check_count':len(checks),'checks':checks,
 'formulas':{'inverse_e_squared':'17*b/3','inverse_gs_squared':'2*b','alpha_s_over_alpha_em':'17/6','inverse_gY_squared_unbroken_reference':'11*b/3','inverse_g2_squared_unbroken_reference':'2*b'},
 'b1_tree':{'e':math.sqrt(3/17),'gs':1/math.sqrt(2),'alpha_em':3/(68*math.pi),'inverse_alpha_em':68*math.pi/3,'alpha_s':1/(8*math.pi)},
 'input_hashes':{'card':hashlib.sha256(cardpath.read_bytes()).hexdigest(),'package':hashlib.sha256(packagepath.read_bytes()).hexdigest()}}
Path(__file__).with_name('PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08_RESULT.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print(json.dumps(result,indent=2))
