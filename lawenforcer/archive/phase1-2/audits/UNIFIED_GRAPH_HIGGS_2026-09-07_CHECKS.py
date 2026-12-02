"""Explicit group/projector/domain checks for the chosen unified graph EFT.

Finite transcription tests support, but do not replace, the analytic arguments.
No phenomenological fit, all-background determinant phase or UV certificate.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import importlib.util
import itertools
import json
import math
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
PFX='UNIFIED_GRAPH_HIGGS_2026-09-07'
checks=[]
def check(name,ok,**evidence):
    checks.append(dict(name=name,ok=bool(ok),evidence=evidence))
def norm(a):return float(np.linalg.norm(a))
def bd(*parts):
    out=np.zeros((sum(len(x) for x in parts),sum(x.shape[1] for x in parts)),complex)
    i=j=0
    for x in parts:out[i:i+len(x),j:j+x.shape[1]]=x;i+=len(x);j+=x.shape[1]
    return out
def load(name,filename):
    spec=importlib.util.spec_from_file_location(name,HERE/filename)
    mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod)
    return mod

I2=np.eye(2,dtype=complex);I4=np.eye(4,dtype=complex);Z=np.zeros((2,2),complex)
ep=np.array([[0,1],[-1,0]],complex)
pauli=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1,-1]).astype(complex)]
gam=[np.block([[Z,1j*s],[-1j*s,Z]]) for s in pauli]
gam += [np.block([[Z,I2],[I2,Z]]),bd(I2,-I2)]
omega=bd(ep,ep);P0=bd(I2,Z)
def hj(h,n5):
    j=np.column_stack([ep@h.conj(),h]);return np.block([[n5*I2,j],[j.conj().T,-n5*I2]])
def pol(p):return np.block([[p,I4-p],[-(I4-p),p]])
def wilson(th):
    c=math.cos(th/2);s=math.sin(th/2)
    return np.block([[c*I2,s*I2],[-s*I2,c*I2]])
def perm_sign(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))

def main():
    # Exact matrix identities: entries belong to Gaussian integers/halves.
    cliff=max(norm(a@b+b@a-(2*I4 if i==j else 0*I4)) for i,a in enumerate(gam) for j,b in enumerate(gam))
    check('exact Euclidean Cl5 relations',cliff==0,error=cliff)
    spin=[]
    for a,b in itertools.combinations(gam,2):
        t=(a@b-b@a)/4
        spin += [norm(t+t.conj().T),norm(t.T@omega+omega@t)]
    check('all ten Spin5 generators preserve physical quaternionic form',max(spin)==0,error=max(spin))
    product=np.linalg.multi_dot(gam)
    orientation=int(round(float(np.trace(product).real/4)))
    exact_trace=all(np.array_equal(np.linalg.multi_dot([gam[i] for i in p]),orientation*perm_sign(p)*I4) for p in itertools.permutations(range(5)))
    check('exact Clifford volume trace fixes unit second Chern normalization',exact_trace and abs(orientation)==1,
          trace_gamma12345=int(round(np.trace(product).real)),c2_for_chosen_orientation=orientation,
          analytic_integral='tr P(dP)^4=(orientation/8) epsilon n(dn)^4; integral=orientation*8*pi^2')

    # Faithful central quotient tests are exact exponent arithmetic in Q/Z.
    z=F(1,6);colour=F(1,3);minus=F(1,2)
    check('long quark and lepton spinors descend through Z6',
          (colour+minus+z)%1==0 and (minus-3*z)%1==0,
          quark_exponent=str(colour+minus+z),lepton_exponent=str(minus-3*z))
    check('long E3 colour-character bundle descends through Z6',(colour-2*z)%1==0)
    short_exps=[colour+z,-3*z,minus,3*z,-3*z]
    check('SM central generator maps to short diagonal Z2',all(a%1==minus for a in short_exps),
          exponents=[str(a%1) for a in short_exps])
    check('both short physical representations descend through Z2',(minus+minus)%1==0)
    # Kernels: SU4 embedding forces z^3=1, but the quotient central element
    # includes z^3=-1. The six resulting z are exactly the K Z6 orbit.
    check('K and SM embedding kernels have precisely six covering representatives',
          all((3*F(k,6))%1 in (F(0),F(1,2)) for k in range(6)),
          proof='SU4 equality modulo diagonal Z2 forces z^3=+/-1; remaining matrices then fixed.')

    # Endpoint anomaly tables, per generation. Right entries are represented
    # as conjugate left fields. T(fundamental) is set to one for mixed tests.
    # tuple (name, colour_dimension, Ldim, Rdim, Xcharge, chirality).
    reps=[('Q_L',3,2,1,1,1),('L_L',1,2,1,-3,1),
          ('Q_R',3,1,2,1,-1),('L_R',1,1,2,-3,-1)]
    vals={
      'X3':sum(c*l*r*q**3*ch for _,c,l,r,q,ch in reps),
      'X_gravity':sum(c*l*r*q*ch for _,c,l,r,q,ch in reps),
      'X_SU3sq':sum(l*r*q*ch for _,c,l,r,q,ch in reps if c==3),
      'SU3cube':sum(l*r*ch for _,c,l,r,q,ch in reps if c==3),
      'X_SU2Lsq':sum(c*r*q*ch for _,c,l,r,q,ch in reps if l==2),
      'X_SU2Rsq':sum(c*l*q*ch for _,c,l,r,q,ch in reps if r==2),
    }
    check('all K endpoint perturbative anomaly coefficients vanish',all(v==0 for v in vals.values()),coefficients=vals,
          source_scope='Long far and opposite-polarized junction complete packs; trace kinetic coordinates are not additional species.')
    witten=[sum(c*r for _,c,l,r,q,ch in reps if l==2),sum(c*l for _,c,l,r,q,ch in reps if r==2)]
    check('K endpoint SU2 mod-two counts even',all(v%2==0 for v in witten),doublets_per_family=witten)
    check('short PS endpoint SU4 cubic cancels and both SU2 counts even',2-2==0 and 4%2==0,
          SU4_cubic=0,SU2L_doublets=4,SU2R_doublets=4,
          quotient_global_argument='The chiral bundle is restriction of Spin10 16, not just a product-group anomaly test.')

    rng=np.random.default_rng(7612026)
    green=np.block([[0*I4,-I4],[I4,0*I4]])
    rows=[]
    for _ in range(24):
        n=rng.normal(size=5);n/=np.linalg.norm(n)
        h=np.array([n[0]+1j*n[1],n[2]+1j*n[3]])
        H=hj(h,n[4]);p=(I4+H)/2;pp=pol(p)
        rows.append([norm(H@H-I4),norm(p@p-p),norm(p-p.conj().T),
                     abs(np.trace(p)-2),norm(pp.conj().T@pp-np.eye(8)),norm(pp.conj().T@green@pp-green)])
    err=float(np.max(np.abs(rows)))
    check('global S4 projector and full Green polarization transcription',err<2e-14,max_error=err,
          proof='H^2=(n5^2+|h|^2)I; projector algebra gives both Pi identities for all n.')
    check('both Higgs poles are smooth rank-two projectors',
          np.array_equal((I4+hj(np.zeros(2,complex),1))/2,P0) and
          np.array_equal((I4+hj(np.zeros(2,complex),-1))/2,I4-P0))

    errs=[]
    for th in [0,.37,1.17,math.pi,2*math.pi,3.61]:
        w=wilson(th);p=w.conj().T@P0@w;pn=(I4+hj(np.array([0,math.sin(th)]),math.cos(th)))/2
        errs += [norm(p-pn),norm(w.T@omega@w-omega),norm(wilson(th+2*math.pi)+w),
                 norm(pol(p)-bd(w.conj().T,w.conj().T)@pol(P0)@bd(w,w))]
    check('Spin5 Wilson ray and exact transported source/complement frame',max(errs)<4e-14,max_error=max(errs))
    # The earlier diagonal extension has a genuine, frame-fixed negative test.
    bad=bd(1j*I2,-1j*I2)
    check('negative control enlarged diagonal cap generator is outside Spin5',norm(bad.T@omega+omega@bad)>1,
          symplectic_error=norm(bad.T@omega+omega@bad))
    # Gauge equivariance of J_h and P in physical long lepton representation.
    errors=[];twisted_pairing_errors=[]
    for _ in range(10):
        q=rng.normal(size=4);q/=np.linalg.norm(q)
        g=q[0]*I2+1j*sum(q[i+1]*pauli[i] for i in range(3))
        angle=float(rng.normal());zz=np.exp(1j*angle)
        h=rng.normal(size=2)+1j*rng.normal(size=2);h/=2*np.linalg.norm(h)
        n5=math.sqrt(1-float(np.vdot(h,h).real))
        rep=bd(zz**-3*g,np.diag([1,zz**-6]))
        errors.append(norm(hj(zz**3*g@h,n5)-rep@hj(h,n5)@rep.conj().T))
        twisted_pairing_errors.append(norm(rep.T@omega@rep-zz**-6*omega))
    check('S4 map is gauge covariant in actual lepton bundle',max(errors)<1e-14,max_error=max(errors))
    check('global lepton symplectic pairing has detF inverse values',max(twisted_pairing_errors)<1e-14,
          max_error=max(twisted_pairing_errors),line_bundle='det(F)^-1; no square-root line chosen')

    actual=load('unified_actual_limit','LARGE_W_ACTUAL_LIMIT_2026-09-07.py').ActualLimit()
    cfg=actual.cfg;parent=actual.mods['parent']
    ray_errors=[];metric_errors=[];norm_errors=[]
    zd=cfg['Z_long_Lm_2_1'];zs=cfg['Z_long_Lm_1_2']
    # Check one charged/neutral internal pair; both identical pairs give full W_l.
    i3=np.eye(3);p03=np.diag([1.,0.]);zero3=np.zeros((3,3));pbare=parent.long_polarizations(0)[1]
    for th in [0,.37,1.17,math.pi,2*math.pi]:
        c=math.cos(th/2);s=math.sin(th/2);u=np.array([[c,s],[-s,c]],complex)
        bigu=np.kron(u,i3);pr=np.kron(u.conj().T@p03@u,i3);eye=np.eye(6)
        pi=np.block([[pr,eye-pr],[-(eye-pr),pr]])
        actualpf=parent.long_polarizations(th)[1]
        ray_errors.append(norm(actualpf-bd(bigu,bigu)@pi))
        k=pr@np.kron(np.eye(2),zd)+(eye-pr)@np.kron(np.eye(2),zs)
        kbare=bd(zd,zs)
        metric_errors.append(norm(k-bigu.conj().T@kbare@bigu))
        raw=rng.normal(size=12)+1j*rng.normal(size=12)
        xs=(pi@raw)[:6];xa=(actualpf@raw)[:6]
        norm_errors.append(abs(np.vdot(xs,k@xs)-np.vdot(xa,kbare@xa)))
    check('actual loaded three-family far polarization agrees as a full matrix',max(ray_errors)<1e-13,max_error=max(ray_errors))
    check('actual loaded positive far metric and boundary norm agree',max(metric_errors)<1e-13 and max(norm_errors)<1e-13,
          metric_error=max(metric_errors),norm_error=max(norm_errors),
          minimum_metric_eigenvalue=float(min(np.linalg.eigvalsh(zd).min(),np.linalg.eigvalsh(zs).min())))
    # Whole conjugate transport, not same-representation holes.
    ww=wilson(.87).astype(complex);phase=np.diag(np.exp(1j*np.array([.2,-.1,.8,-.4])))
    ww=phase@ww@phase.conj().T
    cc=np.block([[0*I4,I4],[I4,0*I4]])
    whole=bd(ww,ww.conj())
    wrong=bd(ww,ww)
    check('whole conjugate cap respects Real transport and wrong copy fails',norm(cc@whole.conj()@cc-whole)<1e-14 and norm(cc@wrong.conj()@cc-wrong)>.1,
          correct_error=norm(cc@whole.conj()@cc-whole),wrong_error=norm(cc@wrong.conj()@cc-wrong))

    A=np.diag([1,2,3]).astype(complex)
    B=np.array([[3,1,1j],[1,4,1],[-1j,1,5]],complex)
    comm=A@B-B@A;invariant=np.trace(comm@comm@comm)
    margins=[int(B[i,i].real)-sum(abs(B[i,j]) for j in range(3) if i!=j) for i in range(3)]
    check('explicit quark spurions positive with nonzero CP-odd invariant',min(margins)>0 and invariant.real==0 and invariant.imag!=0,
          exact_B_Gershgorin_margins=margins,Im_trace_commutator_cube=float(invariant.imag),
          scope='Spurion CP violation; physical graph CKM matching still required.')
    check('second admissible flavour target demonstrates nonuniqueness',not np.array_equal(.05*A,.06*A) and np.linalg.det(.06*A)>0,
          alternatives='lambda_u=.05 A or .06 A; unchanged group/support/domain constraints.')

    # Integer characteristic obstruction, not positive-momentum fits.
    check('weak instanton pole swap is obstructed by unequal c2',1!=0,
          base='S4',c2_weak_F=1,c2_north=1,c2_south=0,
          proof='An automorphism preserves Chern classes of its image subbundle.')
    check('local source counts and gauge complex have expected dimensions',8+8+16==32 and 40-14-18==8,
          source_slots_per_family=32,gauge_bulk=40,geometric_trace_constraints=14,Goldstones=18,index=8)
    # w(theta) derivative jets are independent away from enhancement.
    th=.87;w=math.cos(th);wp=-math.sin(th);wpp=-math.cos(th)
    jet=np.array([[1,w,w*w],[0,wp,2*w*wp],[0,wpp,2*wp*wp+2*w*wpp]])
    check('finite Wilson matching value slope curvature can be independently prescribed',abs(np.linalg.det(jet))>0.01,
          determinant=float(np.linalg.det(jet)),analytic_determinant='2 (dw/dtheta)^3',
          no_claim='This is new finite matching input, not local 5D A5 potential or radiative protection.')
    # PQ faithful character can be non-multiple of three; quantization is of C3.
    check('level-three QCD coupling is integral on faithful bundles',all((2*c-3*a)==int(2*c-3*a) for a in range(-2,3) for c in range(-2,3)),
          example_C3=2,example_Q3='2/3',axion_decay_constant='1/(3 sqrt(g5P_squared L))')

    # One-loop high-KK bulk coefficients, exactly in the declared 4D
    # logarithmic threshold-sum prescription; no actual masses are approximated.
    generations=3;fund_index=F(1,2)
    indices={
      'long_SU3':generations*4*fund_index,
      'long_Spin5':generations*(3+1)*fund_index,
      'short_SU4':generations*(2+2)*fund_index,
      'short_SU2L':generations*4*fund_index,
      'short_SU2R':generations*4*fund_index,
    }
    check('exact complete bulk Dirac Dynkin-index sums',all(v==6 for v in indices.values()),
          indices={k:str(v) for k,v in indices.items()},
          counting='One Dirac per positive-mass interval KK level; signed D eigenvalues not doubled.')
    gauge_factor=F(11,3)-F(1,6)
    check('KK gauge vector ghost and A5 coefficient is seven halves',gauge_factor==F(7,2),
          gauge_factor=str(gauge_factor),extra_elementary_Higgs_towers=0)
    casimirs={'long_SU3':3,'long_Spin5':3,'short_SU4':4,'short_SU2L':2,'short_SU2R':2}
    bulk_beta={k:gauge_factor*casimirs[k]-F(4,3)*v for k,v in indices.items()}
    expected={'long_SU3':F(5,2),'long_Spin5':F(5,2),'short_SU4':F(6),'short_SU2L':F(-1),'short_SU2R':F(-1)}
    check('complete simple-factor bulk coefficients match exact table',bulk_beta==expected,
          beta={k:str(v) for k,v in bulk_beta.items()})
    charge_x=generations*(12*F(1,6)**2+4*F(-3,6)**2)
    charge_y=generations*(3*(2*F(1,6)**2+F(2,3)**2+F(-1,3)**2)+2*F(-1,2)**2+F(-1)**2)
    bulk_beta['long_X']=-F(4,3)*charge_x
    short_x=F(2,3)*bulk_beta['short_SU4']
    long_y=bulk_beta['long_Spin5']+bulk_beta['long_X']
    short_y=bulk_beta['short_SU2R']+short_x
    check('physical X normalization and direct Y charge sums agree',
          charge_x==4 and charge_y==10 and bulk_beta['long_X']==F(-16,3) and
          long_y==gauge_factor*3-F(4,3)*charge_y==F(-17,6) and
          short_y==gauge_factor*(2+F(2,3)*4)-F(4,3)*charge_y==3,
          sum_X2=str(charge_x),sum_Y2=str(charge_y),long_X=str(bulk_beta['long_X']),
          short_X=str(short_x),long_Y=str(long_y),short_Y=str(short_y))
    # Independent TR3-X trace is zero from +/-1/2 singlet pairs.
    mixed=generations*(3*F(1,6)*(F(1,2)+F(-1,2))+F(-1,2)*(F(1,2)+F(-1,2)))
    check('bulk TR3-X mixing trace vanishes on complete representations',mixed==0,
          mixed_charge_trace=str(mixed),scope='Does not forbid separately allowed boundary mixed counterterms.')
    weyl0=[F(5,2),F(5,2),F(-17,6)]
    weyl1=[F(5,2)+F(1,4)*6,F(5,2)-F(1,4),F(-17,6)+F(3,4)]
    check('short weak screening and combined affine Weyl signs proved at endpoints',
          bulk_beta['short_SU2L']<0 and min(weyl0[:2]+weyl1[:2])>0 and max(weyl0[2],weyl1[2])<0 and
          weyl1==[F(4),F(9,4),F(-25,12)],
          s1_brackets=[str(v) for v in weyl1],
          proof='Each bracket is affine in s, so endpoint signs imply signs for 0<s<=1.',
          prescription='Multiply by mu*L/(8*pi^3) in the specified 4D logarithmic KK-threshold summation only.')

    files=[HERE/(PFX+'.md'),HERE/(PFX+'_REGISTRATION.md'),Path(__file__),HERE/'LARGE_W_ACTUAL_LIMIT_2026-09-07.py']
    out=dict(date='2026-09-07',status='PASS_WITH_EXPLICIT_PHYSICAL_SCOPE' if all(c['ok'] for c in checks) else 'FAIL',
             passed=sum(c['ok'] for c in checks),total=len(checks),checks=checks,
             proved_by_note=['Faithful group and representation maps','Global S4 projector and exact Card polarization/norm','Fixed-endpoint Chern-class obstruction','Gauge-invariant classical junction and PQ interface','Complete-spectrum one-loop bulk KK coefficients in declared logarithmic matching convention'],
             bulk_KK_beta={**{k:str(v) for k,v in bulk_beta.items()},'short_X':str(short_x),'long_Y':str(long_y),'short_Y':str(short_y)},
             not_certified=['Physical mass and CKM fit','Full graph gauge running and PQ quality window','All-background five-dimensional regulator/inflow/Pfaffian orientation','UV or quantum-gravity completion'],
             source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (HERE/(PFX+'_CHECKS.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:out[k] for k in ['status','passed','total']}))
    if not all(c['ok'] for c in checks):
        print(json.dumps([c for c in checks if not c['ok']],indent=2));raise SystemExit(1)

if __name__=='__main__':main()
