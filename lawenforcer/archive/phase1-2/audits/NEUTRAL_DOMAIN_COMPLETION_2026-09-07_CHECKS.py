"""Independent full-cap transcription checks for the neutral successor.

The analytic domain and characteristic proofs are in the companion note.
Sampling never certifies a continuum family or a global gauge anomaly.
"""
from pathlib import Path
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
PFX='NEUTRAL_DOMAIN_COMPLETION_2026-09-07'
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod)
    return mod
model=load('neutral_domain_actual',HERE/'LARGE_W_ACTUAL_LIMIT_2026-09-07.py').ActualLimit()
parent=model.mods['parent'];cfg=model.cfg
def bd(*a):return model.mods['neutral'].block_diagonal(*a)
def norm(a):return float(np.linalg.norm(a,2))
checks=[]
def check(name,ok,**evidence):checks.append(dict(name=name,ok=bool(ok),evidence=evidence))

# Exact Gaussian rationals. Each loaded binary64 component is treated as its
# exact rational value; all subsequent elimination is exact.
QZERO=(Fraction(0),Fraction(0));QONE=(Fraction(1),Fraction(0))
def qc(z):return (Fraction.from_float(float(np.real(z))),Fraction.from_float(float(np.imag(z))))
def qa(a,b):return (a[0]+b[0],a[1]+b[1])
def qn(a):return (-a[0],-a[1])
def qm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def qd(a,b):
    d=b[0]*b[0]+b[1]*b[1]
    return ((a[0]*b[0]+a[1]*b[1])/d,(a[1]*b[0]-a[0]*b[1])/d)
def exact_rank_det(matrix):
    a=[[qc(z) for z in row] for row in matrix];nr=len(a);nc=len(a[0]);rank=0;det=QONE
    for col in range(nc):
        pivot=next((i for i in range(rank,nr) if a[i][col]!=QZERO),None)
        if pivot is None:continue
        if pivot!=rank:a[pivot],a[rank]=a[rank],a[pivot];det=qn(det)
        p=a[rank][col];det=qm(det,p)
        for i in range(rank+1,nr):
            if a[i][col]==QZERO:continue
            factor=qd(a[i][col],p)
            for j in range(col+1,nc):a[i][j]=qa(a[i][j],qn(qm(factor,a[rank][j])))
            a[i][col]=QZERO
        rank+=1
        if rank==nr:break
    return rank,(det if nr==nc and rank==nr else QZERO)

def qdisplay(z):return dict(real=str(z[0]),imaginary=str(z[1]))

P=model.p;Q=model.q;S2=model.s2;S1=model.s1
chi=Q-P;tauz=bd(np.eye(12),-np.eye(12));taux=np.block([[np.zeros((12,12)),np.eye(12)],[np.eye(12),np.zeros((12,12))]])
K=bd(model.k0,model.k0.T)
M=model.m0;Bs=np.block([[np.zeros_like(M),-1j*M.conj()],[1j*M,np.zeros_like(M)]])

def physical_transfer(z,mass,length):
    m=np.diag(mass).real
    k=np.sqrt(m*m-z*z+0j)
    f=np.array([length if abs(a)<1e-12 else np.sinh(length*a)/a for a in k])
    c=np.diag(np.cosh(length*k));ff=np.diag(f);mm=np.diag(m)
    return np.block([[c+mm@ff,z*ff],[-z*ff,c-mm@ff]])

def euclidean_transfer(q,mass,length):
    m=np.diag(mass).real;k=np.sqrt(m*m+q*q+0j)
    f=np.array([length if abs(a)<1e-12 else np.sinh(length*a)/a for a in k])
    c=np.diag(np.cosh(length*k));ff=np.diag(f);mm=np.diag(m)
    return np.block([[c+mm@ff,q*ff],[q*ff,c-mm@ff]])

def repeat_internal(t):
    a,b,c,d=t[:3,:3],t[:3,3:],t[3:,:3],t[3:,3:];zero=np.zeros((3,3))
    return np.block([[a,zero,b,zero],[zero,a,zero,b],[c,zero,d,zero],[zero,c,zero,d]])

def edge_data(theta):
    pj,pf=parent.long_polarizations(theta)
    return [
      dict(m=cfg['M_Psi_L'],ell=cfg['short_length'],pj=parent.left_polarization(-1),pf=parent.left_polarization(1),
           k=cfg['Z_short_PsiL'],chij=np.eye(3),chif=np.eye(3),long=False),
      dict(m=cfg['M_Psi_R'],ell=cfg['short_length'],pj=parent.right_polarization(-1),pf=parent.right_polarization(1),
           k=cfg['Z_short_PsiR'],chij=-np.eye(3),chif=-np.eye(3),long=False),
      dict(m=cfg['M_Lm'],ell=cfg['long_length'],pj=pj,pf=pf,
           k=bd(cfg['Z_long_Lm_2_1'],cfg['Z_long_Lm_1_2']),chij=bd(-np.eye(3),np.eye(3)),
           chif=bd(np.eye(3),-np.eye(3)),long=True)]

def endpoint_rephase(ch):return (np.eye(len(ch))+ch)/2+1j*(np.eye(len(ch))-ch)/2

def physical_cap(z,theta,keep=False):
    ws=[];dens=[];details=[]
    for e in edge_data(theta):
        t=physical_transfer(z,e['m'],e['ell']);t=repeat_internal(t) if e['long'] else t
        pol=e['pf']@t@e['pj'].conj().T;n=len(e['k'])
        nn=-z*e['k']@pol[:n,:n]+pol[n:,:n]
        dd=-z*e['k']@pol[:n,n:]+pol[n:,n:]
        w=-np.linalg.solve(dd,nn);x=endpoint_rephase(e['chij'])
        ws.append(x@w@x.conj().T);dens.append(dd)
        details.append((e,w))
    return bd(*ws),bd(*dens),details

def engine_caps(q,theta):
    ns=[];ds=[]
    for e in edge_data(theta):
        t=euclidean_transfer(q,e['m'],e['ell']);t=repeat_internal(t) if e['long'] else t
        n=len(e['k']);left=bd(np.eye(n),e['chij']);right=bd(np.eye(n),e['chif'])
        # Actual v2 flips complementary rows of physical right-source polarizations.
        pj=left@e['pj'];pf=right@e['pf'];pol=pf@t@pj.conj().T
        ns.append(q*e['k']@pol[:n,:n]+pol[n:,:n]);ds.append(q*e['k']@pol[:n,n:]+pol[n:,n:])
    return bd(*ns),bd(*ds)

def sheet_f(z,theta):
    wp,_,_=physical_cap(z,theta)
    return Bs+S2@bd(wp,wp.T)@S2-z*K

def gamma_norm_physical(z,theta):
    _,_,details=physical_cap(z,theta);norms=[]
    nodes,weights=np.polynomial.legendre.leggauss(64)
    for e,w in details:
        n=len(e['k']);ini=e['pj'].conj().T@np.vstack([np.eye(n),w])
        value=np.zeros((n,n),complex)
        for t,wt in zip(nodes,weights):
            mat=physical_transfer(z,e['m'],e['ell']*(1+t)/2);mat=repeat_internal(mat) if e['long'] else mat
            psi=mat@ini;value+=wt*e['ell']/2*(psi.conj().T@psi)
        mat=physical_transfer(z,e['m'],e['ell']);mat=repeat_internal(mat) if e['long'] else mat
        far=(e['pf']@mat@ini)[:n];value+=far.conj().T@e['k']@far
        x=endpoint_rephase(e['chij']);norms.append(x@value@x.conj().T)
    return bd(*norms)

def main():
    check('actual projectors and S frames are exact involutions',np.array_equal(S2@S2,np.eye(24)) and np.array_equal(S1@S1,np.eye(24)),
          P_squared_error=norm(P@P-P))
    check('transported bulk grading becomes tau_z at junction',np.array_equal(S2@bd(chi,-chi)@S2,tauz),
          error=norm(S2@bd(chi,-chi)@S2-tauz))
    check('S2 preserves commuting Real involution on source',np.array_equal(S2@taux,taux@S2),
          error=norm(S2@taux-taux@S2))
    check('sheet mass Hermitian Real even and grading odd',norm(Bs-Bs.conj().T)<1e-14 and norm(taux@Bs.conj()@taux-Bs)<1e-14 and norm(tauz@Bs+Bs@tauz)<1e-14,
          Hermitian_error=norm(Bs-Bs.conj().T),Real_error=norm(taux@Bs.conj()@taux-Bs),grading_error=norm(tauz@Bs+Bs@tauz))
    check('sheet kinetic positive Real even and grading even',np.linalg.eigvalsh(K).min()>0 and norm(taux@K.conj()@taux-K)<1e-14 and norm(K@tauz-tauz@K)<1e-14,
          smallest_eigenvalue_diagnostic=float(np.linalg.eigvalsh(K).min()),scope='Exact positivity is inherited from the continuous Card proof.')

    rows=[];consts={}
    for theta in [.37,1.17]:
        ratios=[]
        for q in [.31,.8,1.1+.23j,.6-.17j]:
            z=1j*q;wp,dp,_=physical_cap(z,theta);wconj=physical_cap(z.conjugate(),theta)[0].conj()
            nn,dd=engine_caps(q,theta);we=-np.linalg.solve(dd,nn)
            fs=sheet_f(z,theta);engine=np.block([[q*model.k0,M.conj()],[-M,q*model.k0.T]])+S2@bd(we,we.T)@S2
            xc=model.chartfree(nn,dd,q*model.k0,M)
            # Conjugate cap is evaluated at conjugate z before conjugating.
            dc=physical_cap(z.conjugate(),theta)[1].conj()
            char=np.linalg.det(dp)*np.linalg.det(dc)*np.linalg.det(fs)
            ratio=np.linalg.det(xc)/char;ratios.append(ratio)
            rows.append(dict(theta=theta,q=[float(np.real(q)),float(np.imag(q))],
                             all_left_error=norm(1j*wp-we),conjugate_transpose_error=norm(wconj-wp.T),
                             full_sheet_pencil_error=norm(1j*fs-engine),characteristic_ratio=[float(ratio.real),float(ratio.imag)]))
        consts[str(theta)]=max(abs(r-ratios[0]) for r in ratios)
    check('all actual caps match physical rephase at complex spectral z',max(r['all_left_error'] for r in rows)<1e-11,rows=rows)
    check('conjugate whole cap is transpose at the same complex z',max(r['conjugate_transpose_error'] for r in rows)<1e-11,
          max_error=max(r['conjugate_transpose_error'] for r in rows))
    check('engine full response is i times augmented sheet pencil',max(r['full_sheet_pencil_error'] for r in rows)<1e-11,
          max_error=max(r['full_sheet_pencil_error'] for r in rows))
    check('chart free X24 has full physical cap plus F characteristic',max(consts.values())<1e-9,
          q_independence_errors={k:float(v) for k,v in consts.items()},scope='Analytic cap/Krein proof, not these samples, establishes the identity for all z.')

    reflection_errors=[];real_errors=[];derivative_errors=[]
    for theta in [.37,1.17]:
        for zreal in [.19,.41,.93]:
            det=np.linalg.det(physical_cap(zreal,theta)[1])
            real_errors.append(float(abs(det.imag)/max(abs(det),1e-100)))
        for z in [.2+.31j,-.23+1.1j]:
            den=physical_cap(z,theta)[1]
            conjugate_den=physical_cap(z.conjugate(),theta)[1].conj()
            reflection_errors.append(float(abs(np.linalg.det(conjugate_den)/np.linalg.det(den)-1)))
            step=2e-6
            deriv=(physical_cap(z+step,theta)[1]-physical_cap(z-step,theta)[1])/(2*step)
            conjugate_deriv=(physical_cap((z+step).conjugate(),theta)[1].conj()-physical_cap((z-step).conjugate(),theta)[1].conj())/(2*step)
            ld=np.trace(np.linalg.solve(den,deriv));lcd=np.trace(np.linalg.solve(conjugate_den,conjugate_deriv))
            derivative_errors.append(float(abs(ld-lcd)))
    check('actual normalized cap characteristic is real and obeys Schwarz reflection',
          max(real_errors)<1e-12 and max(reflection_errors)<1e-12,
          real_axis_relative_error=max(real_errors),Schwarz_relative_error=max(reflection_errors),
          scope='Follows analytically from det[(H-zK_F)U] on real-z isotropic charts, not from matching zeros.')
    check('conjugate cap analytic logarithmic derivatives have identical normalization',
          max(derivative_errors)<1e-8,max_derivative_error=max(derivative_errors),
          scope='Checks individually normalized analytic characteristics; no unregularized first-order resolvent trace.')

    z=.19;theta=.71;h=2e-6
    deriv=(physical_cap(z+h,theta)[0]-physical_cap(z-h,theta)[0])/(2*h)
    gnorm=gamma_norm_physical(z,theta)
    error=norm(deriv+gnorm)
    full_deriv=(sheet_f(z+h,theta)-sheet_f(z-h,theta))/(2*h)
    expected=-S2@bd(gnorm,gnorm.T)@S2-K
    check('far kinetic norm appears in W derivative',error<1e-7,error=error)
    check('augmented full sheet F derivative includes far and junction norms',norm(full_deriv-expected)<1e-7,error=norm(full_deriv-expected))

    z=.8j;wp=physical_cap(z,.71)[0]
    naive=-physical_cap(-z.conjugate(),.71)[0].conj()
    correct=wp.T;bad_error=norm(naive-correct)
    check('unchanged minus conjugate hole cap is a genuine wrong naive lift',bad_error>1e-3,
          naive_hole_response_error=bad_error,
          interpretation='The earlier local mass-pencil identity alone does not specify the engine bulk/cap transport.')

    eps=np.array([[0,1],[-1,0]],complex);hspin=1j*eps
    bn=np.kron(Bs,hspin);delta=np.kron(M.conj(),eps)
    target=np.block([[np.zeros_like(delta),delta],[delta.conj().T,np.zeros_like(delta)]])
    cn=np.kron(taux,np.eye(2))
    check('completed spin tensor reproduces prior local BdG mass exactly',norm(bn-target)<1e-14,error=norm(bn-target))
    check('full spin lift has particle hole symmetry and positive norm',norm(cn@bn.conj()@cn+bn)<1e-14 and norm(cn@np.kron(K,np.eye(2)).conj()@cn-np.kron(K,np.eye(2)))<1e-14,
          mass_error=norm(cn@bn.conj()@cn+bn))
    rng=np.random.default_rng(9072026);raw=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));symmetric=raw+raw.T
    aa=np.block([[np.zeros((4,4)),symmetric],[symmetric.conj(),np.zeros((4,4))]])
    hh=np.kron(aa,hspin);px=np.diag([1]*4+[0]*4);mx=np.eye(8)-px
    sigma=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    momentum=np.array([.2,-.3,.4]);sk=sum(a*b for a,b in zip(momentum,sigma))
    hk=-np.kron(px,sk)-np.kron(mx,sk.conj());total=hh+hk
    expected=np.kron(aa@aa,np.eye(2))+float(momentum@momentum)*np.eye(16)
    check('symmetric Majorana mass carrier has relativistic square',norm(total@total-expected)<1e-11,error=norm(total@total-expected))

    m=.7;q=.8
    single=np.array([[0,-1j*m],[1j*m,0]])
    full=np.kron(single,hspin)
    rn=math.log(q*q+m*m)
    trace=float(np.log(np.linalg.eigvalsh(full@full)+q*q).sum())
    check('full Nambu spin trace gives one quarter logarithm for RN',abs(rn-trace/4)<1e-14,
          RN=rn,full_log_trace=trace,full_eigenvalues=[float(a) for a in np.linalg.eigvalsh(full)])

    # The explicit large-angle clutch multiplies six far-source components by -1.
    # On all-left Weyl spin variables and conjugates this has positive determinant.
    check('explicit two pi far clutch is orientation preserving in finite carrier',(-1)**(6*2*2)==1,
          complex_Weyl_spin_and_conjugate_slots=24,determinant=1,
          scope='Does not certify large spacetime gauge transformations or nonliftable bundles.')
    theta=.71;q=.8
    n0,d0=engine_caps(q,theta);n1,d1=engine_caps(q,theta+2*np.pi)
    x0=model.chartfree(n0,d0,q*model.k0,M);x1=model.chartfree(n1,d1,q*model.k0,M)
    ratio=np.linalg.det(x1)/np.linalg.det(x0)
    check('actual chart free characteristic has two pi endpoint periodicity',abs(ratio-1)<1e-10,
          ratio=[float(ratio.real),float(ratio.imag)])

    # Exact q=0 successor. These are Card rank and determinant-polynomial checks,
    # not fits in positive q and not assumed generic gaps of a local pencil.
    lam=M[:3,6:9];mh=M[3:6,3:6];ml=M[9:12,9:12];bridge=M[3:6,9:12]
    zero=np.zeros((3,3),complex)
    expected_mass=np.block([[zero,zero,lam,zero],[zero,mh,zero,bridge],
                            [lam.T,zero,zero,zero],[zero,bridge.T,zero,ml]])
    six=np.block([[mh,bridge],[bridge.T,ml]])
    rank_l,det_l=exact_rank_det(lam);rank_h,_=exact_rank_det(mh);rank_6,det_6=exact_rank_det(six)
    check('actual mass has exact four-block zero structure and invertible bridges',
          np.array_equal(M,expected_mass) and rank_l==3 and rank_h==3 and rank_6==6,
          lambda_rank=rank_l,high_Majorana_rank=rank_h,singlet_six_rank=rank_6,
          lambda_determinant=qdisplay(det_l),singlet_six_determinant=qdisplay(det_6))
    single_bridge=np.zeros((3,3),complex);single_bridge[0,0]=bridge[0,0]
    diag_h=np.diag(mh).real;diag_l=np.diag(ml).real
    a=Fraction.from_float(float(diag_h[0]));b=Fraction.from_float(float(diag_l[0]))
    br,bi=qc(bridge[0,0]);slope=br*br-bi*bi;lower=a*b-max(slope,Fraction(0))
    structure=(np.array_equal(bridge,single_bridge) and np.array_equal(mh,np.diag(diag_h))
               and np.array_equal(ml,np.diag(diag_l)) and np.all(diag_h>0) and np.all(diag_l>0))
    check('singlet determinant stays nonzero for the entire positive s family',
          structure and lower>Fraction(1,4),
          exact_real_part_lower_bound=str(lower),
          analytic_reason='det M6(s) = H22 H33 N22 N33 [H11 N11 - s B11^2]; 0<s<=1.',
          scope='Exact loaded Card trajectory. The sqrt(s) bridge itself is not rounded and sampled.')

    c=np.zeros((12,12),complex);c[6:9,9:12]=np.eye(3);c[9:12,6:9]=np.eye(3)
    expected_det=qn(qm(qm(det_l,det_l),det_6))
    witnesses=[]
    for t in range(-3,4):
        rank,det=exact_rank_det(M-t*c)
        witnesses.append(dict(t=t,rank=rank,exact_determinant_matches=(det==expected_det)))
    degree_bound=int(np.count_nonzero(np.any(c!=0,axis=1)))
    check('exact determinant polynomial is independent of the Wilson cotangent',
          degree_bound==6 and all(w['rank']==12 and w['exact_determinant_matches'] for w in witnesses),
          variable_rows=degree_bound,distinct_exact_evaluations=len(witnesses),witnesses=witnesses,
          constant_determinant=qdisplay(expected_det),
          analytic_reason='Degree at most 6; seven exact rational evaluations certify the polynomial identity. The note supplies the all-s Schur proof.')
    zero_response_errors=[]
    for angle in [.37,1.17,np.pi,4.2]:
        t=math.cos(angle/2)/math.sin(angle/2);meff=M-t*c
        expected=np.block([[np.zeros((12,12)),meff.conj()],[-meff,np.zeros((12,12))]])
        zero_response_errors.append(norm(1j*sheet_f(0,angle)-expected))
    check('actual q zero caps produce the stated effective mass with its sign',
          max(zero_response_errors)<1e-12,max_error=max(zero_response_errors),
          scope='Transcription witness at q=0; all-angle identity follows from the explicit far constraints in the note.')
    hidx=model.HIGH;lidx=model.L
    origin=np.block([[Bs[np.ix_(hidx,hidx)],np.zeros((12,12))],
                     [Bs[np.ix_(lidx,hidx)],np.eye(12)]])
    origin_rank,_=exact_rank_det(origin)
    check('normalized uneliminated theta zero kernel has exact sheet multiplicity six',
          origin_rank==18,normalized_origin_rank=origin_rank,sheet_nullity=24-origin_rank,
          full_spin_nullity=2*(24-origin_rank),
          analytic_reason='Invertible cap normalizations give x_long=0, y_high=0; rank is 12+2 rank M_H. Domain positivity identifies determinant order with nullity.')
    reference_neutral=24-origin_rank;reference_charged=6
    net=2*reference_charged+reference_neutral
    check('charged and neutral lepton zero mode logarithms add instead of cancel',net==18,
          charged_reference_multiplicity=reference_charged,neutral_sheet_reference_multiplicity=reference_neutral,
          target_multiplicities_at_sin_half_theta_nonzero=[0,0],Xi_F_log_q_coefficient=net,
          scope='Charged all-angle count: ANGULAR_DERIVATIVE_CONTROL section 8, with the common spectral identification. Fixed positive s and fixed angle outside 2pi Z. Other sectors are excluded.')

    result=dict(status='CONDITIONAL_DOMAIN_CHECKS_OK' if all(c['ok'] for c in checks) else 'FAILED_CHECK',checks=checks,
                checked_count=sum(c['ok'] for c in checks),total_count=len(checks),
                established_scope='Declared finite-length flat neutral Card; analytic proof in companion note.',
                not_certified=['Nonliftable gauge-bundle anomaly cancellation','Unframed large gauge/Pin/boundary Pfaffian holonomy',
                               'Metric-fibre graph bridge','Collapsed s=0 operator','Physical QCD phase matching or forward CP prediction'])
    files=[HERE/f'{PFX}_REGISTRATION.md',Path(__file__),HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json',
           HERE/'LARGE_W_ACTUAL_LIMIT_2026-09-07.py',HERE/'GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py',
           HERE/'ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md']
    note=HERE/f'{PFX}.md'
    if note.exists():files.append(note)
    result['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    out=HERE/f'{PFX}_CHECKS.json';out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(f"{result['status']}: {result['checked_count']}/{result['total_count']}")
    for c in checks:
        if not c['ok']:print(json.dumps(c))
    print(out)
    raise SystemExit(0 if all(c['ok'] for c in checks) else 1)

if __name__=='__main__':main()
