"""Frozen, exact test of a full-grading twisted extension; no parameter fitting."""
from correlated_model import *
from dynamics_model_III import CH, sun
import hashlib

checks, record = {}, {}
def checkpoint():
    save('twisted_extension.json', dict(record, checks=checks))
def check(name, ok):
    checks[name] = bool(ok)
    print(name, 'PASS' if ok else 'FAIL', flush=True)
    checkpoint()
    if not ok:
        raise AssertionError(name)
def show(name, value):
    record[name] = value
    print(name, '=', value, flush=True)
    checkpoint()

source = Path(__file__).read_bytes()
O.joinpath('twisted_extension_run1_source.py.txt').write_bytes(source)
protocol = Path('../RESULTS_2026-09-21_twisted_extension.md').read_bytes()
marker = b'(Results follow below; nothing above this line was edited after the run.)'
prefix = protocol[:protocol.index(marker)+len(marker)]
show('frozen_prefix_sha256', hashlib.sha256(prefix).hexdigest())
show('source_sha256', hashlib.sha256(source).hexdigest())

I32 = s.eye(32)
project = {(sign, spin): (I32+sign*spin*CH)/2
           for sign in (1,-1) for spin in (1,-1)}
def major(X):
    return DE(s.zeros(2), composite(X))
def terms_for(Xplus, Xminus):
    # A tuple means (copy of a, a, copy of b, b). The tensor product is real.
    terms = [(sign,e,-sign,e) for sign in (1,-1) for e in (EC,EL,ER)]
    for sign, X in ((-1,Xplus),(1,Xminus)):
        for j,q in enumerate((QB[0],-QB[2])):
            n=s.zeros(4)
            for i in range(4):
                n[3,i]=X[i,j]
            a,b=alg(r=q),alg(m=n)
            terms += [(sign,a,-sign,b),(-sign,dagger(b),sign,dagger(a))]
    return terms
def represented(terms, spin):
    return [(project[sa,spin]*a,project[sb,spin]*b) for sa,a,sb,b in terms]
def twisted_normalization(terms, spin):
    return clean(sum((project[sa,spin]*a*project[-sb,spin]*b
                      for sa,a,sb,b in terms),s.zeros(32)))

xp=s.Matrix([[1,s.I],[0,2],[1-s.I,0],[2,1+s.I]])
xm=s.Matrix([[0,1],[2*s.I,1],[3,-1],[1-s.I,s.I]])
terms=terms_for(xp,xm)
check('T1_twisted_normalization_both_spin_blocks',
      all(zero(twisted_normalization(terms,spin)-I32) for spin in (1,-1)))
outputs={spin:apply(represented(terms,spin),spin*D0) for spin in (1,-1)}
check('T1_independent_plus_Majorana_image',zero(outputs[1]-major(xp)))
check('T1_independent_minus_Majorana_image',zero(outputs[-1]+major(xm)))
check('T1_output_selfadjoint_real_and_odd',
      all(zero(M-dagger(M)) and zero(hat(M)-M) and zero(CH*M+M*CH)
          for M in outputs.values()))
show('T1_output_trace_squares', {spin:s.trace(M*M) for spin,M in outputs.items()})
show('T1_constructive_tensor_terms',len(terms))

eps=s.symbols('epsilon', real=True)
Y=EX(0,1)
moving=terms_for(X0+eps*Y,X0-eps*Y)
check('T1_moving_shape_image',all(
    zero(apply(represented(moving,spin),spin*D0)-spin*major(X0+spin*eps*Y))
    for spin in (1,-1)))
# a gamma d(b) = gamma rho(a) d(b). The following sums certify that
# the displayed local section does not induce a spacetime connection.
connections=[]
for spin in (1,-1):
    conn=clean(sum((project[-sa,spin]*a*project[sb,spin]*b.diff(eps)
                    for sa,a,sb,b in moving),s.zeros(32)))
    connections += [conn,hat(conn)]
check('T1_local_shape_section_has_zero_induced_connection',all(zero(c) for c in connections))

# Universal noncommutative polynomial computation. Each word has a 4x4
# Clifford coefficient; cyclic reduction is applied ONLY after the trace.
sx=s.Matrix([[0,1],[1,0]])
sy=s.Matrix([[0,-s.I],[s.I,0]])
sz=s.diag(1,-1)
gamma=[kron(sx,s.eye(2))]+[kron(sy,t) for t in (sx,sy,sz)]
g5=kron(sz,s.eye(2)); I4=s.eye(4)
check('T2_Euclidean_Clifford_conventions',all(
    zero(gamma[i]*gamma[j]+gamma[j]*gamma[i]-2*int(i==j)*I4)
    for i in range(4) for j in range(4)) and
    all(zero(g*g5+g5*g) and zero(g-dagger(g)) for g in gamma))
def padd(*polys):
    out={}
    for poly in polys:
        for w,c in poly.items(): out[w]=out.get(w,s.zeros(4))+c
    return {w:clean(c) for w,c in out.items() if not zero(c)}
def scale(t,poly): return {w:t*c for w,c in poly.items()}
def pmul(p,q):
    out={}
    for w,a in p.items():
        for v,b in q.items(): out[w+v]=out.get(w+v,s.zeros(4))+a*b
    return padd(out)
def cyclic(w): return min(w[i:]+w[:i] for i in range(len(w))) if w else ()
def trpoly(poly):
    out={}
    for w,c in poly.items():
        v=cyclic(w);out[v]=s.expand(out.get(v,0)+s.trace(c))
    return {w:c for w,c in out.items() if c!=0}
def scalartrace(poly): return {w:s.simplify(v/4) for w,v in trpoly(poly).items()}
def readable(poly): return {' '.join(w):v for w,v in poly.items()}

M={('S',):I4,('P',):g5}
omega=[{('S',):s.I*g} for g in gamma]
E0=padd(scale(-1,pmul(M,M)),*[scale(-1,pmul(w,w)) for w in omega])
Eexpected={('S','S'):3*I4,('P','P'):-I4,
           ('S','P'):-g5,('P','S'):-g5}
check('T2_Laplace_constant_endomorphism',not padd(E0,scale(-1,Eexpected)))
Ed={}
for mu,g in enumerate(gamma):
    # i gamma dM - d_mu omega_mu; S derivative cancels.
    dM={(f'S{mu}',):I4,(f'P{mu}',):g5}
    Ed=padd(Ed,pmul({():s.I*g},dM),{(f'S{mu}',):-s.I*g})
Ed_expected={(f'P{mu}',):s.I*g*g5 for mu,g in enumerate(gamma)}
check('T2_Laplace_derivative_endomorphism',not padd(Ed,scale(-1,Ed_expected)))
curv0={};curvd={}
for mu in range(4):
    for nu in range(4):
        curv0[mu,nu]=padd(pmul(omega[mu],omega[nu]),scale(-1,pmul(omega[nu],omega[mu])))
        curvd[mu,nu]=padd({(f'S{mu}',):s.I*gamma[nu]},
                          {(f'S{nu}',):-s.I*gamma[mu]})
a4=padd(scale(s.Rational(1,2),pmul(E0,E0)),
        *[scale(s.Rational(1,12),pmul(c,c)) for c in curv0.values()])
Ap={('S',):I4,('P',):I4};Bp={('S',):I4,('P',):-I4}
ABAB=pmul(pmul(pmul(Ap,Bp),Ap),Bp)
check('T2_universal_noncommuting_quartic_trace',trpoly(a4)==
      {w:2*v for w,v in scalartrace(ABAB).items()})
check('T2_universal_quadratic_trace',trpoly(E0)=={('S','S'):12,('P','P'):-4})
kin=padd(scale(s.Rational(1,2),pmul(Ed,Ed)),
         *[scale(s.Rational(1,12),pmul(c,c)) for c in curvd.values()])
expected_kin={**{(f'P{mu}',f'P{mu}'):2 for mu in range(4)},
              **{(f'S{mu}',f'S{mu}'):-2 for mu in range(4)}}
check('T2_universal_two_derivative_trace',trpoly(kin)==expected_kin)
mixed=padd(scale(s.Rational(1,2),padd(pmul(E0,Ed),pmul(Ed,E0))),
           *[scale(s.Rational(1,12),padd(pmul(curv0[k],curvd[k]),pmul(curvd[k],curv0[k])))
             for k in curv0])
check('T2_no_mixed_one_derivative_trace',not trpoly(mixed))
show('T2_trace_E',readable(trpoly(E0)))
show('T2_trace_a4_constant',readable(trpoly(a4)))
show('T2_trace_a4_two_derivative',readable(trpoly(kin)))
show('T2_normalized_potential','(c2/2) tr(A^2+B^2+4AB) + c4 tr(ABAB)')
show('T2_normalized_kinetic','c4 tr((dP)^2-(dS)^2) = -c4 tr(dA dB)')

def potential(A,B,c2=2,c4=1):
    return s.expand(c2*s.trace(A*A+B*B+4*A*B)/2+c4*s.trace(A*B*A*B))
testD=major(xp)
check('T2_untwisted_potential_recovered',
      potential(testD,-testD)==s.trace(testD**4)-2*s.trace(testD**2))

# Six physical shape directions and their independent relative partners.
shape=[phase*EX(i,1) for i in range(3) for phase in (1,s.I)]
tangents=[DE(s.zeros(2),dcomposite(X0,y)) for y in shape]
gram=s.Matrix([[s.expand(s.trace(v*w)) for w in tangents] for v in tangents])
check('T3_shape_trace_Gram_4I6',zero(gram-4*s.eye(6)))
kinetic_metric=s.diag(2*gram,-2*gram) # K = 1/2 G_ij dxi dxj, c4=1,r=1,R=1.
show('T3_shape_kinetic_metric_eigenvalues',kinetic_metric.eigenvals())
check('T3_shape_kinetic_inertia_6positive_6negative',
      kinetic_metric.eigenvals()=={s.Integer(8):6,s.Integer(-8):6})

ua=[alg(m=g) for g in sun(4)+[s.I*s.eye(4)]]
ua += [alg(l=g) for g in sun(2)]+[alg(r=g) for g in sun(2)]
Dvac=major(X0)
bad=[]
for sign in (1,-1):
    for index,a in enumerate(ua):
        for spin in (1,-1):
            represented_a=project[sign,spin]*a
            flipped_a=project[-sign,spin]*a
            generator=represented_a+hat(represented_a)
            flipped_generator=flipped_a+hat(flipped_a)
            delta=clean(flipped_generator*(spin*Dvac)-(spin*Dvac)*generator)
            for k,v in enumerate(tangents):
                if s.expand(s.trace(dagger(delta)*v))!=0:
                    bad.append((sign,index,spin,k))
check('T3_all_44_doubled_unitary_gauge_generators_orthogonal',len(ua)==22 and not bad)
show('T3_gauge_orthogonality_complex_pairings',2*len(ua)*2*len(tangents))
curvatures=[]
relative_curvatures=[]
for y in shape:
    aa=major(X0+eps*y)
    bb=-major(X0-eps*y)
    curvatures.append(s.diff(potential(aa,-aa),eps,2).subs(eps,0))
    relative_curvatures.append(s.diff(potential(aa,bb),eps,2).subs(eps,0))
check('T3_six_common_shape_negative_curvatures',curvatures==[-16]*6)
show('T3_common_shape_potential_Hessian_c2eq2_c4eq1',curvatures)
show('T3_relative_shape_potential_Hessian_c2eq2_c4eq1',relative_curvatures)

# Family trace check on a nontrivial complex symmetric three-family seed.
u,v,x,y=s.symbols('u v x y', real=True)
alpha=u+s.I*v;beta=x+s.I*y
R=s.Matrix([[1,s.I,0],[s.I,2,1],[0,1,3]])
ar=s.trace(dagger(R)*R);br=s.trace((dagger(R)*R)**2)
def neutral(z):
    return s.BlockMatrix([[s.zeros(3),z*R],[s.conjugate(z)*dagger(R),s.zeros(3)]]).as_explicit()
an=neutral(alpha);bn=-neutral(beta)
c2,c4=s.symbols('c2 c4', positive=True)
pred=c2*ar*(u*u+v*v+x*x+y*y-4*(u*x+v*y))
pred+=2*c4*br*((u*x+v*y)**2-(v*x-u*y)**2)
check('T4_three_family_neutral_trace_formula',s.expand(potential(an,bn,c2,c4)-pred)==0)
show('T4_family_invariants',{'a':ar,'b':br})
show('T4_neutral_potential','c2*a*(|alpha|^2+|beta|^2-4 Re(alpha beta*)) + 2*c4*b*Re((alpha beta*)^2)')

C,L,rho,sigma,t=s.symbols('C L rho sigma t', positive=True)
delta=s.symbols('delta', real=True)
vp=C*(rho*rho+sigma*sigma-4*rho*sigma*s.cos(delta))+2*L*rho**2*sigma**2*s.cos(2*delta)
check('T4_stationarity_forces_equal_nonzero_magnitudes',
      s.simplify(rho*s.diff(vp,rho)-sigma*s.diff(vp,sigma)-2*C*(rho*rho-sigma*sigma))==0)
phase=s.diff(vp,delta)
check('T4_phase_stationarity_factorization',s.trigsimp(
      phase-4*rho*sigma*s.sin(delta)*(C-2*L*rho*sigma*s.cos(delta)))==0)
c=s.symbols('cos_delta', real=True)
radial=C*(1-2*c)+2*L*t*(2*c*c-1)
eliminated=s.factor(radial.subs(t,C/(2*L*c)))
check('T4_no_nontrivial_relative_phase_stationary_branch',eliminated==C*(c-1)/c)
aligned=s.solve(radial.subs(c,1),t)
anti_aligned=s.solve(radial.subs(c,-1),t)
# Positive t symbols correctly remove the unphysical anti-aligned solution;
# print the unrestricted polynomial root separately as a diagnostic.
anti_unrestricted=-3*C/(2*L)
check('T4_aligned_positive_stationary_radius',aligned==[C/(2*L)])
check('T4_antialigned_has_no_positive_stationary_radius',anti_aligned==[] and
      s.simplify(radial.subs({c:-1,t:anti_unrestricted}))==0)
neutral_general=C*(u*u+v*v+x*x+y*y-4*(u*x+v*y))+2*L*((u*x+v*y)**2-(v*x-u*y)**2)
check('T4_single_zero_amplitude_not_stationary',
      [s.diff(neutral_general,w).subs({u:0,v:0}) for w in (u,v)]==[-4*C*x,-4*C*y])
show('T4_stationary_classification',{'origin':'unstable',
     'nonzero':'alpha=beta, |alpha|^2=C/(2L)',
     'antialigned_unphysical_radius_squared':anti_unrestricted,
     'relative_phase_elimination':eliminated})
ray=s.expand(neutral_general.subs({u:rho,v:0,x:0,y:rho}))
check('T4_relative_phase_ray_negative_quartic',ray==2*C*rho*rho-2*L*rho**4)
show('T4_relative_phase_ray',ray)

record['physical_status']={'P1_positive_physical_kinetic':'FAIL',
                          'P2_stable_SM_high_scale_selfadjoint_vacuum':'FAIL',
                          'P3_Higgs_matching_and_quantum_tests':'NOT REACHED'}
checkpoint()
show('verdict','This fixed twisted extension fails two necessary physical checks. '
     'Exact positive-cutoff boundedness and other twisted bosonic actions are not ruled out. '
     'No Lorentzian ghost theorem or complete classification of non-selfadjoint phases is claimed.')
print('ALL',len(checks),'EXACT MATHEMATICAL CHECKS PASS; PHYSICAL P1 FAIL; P2 FAIL; P3 NOT REACHED',flush=True)
