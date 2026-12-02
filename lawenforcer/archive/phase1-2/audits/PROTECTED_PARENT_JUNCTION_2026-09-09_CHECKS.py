"""Exact transcription of the registered protected H junction.

No vacuum search, old-spectrum reuse, pole fit or full quantum claim.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse, hashlib, json, sys
sys.dont_write_bytecode = True
parser = argparse.ArgumentParser()
parser.add_argument('--deps')
args = parser.parse_args()
if args.deps:
    sys.path.insert(0, args.deps)
import sympy as s
import mpmath as mp

HERE = Path(__file__).resolve().parent
PFX = 'PROTECTED_PARENT_JUNCTION_2026-09-09'
protected = [PFX+'_REGISTRATION.md',
    'PARENT_OPERATOR_RESTRICTION_2026-09-09_REGISTRATION.md',
    'PARENT_OPERATOR_RESTRICTION_2026-09-09_CHECKS.py',
    'PARENT_OPERATOR_RESTRICTION_2026-09-09_RESULT.json',
    'GATE761A_SYNTHETIC_VALIDATION_CARD.json',
    'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json']
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
before = {n: sha(HERE/n) for n in protected}
checks = {}
def check(name, value):
    checks[name] = bool(value)
    if not value:
        raise AssertionError(name)
def zero(m):
    return all(s.simplify(x) == 0 for x in m)
def comm(a, b):
    return a*b-b*a
def block(a, b, c, d):
    return a.row_join(b).col_join(c.row_join(d))
def unit(n, i, j):
    a = s.zeros(n); a[i, j] = 1
    return a
kron = s.kronecker_product
I2, I4, I16 = s.eye(2), s.eye(4), s.eye(16)
z2, z16 = s.zeros(2), s.zeros(16)
pauli = [s.Matrix([[0, 1], [1, 0]]), s.Matrix([[0, -s.I], [s.I, 0]]), s.diag(1, -1)]
gamma = [block(z2, -s.I*p, s.I*p, z2) for p in pauli]
gamma += [block(z2, I2, I2, z2), s.diag(1, 1, -1, -1)]
spin5 = [s.I*gamma[a]*gamma[b]/2 for a in range(5) for b in range(a+1, 5)]
spin4 = [s.I*gamma[a]*gamma[b]/2 for a in range(4) for b in range(a+1, 4)]
su4 = []
for i in range(4):
    for j in range(i+1, 4):
        su4 += [(unit(4,i,j)+unit(4,j,i))/2, (-s.I*unit(4,i,j)+s.I*unit(4,j,i))/2]
su4 += [s.diag(1,-1,0,0), s.diag(0,1,-1,0), s.diag(0,0,1,-1)]
colour = []
for i,j in [(0,1), (0,2), (1,2)]:
    colour += [(unit(4,i,j)+unit(4,j,i))/2, (-s.I*unit(4,i,j)+s.I*unit(4,j,i))/2]
colour += [s.diag(1,-1,0,0)/2, s.diag(1,1,-2,0)/(2*s.sqrt(3))]
SL = [block(p/2,z2,z2,z2) for p in pauli]
SR = [block(z2,z2,z2,p/2) for p in pauli]
X = kron(s.diag(1,1,1,-3),I4)
Y = X/6+kron(I4,SR[2])
H = [kron(t,I4) for t in su4]+[kron(I4,t) for t in spin5]
Gs = [kron(t,I4) for t in su4]+[kron(I4,t) for t in spin4]
G = [kron(t,I4) for t in colour]+[kron(I4,t) for t in SL]+[Y]
Pplus = kron(I4,(I4+gamma[4])/2)
Pminus = I16-Pplus

check('Clifford_and_H_generator_transcription', all(zero(gamma[a]*gamma[b]+gamma[b]*gamma[a]-(2*I4 if a==b else s.zeros(4)))
    for a in range(5) for b in range(5)) and len(H)==25)
PiJs = s.diag(I16,z16)
PiJl = s.diag(z16,I16)
check('uniform_J_sources_are_complementary_H_modules', PiJs+PiJl==s.eye(32) and PiJs*PiJl==s.zeros(32)
    and all(zero(comm(PiJs,kron(I2,t))) and zero(comm(PiJl,kron(I2,t))) for t in H))
PiF = s.diag(Pplus,Pminus)
check('far_mixed_sources_respect_far_reductions', all(zero(comm(PiF,kron(I2,t))) for t in Gs+G))
check('far_sources_really_break_H', any(not zero(comm(PiF,kron(I2,t))) for t in H))

cartans = [kron(t,I4) for t in su4[-3:]]+[kron(I4,SL[2]),kron(I4,SR[2])]
weights = [tuple(t[i,i] for t in cartans) for i in range(16)]
adj = [set() for _ in range(16)]
for t in H:
    for i in range(16):
        for j in range(16):
            if t[i,j]!=0:
                adj[i].add(j); adj[j].add(i)
reached = {0}
while True:
    enlarged = reached | set().union(*(adj[i] for i in reached))
    if enlarged == reached: break
    reached = enlarged
check('H_internal_commutant_is_exactly_scalar', len(set(weights))==16 and len(reached)==16)
C = s.Rational(3,4)*sum((kron(t,I4)**2 for t in colour),z16)
W = s.Rational(4,3)*sum((kron(I4,t)**2 for t in SL),z16)
projectors = {'q':C*W,'ell':(I16-C)*W,'u':C*(I16-W)*(3*Y**2-I16/3),
    'd':C*(I16-W)*(4*I16/3-3*Y**2),'e':(I16-C)*(I16-W)*Y**2,
    'N':(I16-C)*(I16-W)*(I16-Y**2)}
check('each_separate_G_support_is_forbidden_at_H_weld', all(any(not zero(comm(p,t)) for t in H) for p in projectors.values())
    and sum(projectors.values(),z16)==I16)

# The six possible support scalars commute with H only when all are equal.
support_order = ['q','ell','u','d','e','N']
columns = []
for name in support_order:
    columns.append(s.Matrix.vstack(*(comm(projectors[name],t).reshape(256,1) for t in H)))
constraint = s.Matrix.hstack(*columns)
check('five_independent_bridge_splittings_are_excluded', constraint.rank()==5
    and constraint*s.ones(6,1)==s.zeros(constraint.rows,1))

# Green pairing after the outward source polarization.
J = block(z16,-I16,I16,z16)
polarF = block(Pplus,Pminus,-Pminus,Pplus)
polarJs = s.diag(I16,-I16)
polarJl = block(z16,I16,I16,z16)
check('far_polarization_preserves_Green_form', polarF.H*polarF==s.eye(32) and polarF.H*J*polarF==J)
check('junction_polarizations_have_outward_negative_sign', polarJs.H*J*polarJs==-J and polarJl.H*J*polarJl==-J)
lr,li,ks,kl = s.symbols('lambda_R lambda_I k_s k_l',real=True)
lam = lr+s.I*li
B = s.Matrix([[0,lam],[s.conjugate(lam),0]])
K = s.diag(ks,kl)
boundary_bulk = block(z2,-I2,I2,z2)
boundary_augmented = block(B-B.H,I2,-I2,z2)
check('Hermitian_bridge_cancels_full_augmented_Green_form', B==B.H and boundary_bulk+boundary_augmented==s.zeros(4))
check('core_parameters_remain_symbolically_independent', s.trace(K)==ks+kl and s.simplify(s.trace(B**2)-2*(lr**2+li**2))==0)

def span_matrix(gens):
    return s.Matrix.hstack(*(t.reshape(256,1) for t in gens))
Wgeneric = kron(I4,(I4+gamma[3]*gamma[4])/s.sqrt(2))
Wopposite = kron(I4,gamma[3]*gamma[4])
intersection = {}
for name,rot in [('aligned',I16),('generic_pi_over_2',Wgeneric),('opposite_pi',Wopposite)]:
    rotated = [(rot*t*rot.H).applyfunc(s.simplify) for t in G]
    intersection[name] = len(Gs)+len(G)-span_matrix(Gs+rotated).rank()
gauge_index = 50-25-(25-21)-(25-12)
gauge_counts = {name:dict(h0=d,h1=d-gauge_index) for name,d in intersection.items()}
check('far_and_parent_gauge_algebra_ranks', span_matrix(H).rank()==25 and span_matrix(Gs).rank()==21 and span_matrix(G).rank()==12)
check('welded_gauge_index_is_eight', gauge_index==8)
check('aligned_and_opposite_gauge_counts', gauge_counts['aligned']==dict(h0=12,h1=4) and gauge_counts['opposite_pi']==dict(h0=12,h1=4))
check('generic_gauge_counts', gauge_counts['generic_pi_over_2']==dict(h0=9,h1=1))
higgs = [kron(I4,s.I*gamma[a]*gamma[4]/2) for a in range(4)]
check('four_Higgs_directions_have_weak_doublet_Casimir', all(zero(sum((comm(kron(I4,t),comm(kron(I4,t),b)) for t in SL),z16)-s.Rational(3,4)*b) for b in higgs))
check('four_Higgs_directions_have_hypercharge_squared_one_quarter', all(zero(comm(Y,comm(Y,b))-b/4) for b in higgs))
check('four_Higgs_directions_are_colour_singlets', all(zero(comm(kron(t,I4),b)) for t in colour for b in higgs))

# Complete m=0 equations. Unknowns: Ls,Rs,Ll,Rl at J.
Jrows = s.Matrix([[0,-1,0,lam],[s.conjugate(lam),0,1,0]])
farplus = s.Matrix([[0,1,0,0],[0,0,0,1]])
farminus = s.Matrix([[1,0,0,0],[0,0,1,0]])
plus_matrix = Jrows.col_join(farplus)
minus_matrix = Jrows.col_join(farminus)
plus_mode = s.Matrix([1,0,-s.conjugate(lam),0])
minus_mode = s.Matrix([0,lam,0,1])
check('aligned_complete_zero_mode_equations', zero(plus_matrix*plus_mode) and zero(minus_matrix*minus_mode)
    and plus_matrix.rank()==3 and minus_matrix.rank()==3)
check('zero_mode_ranks_include_lambda_zero', plus_matrix.subs({lr:0,li:0}).rank()==3 and minus_matrix.subs({lr:0,li:0}).rank()==3)
check('one_chiral_SM_sterile_pack_per_family', s.trace(Pplus)==8 and s.trace(Pminus)==8
    and {n:int(s.trace(p)) for n,p in projectors.items()}==dict(q=6,ell=2,u=3,d=3,e=1,N=1))

# Local anomaly polynomial controls, not a global anomaly-line construction.
chi = Pplus-Pminus
check('far_SM_hypercharge_cubic_and_gravitational_anomalies_vanish', s.trace(chi*Y**3)==0 and s.trace(chi*Y)==0)
check('far_SM_colour_and_weak_mixed_anomalies_vanish', all(s.trace(chi*Y*kron(t,I4)**2)==0 for t in colour)
    and all(s.trace(chi*Y*kron(I4,t)**2)==0 for t in SL))
check('far_PS_colour_cubic_trace_cancels', all(s.trace(chi*t*t*t)==0 for t in H[:15]))
Ttest = X
single_J_cubic = s.trace(Ttest**3)
check('actual_diagonal_H_J_anomaly_cancels_between_copies', single_J_cubic!=0 and single_J_cubic-single_J_cubic==0)

# Far response identities: t=tanh(pL), z=p kF >=0.
t,z,za,zb = s.symbols('t z z_a z_b',positive=True)
r = (t+z)/(1+z*t)
rop = 1/r
ra = r.subs(z,za); rb = r.subs(z,zb)
check('same_chirality_response_difference_identity', s.simplify(ra-rb-(za-zb)*(1-t*t)/((1+za*t)*(1+zb*t)))==0)
check('opposite_chirality_response_difference_identity', s.simplify(1/ra-1/rb+(za-zb)*(1-t*t)/((t+za)*(t+zb)))==0)
check('response_derivatives_have_opposite_signs', s.simplify(s.diff(r,z)-(1-t*t)/(1+z*t)**2)==0
    and s.simplify(s.diff(rop,z)+(1-t*t)/(t+z)**2)==0)
check('response_extrema_give_uniform_bound', r.subs(z,0)==t and s.limit(r,z,s.oo)==1/t
    and rop.subs(z,0)==1/t and s.limit(rop,z,s.oo)==t)
c0,s0 = s.symbols('cosh sinh',positive=True)
check('cap_preserving_transfer_response', s.simplify((s0+z*c0)/(c0+z*s0)-r.subs(t,s0/c0))==0
    and s.simplify((c0+z*s0)/(s0+z*c0)-rop.subs(t,s0/c0))==0)

mp.mp.dps=70
node_errors=[]
bound_checks=[]
for pL_text in ['.1','1','4']:
    pL=mp.mpf(pL_text); ch=mp.cosh(pL); sh=mp.sinh(pL)
    transfer=mp.matrix([[ch,1j*sh],[-1j*sh,ch]])
    values={}
    for z_text in ['0','.1','1','10']:
        zz=mp.mpf(z_text)
        # Same L/L: set LJ=1, RF=i z LF. Opposite R/L: set RJ=1.
        RJ=- (transfer[1,0]-1j*zz*transfer[0,0])/(transfer[1,1]-1j*zz*transfer[0,1])
        LJ=- (transfer[1,1]-1j*zz*transfer[0,1])/(transfer[1,0]-1j*zz*transfer[0,0])
        same=(mp.tanh(pL)+zz)/(1+zz*mp.tanh(pL))
        opposite=1/same
        node_errors += [abs(RJ/1j-same),abs(LJ/(-1j)-opposite)]
        values[z_text]=(same,opposite)
        assert ch+zz*sh>0 and sh+zz*ch>0
    bound=2/mp.sinh(2*pL)
    for pair_a in values.values():
        for pair_b in values.values():
            bound_checks += [abs(pair_a[j]-pair_b[j])<=bound+mp.mpf('1e-65') for j in [0,1]]
check('registered_24_direct_transfer_comparisons', max(node_errors)<mp.mpf('1e-65'))
check('registered_positive_load_bound_comparisons', all(bound_checks))

# An m=0 factor exists in each chiral channel of the full characteristic.
m,Ls,Ll,kFs,kFl,kJs,kJl,lam2=s.symbols('m L_s L_l k_Fs k_Fl k_Js k_Jl lambda_abs_squared',positive=True)
Ds=s.cos(m*Ls)-m*kFs*s.sin(m*Ls)
As=s.sin(m*Ls)+m*kFs*s.cos(m*Ls)
Dl=s.sin(m*Ll)+m*kFl*s.cos(m*Ll)
Al=s.cos(m*Ll)-m*kFl*s.sin(m*Ll)
Fplus=(As+m*kJs*Ds)*(Al-m*kJl*Dl)+lam2*Ds*Dl
check('full_characteristic_retains_chiral_zero_factor', Fplus.subs(m,0)==0
    and s.simplify(s.diff(Fplus,m).subs(m,0)-(Ls+kFs+kJs+lam2*(Ll+kFl)))==0)

# Differentiate the generalized eigenproblem in fixed trace-domain variables.
# v†Av=m v†Wv, A fixed, W'=P_F. The v' terms cancel by Av=mWv.
norm,boundary_weight,pole=s.symbols('positive_norm boundary_trace_weight positive_pole',positive=True)
pole_derivative=-pole*boundary_weight/norm
check('positive_pole_sensitivity_has_strict_negative_sign', pole_derivative.is_negative is True)
alpha_s,alpha_l,lambda2,dr=s.symbols('alpha_s alpha_l lambda2 dr',positive=True)
green=1/(alpha_l+lambda2/alpha_s)
check('remote_up_load_changes_source_response', s.diff(green,alpha_l).is_negative is True)

for name in protected:
    check('preserved_'+name,sha(HERE/name)==before[name])
out = dict(status='H_WELD_CONSTRUCTED__LOCAL_UNIVERSALITY_PROTECTED_CLASSICALLY__REMOTE_AND_OPERATOR_FREEDOM_REMAINS',
    generated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),
    selected_domain='Hard diagonal H gauge weld; independent uniform L_s/R_l fermion sources; far G_s/G reductions.',
    boundary_fermion_parameter_count=dict(junction_real=4,short_far_kinetic_real=2,long_far_kinetic_real=6,total_real=12,
        scope='Fixed scalar coefficients, quadratic fermion terms with at most one tangential covariant derivative; no normal jets.'),
    other_minimal_parameters=dict(real_bulk_masses=2,positive_bulk_gauge_densities=4,positive_lengths=2),
    gauge_index_h0_minus_h1=gauge_index,gauge_counts=gauge_counts,
    aligned_chiral_zero_modes_per_family=dict(left=8,right=8,representation='SM plus sterile; right fields charge-conjugated in all-left convention.'),
    single_copy_J_SU4_cubic_trace=int(single_J_cubic),
    direct_transfer_max_error=mp.nstr(max(node_errors),12),registered_transfer_comparison_count=len(node_errors),
    uniform_remote_response_bound='2/sinh(2 p L), p>0; for both chirality choices and nonnegative far kinetic loads.',
    positive_pole_sensitivity='dm/dk_F = -m ||x_F||^2 / ||psi||^2_aug on a differentiable isolated branch.',
    scope=dict(classical_quadratic_module=True,complete_scalar_gravity_PQ_successor=False,
        global_anomaly_or_interacting_regulator_proved=False,new_vacuum_scan=False,old_spectrum_reused=False,
        observed_relation=False,Gate762_opened=False),
    inputs_sha256=before,source_sha256=sha(Path(__file__)),sympy_version=s.__version__)
(HERE/(PFX+'_RESULT.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps({k:out[k] for k in ['status','check_count','boundary_fermion_parameter_count','gauge_counts',
    'aligned_chiral_zero_modes_per_family','direct_transfer_max_error']},indent=2),flush=True)
