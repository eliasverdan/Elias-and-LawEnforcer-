"""Preregistered leading heavy-vector and conditional seesaw thresholds."""
from benchmark_model_IV import *
from dynamics_model_III import HB, HS, dagger, inner
tr=json.loads((O/'benchmark_IV_tree.json').read_text(encoding='utf-8'))
F=np.load(O/'benchmark_IV_flavour.npz');w=I['w'];f=tr['f_GeV']
# Index sums derive the two-doublet one-loop coefficients independently.
# Per generation: Y Weyl sum=10/3, SU2 Weyl Dynkin sum=2, SU3 sum=2.
beta=np.array([2/3*3*(10/3)+1/3*2*(1/2),-11/3*2+2/3*3*2+1/3*2*(1/2),-11/3*3+2/3*3*2])
assert np.allclose(beta,[7,-3,-7])
g0=np.array([I['gY'],I['g2'],I['g3']]); inv=1/g0**2-beta*np.log(w/I['mu0'])/(8*np.pi**2)
assert np.min(inv)>0
gY,gL,g4=1/np.sqrt(inv);invR=1/gY**2-2/(3*g4**2);assert invR>0
gR=1/np.sqrt(invR);D=3*g4**2+2*gR**2
print('GAUGE_COUPLINGS_AT_w g4 gL gR gY',g4,gL,gR,gY)
def generators(n):
 out=[]
 for i in range(n):
  for j in range(i+1,n):
   a=np.zeros((n,n),complex);a[i,j]=a[j,i]=.5;out.append(a)
   a=np.zeros((n,n),complex);a[i,j]=-.5j;a[j,i]=.5j;out.append(a)
 for k in range(1,n):
  a=np.zeros((n,n),complex)
  for i in range(k):a[i,i]=1
  a[k,k]=-k;out.append(a/np.sqrt(2*k*(k+1)))
 return out
T4=generators(4);T2=generators(2)
for T in [T4,T2]:assert np.max(abs(np.array([[np.trace(a@b) for b in T] for a in T])-.5*np.eye(len(T))))<1e-14
z4=np.zeros((4,4));z2=np.zeros((2,2))
gens=[(g4*t,z2,z2) for t in T4]+[(z4,gL*t,z2) for t in T2]+[(z4,z2,gR*t) for t in T2]
def gauge_matrix(phi,H):
 ds=[]
 for c,l,r in gens:
  e=np.kron(c,np.eye(2))+np.kron(np.eye(4),r)
  ds.append(np.concatenate([(l@phi-phi@r).ravel(),(e@H+H@e.T).ravel()]))
 V=np.array(ds)
 return 2*(V.conj()@V.T).real
H0=np.zeros((8,8),complex);H0[6,6]=1
MH=gauge_matrix(np.zeros((2,2)),H0)
vals,vecs=np.linalg.eigh(MH)
expected=np.sort([0.]*12+[g4*g4]*6+[gR*gR]*2+[D])
mass_res=np.max(abs(vals-expected));assert mass_res<1e-13
orientations=[];mats=[]
for j in [0,1]:
 phi=np.zeros((2,2));phi[0,j]=1
 Mp=gauge_matrix(phi,np.zeros((8,8)))
 mixed=2*np.trace(MH@Mp)
 assert abs(mixed-4*gR**4)<1e-13
 shifts={}
 for name,mass,multiplicity,anticipated in [('X',g4*g4,6,0.),('WR',gR*gR,2,gR*gR/2),('ZR',D,1,gR**4/D)]:
  Q=vecs[:,abs(vals-mass)<1e-10];assert Q.shape[1]==multiplicity
  block=Q.T@Mp@Q;shift=np.linalg.eigvalsh(block)
  assert np.max(abs(shift-anticipated))<1e-13
  shifts[name]=shift
 small=1e-6
 observed=(np.linalg.eigvalsh(MH+small*Mp)[12:]-vals[12:])/small
 predicted=np.array([0. if abs(z-g4*g4)<1e-10 else gR*gR/2 if abs(z-gR*gR)<1e-10 else gR**4/D for z in vals[12:]])
 derivative_error=np.max(abs(observed-predicted));assert derivative_error<2e-5
 orientations.append({'phi_entry':[0,j],'trPR_at_unit_H':float(j==0),'mixed_trace_coefficient':mixed,'projected_heavy_shifts':shifts,'finite_difference_step':small,'finite_difference_error':derivative_error})
 mats.append(Mp)
# Exact SU2 Casimir operator check on the whole declared field space.
pauli=[s.Matrix([[0,1],[1,0]])/2,s.Matrix([[0,-s.I],[s.I,0]])/2,s.diag(1,-1)/2]
TR=[s.kronecker_product(s.eye(4),a) for a in pauli]
def act(a,h):return a*h+h*a.T
casimir=[]
for h in HB:
 lhs=s.zeros(8)
 for a in TR:lhs+=act(a,act(a,h))
 assert lhs==2*(h-HS(h));casimir.append(lhs)
# All entries are dyadic rationals: the following full bilinear check is exact in binary64.
variations=np.array([[np.array(act(a,h),complex).ravel() for a in TR] for h in HB]).reshape(72,-1)
deltas=np.array([np.array(h-HS(h),complex).ravel() for h in HB])
casimir_gram=(variations.conj()@variations.T).real
Delta_gram=(deltas.conj()@deltas.T).real
assert np.array_equal(casimir_gram,2*Delta_gram)
print('Q1a CASIMIR_BASIS_IDENTITIES',len(HB),'BILINEAR_RESIDUAL',np.max(abs(casimir_gram-2*Delta_gram)))
# Independent symbolic one-generation heavy-neutrino expansion.
p,M,y,mu=s.symbols('p M y mu',positive=True)
z=((M+s.sqrt(M*M+4*y*y*p))/2)**2
Vn=-z*z*(s.log(z/mu**2)-s.Rational(3,2))/(32*s.pi**2)
nu_coefficient=s.simplify(s.diff(Vn,p).subs(p,0))
nu_expected=-M*M*y*y*(s.log(M*M/mu**2)-1)/(8*s.pi**2)
assert s.simplify(nu_coefficient-nu_expected)==0
# High-precision derivative of the full 21x21 vector spectrum (heavy eigenvalues).
mp.mp.dps=80
AH=tomp(MH);AP=tomp(mats[0]);qstep=mp.mpf('1e-18')
def cv(A):
 eigs=mp.eighe(A,eigvals_only=True)
 return 3/(64*mp.pi**2)*sum(z*z*(mp.log(z)-mp.mpf(5)/6) for z in list(eigs)[12:])
fd=(cv(AH+qstep*AP)-cv(AH))/qstep
trace_formula=mp.mpf('0')
# Projector formula on the same matrix, avoids blaming rounded gauge inputs for residuals.
for z0,q0 in zip(vals[12:],vecs[:,12:].T):
 ai=float(q0@mats[0]@q0)
 trace_formula+=3/(32*mp.pi**2)*mp.mpf(str(z0))*mp.mpf(str(ai))*(mp.log(mp.mpf(str(z0)))-mp.mpf(1)/3)
cg=3*gR**4/(32*np.pi**2)*(np.log(gR*gR)+np.log(D)-2/3)
fd_res=abs(float(fd)-cg)
assert fd_res<1e-14
thresholds={str(scale):float(3*gR**4*w*w/(32*np.pi**2)*(np.log(gR*gR/(scale*scale))+np.log(D/(scale*scale))-2/3)) for scale in [.5,1.,2.]}
slope=-3*gR**4*w*w/(8*np.pi**2)
YD=(F['MD']/f)@F['Takagi'];weights=np.diag(YD.conj().T@YD).real;MN=F['MN']
nu_terms=-MN*MN*weights*(np.log(MN*MN/(w*w))-1)/(8*np.pi**2)
nu_own=MN*MN*weights/(8*np.pi**2)
ref=I['mh']**2/2
ratio=abs(thresholds['1.0'])/ref;ratio_slope=abs(slope)/ref
out={'one_loop_beta_Y_2_3':beta,'g4':g4,'gL':gL,'gR':gR,'gY':gY,
 'heavy_vector_masses_GeV':{'X_six':g4*w,'WR_two':gR*w,'ZR_one':np.sqrt(D)*w},
 'gauge_mass_matrix_residual':mass_res,'orientations':orientations,
 'general_mixed_trace_operator':'4 gR^4 tr(P) ||Delta||^2',
 'Casimir_basis_count':len(HB),'Casimir_full_Gram_residual':0,
 'gauge_CW_coefficient_over_w2':cg,'high_precision_CW_derivative_over_w2':str(fd),
 'CW_derivative_residual':fd_res,'gauge_delta_mass2_by_mu_over_w_GeV2':thresholds,
 'd_gauge_delta_mass2_d_log_mu_GeV2':slope,'EW_reference_mh2_over2_GeV2':ref,
 'gauge_threshold_over_EW':ratio,'gauge_scale_slope_over_EW':ratio_slope,
 'inverse_gauge_sensitivity':1/ratio,'restricted_potential_closed_under_gauge_loops':False,
 'no_large_cancellation_screen_pass':bool(max(ratio,ratio_slope)<=10),
 'neutrino_one_generation_exact_coefficient':nu_coefficient,
 'conditional_neutrino_YDdagYD_diagonal':weights,
 'conditional_neutrino_delta_mass2_terms_at_mu_w_GeV2':nu_terms,
 'conditional_neutrino_delta_mass2_total_at_mu_w_GeV2':nu_terms.sum(),
 'conditional_neutrino_individual_matching_scale_terms_GeV2':nu_own,
 'conditional_neutrino_total_over_EW_at_mu_w':float(abs(nu_terms.sum())/ref)}
dump('benchmark_IV_loops.json',out)
np.savez(O/'benchmark_IV_gauge_matrices.npz',T4=np.array(T4),T2=np.array(T2),MH_over_w2=MH,Mphi_orientation0=mats[0],Mphi_orientation1=mats[1],eigenvalues=vals,eigenvectors=vecs,Casimir_Gram=casimir_gram,Delta_Gram=Delta_gram,YD_heavy=YD)
print(json.dumps(out,default=encode,indent=2))
print('Q1 GAUGE_AND_LOOP_IDENTITIES PASS')
print('Q2 RESTRICTED_POTENTIAL_CLOSURE FAIL')
print('Q2 NO_LARGE_CANCELLATION_SCREEN','PASS' if out['no_large_cancellation_screen_pass'] else 'FAIL')
print('LOOP_SCRIPT_COMPLETED')
