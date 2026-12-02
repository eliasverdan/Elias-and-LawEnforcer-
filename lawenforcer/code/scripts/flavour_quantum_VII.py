"""Finite SM h/Z seesaw contribution and a basis-independent charged-sector obstruction."""
from flavour_model_VII import *
from benchmark_model_IV import mpstrings,tonp
mp.mp.dps=90
hp=json.loads((O/'neutrinos_VI_high_precision.json').read_text(encoding='utf-8'))
def num(z):
 if 'j' not in z:return mp.mpf(z)
 a,sign,b=z.strip('()').split();return mp.mpc(mp.mpf(a),(1 if sign=='+' else -1)*mp.mpf(b[:-1]))
def mat(key):return mp.matrix([[num(z) for z in row] for row in hp[key]])
D=mat('MD');R=mat('MR');target=mat('mnu');M=mp.mpf(3000);vew=mp.mpf('246.22');mh=mp.mpf('125.20');mz=mp.mpf('91.1876')
ch=mh**2*mp.log(M**2/mh**2)/(1-mh**2/M**2)/(16*mp.pi**2*vew**2)
cz=3*mz**2*mp.log(M**2/mz**2)/(1-mz**2/M**2)/(16*mp.pi**2*vew**2);c=ch+cz
T=mp.matrix([[0,1/mp.sqrt(2),mp.j/mp.sqrt(2)],[1,0,0],[0,1/mp.sqrt(2),-mp.j/mp.sqrt(2)]])
assert mp.norm(T.T*R*T-M*mp.eye(3))<mp.mpf('1e-80')
Y=D*T;deltah=Y*mp.diag([ch/M]*3)*Y.T;deltaz=Y*mp.diag([cz/M]*3)*Y.T;delta=deltah+deltaz
tree=-D*R**-1*D.T;prop=mp.norm(delta+c*tree)/mp.norm(tree);assert prop<mp.mpf('1e-60');assert 0<c<mp.mpf('.1')
D0=mp.zeros(3);D0[2,2]=108;zero=(D0*T)*mp.diag([c/M]*3)*(D0*T).T
Dsym=s.diag(0,0,108);Rsym=s.Matrix([[0,0,3000],[0,3000,0],[3000,0,0]]);assert Dsym*Rsym.inv()*Dsym.T==s.zeros(3)
assert mp.norm(zero)<mp.mpf('1e-80')
# The common-loop-kernel statement is exact within the leading-seesaw expression.
# It is not an evaluation of PS gauge/scalar contributions or the full pole mass.
loop=dict(heavy_mass_GeV=3000.,coefficient_h=str(ch),coefficient_Z=str(cz),coefficient_total=str(c),fractional_shift=float(-c),proportionality_relative_residual=str(prop),symmetry_limit_loop_norm_GeV=str(mp.norm(zero)),tree_norm_eV=float(mp.norm(tree)*1e9),loop_norm_eV=float(mp.norm(delta)*1e9),one_loop_mass_multiplier=float(1-c),F3_pass=True,scope='Finite h/Z contribution in the SM-plus-singlet subsystem; leading seesaw mixing, finite boson/heavy mass ratios, not full PS quantum stability.')
dump('flavour_VII_neutrino_loop.json',loop)
dump('flavour_VII_neutrino_loop_high_precision.json',dict(tree=mpstrings(tree),h=mpstrings(deltah),Z=mpstrings(deltaz),delta=mpstrings(delta),corrected=mpstrings(tree+delta),MR_Takagi=mpstrings(T)))
np.savez(O/'flavour_VII_neutrino_loop_matrices.npz',tree=tonp(tree),delta_h=tonp(deltah),delta_Z=tonp(deltaz),delta=tonp(delta),corrected=tonp(tree+delta))
print('NEUTRINO_FINITE_LOOP',json.dumps(loop,indent=2))
# Family symmetry: left-charge commutant is basis invariant, and independent of
# all right-handed mass-basis rotations because M M^dagger is unchanged.
basis=[]
for i in range(3):
 B=np.zeros((3,3),complex);B[i,i]=1;basis.append(B)
for i in range(3):
 for k in range(i+1,3):
  B=np.zeros((3,3),complex);B[i,k]=B[k,i]=1/np.sqrt(2);basis.append(B)
  B=np.zeros((3,3),complex);B[i,k]=1j/np.sqrt(2);B[k,i]=-1j/np.sqrt(2);basis.append(B)
Hu=Mu@Mu.conj().T;Hd=Md@Md.conj().T
def pack(A):return np.r_[A.real.ravel(),A.imag.ravel()]
C=np.array([np.concatenate([pack((Q@H-H@Q)/np.linalg.norm(H,2)) for H in [Hu,Hd]]) for Q in basis]).T
sv=np.linalg.svd(C,compute_uv=False);rank=int(np.sum(sv>1e-10));assert rank==8
ql=np.eye(3);qr=np.diag([-1.,0.,1.]);records={};spurions={}
for name,A in [('Mu',Mu),('Md',Md),('Me',De),('MD',MDphys)]:
 B=ql@A-A@qr;spurions[name]=B;records[name]=dict(norm_GeV=float(np.linalg.norm(B,2)),norm_over_fEW=float(np.linalg.norm(B,2)/fEW),column_norms_GeV=np.linalg.norm(B,axis=0))
maj=qr.T@MR+MR@qr;assert np.linalg.norm(maj)==0
# Removing the neutrino small columns does not remove the charged-sector spurions.
Dzero=np.diag([0.,0.,108.]);assert np.linalg.norm(ql@Dzero-Dzero@qr)==0
np.savez(O/'flavour_VII_spurion_matrices.npz',left_charge_basis=np.array(basis),commutant_constraints=C,QL=ql,QR=qr,Majorana_breaking=maj,**spurions)
out=dict(left_commutant_rank=rank,real_variables=9,singular_values=sv,rank_tolerance=1e-10,spurions=records,Majorana_invariance_residual=float(np.linalg.norm(maj)),neutrino_symmetry_limit_residual=float(np.linalg.norm(ql@Dzero-Dzero@qr)),F4_algebra_pass=True,exact_family_symmetry_repaired_by_lepton_rotations=False,scope='Neutral bidoublet and Majorana VEV, fixed coefficient matrices, Hermitian continuous family charges commuting with PS; approximate spurion norms are not radiative masses.')
dump('flavour_VII_spurions.json',out);print('FULL_MODEL_SPURIONS',json.dumps(out,default=encode,indent=2));print('F3_RESTRICTED_FINITE_NEUTRINO_LOOP_PASS');print('F4_EXACT_SYMMETRY_OBSTRUCTION_PASS');print('FLAVOUR_QUANTUM_VII_COMPLETED')
