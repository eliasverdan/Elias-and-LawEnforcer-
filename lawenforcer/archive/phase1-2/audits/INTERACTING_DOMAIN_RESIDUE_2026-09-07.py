#!/usr/bin/env python3
"""Actual Robin boundary sigma model and compatible complex: successor checks."""
from __future__ import annotations
import hashlib,importlib.util,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
PFX='INTERACTING_DOMAIN_RESIDUE_2026-09-07'

def load(name,filename):
 sp=importlib.util.spec_from_file_location(name,HERE/filename)
 mo=importlib.util.module_from_spec(sp);sys.modules[name]=mo;sp.loader.exec_module(mo);return mo

old=load('interacting_residue_prior','VARYING_BACKGROUND_RESIDUE_2026-09-07.py')
gauge=old.gauge;card=old.card
arr=gauge.electroweak_arrays(card,2/3)
slots=list(range(7))+list(range(7,13))+[17]
R=np.eye(18)[:,slots]
j=R.T@gauge.electroweak_junction_embedding(0)
Z=R.T@arr['Z_j0']@R
Zi=np.linalg.inv(Z)
B=Zi-Zi@j@np.linalg.solve(j.T@Zi@j,j.T@Zi)
B=(B+B.T)/2
val,vec=np.linalg.eigh(B);keep=val>1e-8
C=np.diag(np.sqrt(val[keep]))@vec[:,keep].T

def ad14(a):
 """Lie algebra adjoint on the two Spin4+X boundary factors."""
 basis=gauge.so5_basis()[:6];out=np.zeros((14,14))
 for off in [0,7]:
  A=sum(a[off+i]*basis[i] for i in range(6))
  for k,X in enumerate(basis):
   for l,Y in enumerate(basis):out[off+l,off+k]=gauge.generator_inner(Y,A@X-X@A)
 return out

def invsqrt(a):
 v,u=np.linalg.eigh(a);return (u/np.sqrt(v))@u.T

def completed_complex(nl,theta):
 m=old.mesh(nl);a=old.v2.FastExactAction(m,theta)
 u,s,vh=np.linalg.svd(m.ltrans,full_matrices=False);rank=np.count_nonzero(s>1e-10)
 Q=u[:,:rank];T=vh[:rank].T/s[:rank]
 N=np.linalg.svd(m.ltrans,full_matrices=True)[2][rank:].T
 Pnn=N.T@m.penalty@N
 # Physical Schur form in Q bulk-field coordinates.
 penalty=T.T@m.penalty@T-T.T@m.penalty@N@np.linalg.solve(Pnn,N.T@m.penalty@T)
 mass=T.T@a.Mt[0]@T
 Um=old.gp.matrix_exp(theta/nl*m.adM).real
 deriv=m.covariant_derivative([Um]*nl)@Q
 boundary=np.zeros((18,m.n_nodes));boundary[:7,:7]=np.eye(7)
 boundary[7:,m.n_short_nodes:m.n_short_nodes+11]=np.eye(11)
 trace=R.T@boundary@Q
 pmetric=invsqrt(mass);sqrtm1=np.diag(np.sqrt(np.diag(m.m1)))
 d=np.vstack([sqrtm1@deriv,C@trace])@pmetric
 a0=d.T@d;a1=d@d.T
 physical=pmetric@(deriv.T@m.m1@deriv+penalty)@pmetric
 singular=np.linalg.svd(d,compute_uv=False)
 numerical_rank=int(np.count_nonzero(singular>1e-8))
 return dict(nl=nl,theta=theta,node_dimension=d.shape[1],oneform_dimension=d.shape[0],
  boundary_goldstones=C.shape[0],rank=numerical_rank,
  zero_node=d.shape[1]-numerical_rank,zero_oneform=d.shape[0]-numerical_rank,
  penalty_matching_error=float(np.linalg.norm(penalty-trace.T@B@trace)),
  transverse_operator_error=float(np.linalg.norm(a0-physical)/np.linalg.norm(physical)),
  paired_spectrum_error=float(np.max(np.abs(np.linalg.eigvalsh(a0)-np.linalg.eigvalsh(a1)))),
  heat_supertrace={str(t):float(np.exp(-t*np.linalg.eigvalsh(a0)).sum()-np.exp(-t*np.linalg.eigvalsh(a1)).sum()) for t in [.01,.2,1.]})

def rational_inverse(a):
 n=len(a);aug=np.column_stack([a,np.array([[F(int(i==k)) for k in range(n)] for i in range(n)],object)])
 for k in range(n):
  p=next(i for i in range(k,n) if aug[i,k]);aug[[k,p]]=aug[[p,k]]
  aug[k]=aug[k]/aug[k,k]
  for i in range(n):
   if i!=k:aug[i]=aug[i]-aug[i,k]*aug[k]
 return aug[:,n:]

def exact_card():
 # Exact scaling of the binary64-loaded action entries/densities. Arithmetic
 # below is rational; it does not certify rounded eigensolver outputs.
 normal=R.T@gauge.lift_junction_normal_form(card)@R
 nr=np.vectorize(F.from_float)(normal)
 rho=np.concatenate([arr['density_s'],arr['density_l']])[slots]
 scale=[F(1 if i<7 else -1)/F.from_float(float(rho[i])) for i in range(14)]
 zr=np.array([[nr[i,k]*scale[i]*scale[k] for k in range(14)] for i in range(14)],object)
 ji=np.vectorize(lambda x:F(int(x)))(j)
 zi=rational_inverse(zr)
 br=zi-zi@ji@rational_inverse(ji.T@zi@ji)@ji.T@zi
 margins=[nr[i,i]-sum(abs(nr[i,k]) for k in range(14) if k!=i) for i in range(14)]
 rownorm=max(sum(abs(x) for x in row) for row in nr)
 invariant=[];structure_errors=[]
 for k in range(4):
  af=ad14(j[:,k])/math.sqrt(2);ai=np.rint(af).astype(int)
  structure_errors.append(float(np.max(abs(af-ai))))
  ar=np.vectorize(lambda x:F(int(x)))(ai)
  invariant.append(bool(np.all(ar.T@br+br@ar==0)))
 return dict(action_gershgorin_lower=str(min(margins)),action_norm_upper=str(rownorm),
  lower_positive=bool(min(margins)>0),norm_below_one=bool(rownorm<1),density_min_at_least_one=bool(min(rho)>=1),
  exact_B_j_zero=bool(np.all(br@ji==0)),exact_H_invariance=invariant,
  Lie_structure_transcription_error=max(structure_errors),
  rational_model='Exact rational scaling of loaded binary64 Card entries and densities; family rho_short=rho_short_base/s.')

def colour_complex():
 normal=np.array(card['boundary_gauge']['normal']['junction']['octet_8_1_0']['matrix'])
 scale=np.diag([.25,-1.]);z=scale@normal@scale
 jj=np.ones((2,1));zi=np.linalg.inv(z)
 bb=zi-zi@jj@np.linalg.inv(jj.T@zi@jj)@jj.T@zi
 ev,uv=np.linalg.eigh(bb);cc=np.sqrt(ev[-1])*uv[:,-1:].T
 # One interval element per edge is enough to check the exact index algebra;
 # this finite example is not a continuum spectral approximation certificate.
 derivative=np.array([[-1.,1.,0.,0.],[0.,0.,-1.,1.]])
 trace=np.array([[1.,0.,0.,0.],[0.,0.,1.,0.]])
 d=np.vstack([derivative,cc@trace]);rank=np.linalg.matrix_rank(d)
 return dict(B_positive_eigenvalue=float(ev[-1]),B_common_kernel=float(np.linalg.norm(bb@jj)),
  per_colour_h0=int(4-rank),per_colour_h1=int(3-rank),total_index=8*int(4-3))

def negative_controls():
 bad=B.copy();bad[0,0]+=.1
 broken=float(np.linalg.norm(ad14(j[:,1]).T@bad+bad@ad14(j[:,1])))
 # The shear/Robin equivalence is a direct nontrivial action test.
 rng=np.random.default_rng(70907);eta=rng.normal(size=4);e=rng.normal(size=14)
 e=e-j@np.linalg.solve(j.T@j,j.T@e);a=j@eta-Z@e
 return dict(noninvariant_metric_defect=broken,
  missing_boundary_partner_rank=int(np.linalg.matrix_rank(B)),
  robin_shear_equivalence_defect=float(np.linalg.norm(e+B@a)),
  opposite_robin_sign_defect=float(np.linalg.norm(e-B@a)),
  old_ghost_boundary_deficit=10)

def far_obstruction(theta):
 u=old.gp.matrix_exp(theta*old.mesh(3).adM)
 jl=gauge.electroweak_junction_embedding(0)[7:,:]
 obstruction=(u@jl)[6:10,:]
 target=.5*math.sin(theta)**2*np.array([[1,0,0,0],[0,1,0,0],[0,0,1,-1],[0,0,-1,1]])
 return float(np.linalg.norm(obstruction.T@obstruction-target))

def main():
 exact=exact_card();comp=[completed_complex(n,t) for n in [3,6] for t in [0.,.71,math.pi/2]]
 colour=colour_complex();negative=negative_controls()
 invariance=[float(np.linalg.norm(ad14(j[:,i]).T@B+B@ad14(j[:,i]))) for i in range(4)]
 checks=[]
 def check(name,ok,evidence):checks.append(dict(name=name,pass_=bool(ok),evidence=evidence))
 check('exact loaded Card positive action form',exact['lower_positive'],exact['action_gershgorin_lower'])
 check('exact loaded Card norm less than one',exact['norm_below_one'],exact['action_norm_upper'])
 check('density contraction for every positive s at most one',exact['density_min_at_least_one'],True)
 check('exact Robin metric common-gauge kernel',exact['exact_B_j_zero'],True)
 check('exact H-invariant Robin metric',all(exact['exact_H_invariance']),exact['exact_H_invariance'])
 check('Lie algebra structure table transcription',exact['Lie_structure_transcription_error']<1e-12,exact['Lie_structure_transcription_error'])
 check('electroweak target dimension ten',int(keep.sum())==10,int(keep.sum()))
 check('positive factor C reproduces B',np.linalg.norm(C.T@C-B)<1e-10,float(np.linalg.norm(C.T@C-B)))
 check('Robin equivalent to actual shear',negative['robin_shear_equivalence_defect']<1e-10,negative['robin_shear_equivalence_defect'])
 check('opposite Robin sign fails',negative['opposite_robin_sign_defect']>1,negative['opposite_robin_sign_defect'])
 check('noninvariant target metric fails',negative['noninvariant_metric_defect']>.1,negative['noninvariant_metric_defect'])
 for c in comp:
  expected=4 if c['theta']==0 else 1
  check('completed complex '+str((c['nl'],c['theta'])),c['zero_node']==expected and c['zero_oneform']==expected and c['transverse_operator_error']<1e-11 and c['penalty_matching_error']<1e-9,c)
 check('colour index and light modes',colour['per_colour_h0']==1 and colour['per_colour_h1']==0 and colour['total_index']==8,colour)
 full_generic=[comp[1]['zero_node']+8*colour['per_colour_h0'],comp[1]['zero_oneform']+8*colour['per_colour_h1']]
 full_enhanced=[comp[0]['zero_node']+8*colour['per_colour_h0'],comp[0]['zero_oneform']+8*colour['per_colour_h1']]
 check('full generic and enhanced light counts',full_generic==[9,1] and full_enhanced==[12,4],dict(generic=full_generic,enhanced=full_enhanced,index=colour['total_index']))
 obs=[far_obstruction(t) for t in [.71,math.pi/2,2.1]]
 check('exact far obstruction formula transcription',max(obs)<1e-12,obs)
 ad=old.mesh(3).adM;jl=gauge.electroweak_junction_embedding(0)[7:,:]
 inert=[float(np.linalg.norm(ad@jl@np.array([0.,0.,1.,1.]))),float(np.linalg.norm(ad[:,9]))]
 check('photon and Wilson scalar are inert under theta insertion',max(inert)<1e-12,inert)
 out=dict(status='supplied interacting completion; fixed-s scalar/ghost relative residue theorem; full hybrid UV remainder OPEN',
  checks=checks,passed=sum(x['pass_'] for x in checks),total=len(checks),exact_card=exact,
  B_positive_eigenvalues=val[keep].tolist(),f_min_times_L_at_alpha_one=float(np.sqrt(val[keep][0])),
  boundary_goldstones=dict(electroweak=10,colour=8,total=18),H_invariance_float=invariance,
  negative_controls=negative,active_gap_at_sigma_one=(8+3/math.sqrt(2))**-2,
  continuum_proof_location=PFX+'.md',
  analytic_scope=dict(ordinary_A0_relative_residue='finite for fixed s and gapped compact angle arc',
   ultraviolet_remainder='O(Lambda^-1) with explicit factor 16; any fixed inverse power with order-dependent uncomputed constants by all-order local cancellation',
   physical_A1_varying_residue='not established',independent_review='domain signs, gap, HS bound and local subtraction reviewed without substantive error'),
  open=['full vector-Goldstone hybrid differentiated UV remainder','numerical renormalized actual-completion residue','matching of independent higher operators and physical pole'],
  provenance={str(p.name):hashlib.sha256(p.read_bytes()).hexdigest() for p in [old.gp.CARD_PATH,Path(gauge.__file__),Path(old.v2.__file__)]})
 (HERE/(PFX+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(dict(passed=out['passed'],total=out['total'],status=out['status'],B_positive_eigenvalues=out['B_positive_eigenvalues'],gap=out['active_gap_at_sigma_one']),indent=2))
 if out['passed']!=out['total']:raise SystemExit(1)

if __name__=='__main__':main()
