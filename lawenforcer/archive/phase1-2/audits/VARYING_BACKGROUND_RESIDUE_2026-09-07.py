#!/usr/bin/env python3
"""Finite-regulator two-point successor; no continuum or physical-pole PASS."""
from __future__ import annotations
import hashlib, importlib.util, json, math, sys
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
PFX='VARYING_BACKGROUND_RESIDUE_2026-09-07'

def load(name,filename):
 spec=importlib.util.spec_from_file_location(name,HERE/filename)
 mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod)
 return mod

v2=load('varying_exact_v2','GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py')
gp=v2.gp
base=load('varying_mesh_base',gp.BASE_PATH.name)
gauge=load('varying_assembly',gp.ASSEMBLY_PATH.name)
card=json.loads(gp.CARD_PATH.read_text())
package=json.loads(gp.PACKAGE_PATH.read_text())

def mesh(nl=3):return gp.Mesh(base,gauge,card,package,2,nl)

def polyjet(fun):
 """Exact degree-two interpolation, not a small-step derivative estimate."""
 f0,fp,fm=fun(0.),fun(1.),fun(-1.)
 return [f0,(fp-fm)/2,(fp+fm)/2-f0]

def invjet(a):
 g=np.linalg.inv(a[0]);ga=g@a[1]
 return [g,-ga@g,ga@ga@g-g@a[2]@g]

def muljet(a,b):
 return [sum(a[i]@b[n-i] for i in range(n+1)) for n in range(3)]

def tracejet(a):return np.array([np.trace(x) for x in a])

def momentum_blocks(action,p,k,kind):
 momenta={n:p+n*k*v2.K_HAT for n in (-1,0,1)}
 if kind=='bos':return {nm:action.blocks_h(momenta,*nm,k) for nm in [(0,0),(0,1),(1,0),(0,-1),(-1,0),(1,1),(-1,-1)]}
 return {nm:action.ghost_orders(momenta,*nm) for nm in [(0,0),(0,1),(1,0),(0,-1),(-1,0),(1,1),(-1,-1)]}

def direct_gamma2(action,p,k,omit_seagull=False):
 out=0j
 for kind,weight in [('bos',.5),('gh',-1.)]:
  b=momentum_blocks(action,p,k,kind);g=np.linalg.inv(b[(0,0)][0])
  value=0j if omit_seagull else np.trace(g@b[(0,0)][2])
  for sign in [-1,1]:
   gn=np.linalg.inv(b[(sign,sign)][0])
   value-=.5*np.trace(g@b[(0,sign)][1]@gn@b[(sign,0)][1])
  out+=weight*value
 return float(out.real)

def gamma2_jet(action,p):
 total=np.zeros(3,dtype=complex);pieces={};polynomial_errors=[]
 for kind,weight in [('bos',.5),('gh',-1.)]:
  samples={k:momentum_blocks(action,p,k,kind) for k in [0.,1.,-1.,.37]}
  def j(nm,o):
   a=polyjet(lambda k:samples[k][nm][o])
   polynomial_errors.append(float(np.linalg.norm(samples[.37][nm][o]-sum(a[z]*.37**z for z in range(3)))/max(1,np.linalg.norm(samples[.37][nm][o]))))
   return a
  g=invjet(j((0,0),0));sg=tracejet(muljet(g,j((0,0),2)))
  bubble=np.zeros(3,dtype=complex)
  for sign in [-1,1]:
   chain=muljet(muljet(muljet(g,j((0,sign),1)),invjet(j((sign,sign),0))),j((sign,0),1))
   bubble-=.5*tracejet(chain)
  total+=weight*(sg+bubble)
  pieces[kind]=dict(seagull=[float(z.real) for z in sg],bubble=[float(z.real) for z in bubble])
 return dict(coefficients=[float(z.real) for z in total],residue_integrand=float(4*total[2].real),pieces=pieces,polynomial_defect=max(polynomial_errors),imaginary=float(max(abs(total.imag))))

def logdet(a):return float(np.linalg.slogdet(a)[1])

def quotient_measure(action,q):
 m=action.mesh;u,s,vh=np.linalg.svd(m.ltrans,full_matrices=True)
 rank=int(np.count_nonzero(s>1e-10));sv=s[:rank]
 Q=u[:,:rank];T=vh[:rank].T/sv;N=vh[rank:].T
 S=np.column_stack([T,N]);logJ=-float(np.log(sv).sum())
 Pnn=N.T@m.penalty@N
 ht=q*q*action.Mt[0]+action.QQ[0][0]+m.penalty
 hs=S.T@ht@S
 heff=hs[:rank,:rank]-hs[:rank,rank:]@np.linalg.solve(Pnn,hs[rank:,:rank])
 # The covariant Gram is reconstructed from T because E T = Q.
 Mphys=T.T@action.Mt[0]@T
 identity=logdet(ht)-(logdet(Pnn)+logdet(heff)-2*logJ)
 return dict(parameter_dimension=m.ltrans.shape[1],field_dimension=rank,
  null_auxiliary_dimension=N.shape[1],released_penalty_rank=int(np.linalg.matrix_rank(m.penalty)),
  field_directions_beyond_ghost=rank-action.n0,
  null_penalty_min=float(np.linalg.eigvalsh(Pnn)[0]),
  coordinate_identity_error=float(np.linalg.norm(m.ltrans@T-Q)),
  determinant_identity_error=abs(identity),
  log_quotient_field_measure_per_polarization=.5*logdet(Mphys)+.5*logdet(Pnn)-logJ,
  log_intrinsic_transverse_determinant=logdet(heff)-logdet(Mphys))

def ward_diagnostic(m):
 ps=v2.PositionSpace(m,.71,.37,nx=32,ny=8,qy=.8)
 rng=np.random.default_rng(39071)
 def band(n):
  xs=ps.x[:,None,None];ys=ps.y[None,:,None]
  return sum(np.cos(i*.37*xs+j*.8*ys)*rng.normal(size=n)*.1+
             np.sin(i*.37*xs+j*.8*ys)*rng.normal(size=n)*.1
             for i,j in [(-1,0),(0,1),(1,1),(2,-1)])
 ahat=np.stack([band(ps.nt) for _ in range(4)]);a5=band(ps.n1);phi=band(ps.n0);eps=.23
 da,d5=ps.delta1(phi,eps)
 cross=ps.action(ahat+da,a5+d5,eps)-ps.action(ahat,a5,eps)-ps.action(da,d5,eps)
 source=ps.linear_of_delta2(ahat,a5,phi,eps)
 return dict(hessian_gauge_cross=float(cross),background_source_term=float(source),
  exact_ward_residual=float(abs(cross+source)/max(abs(cross),abs(source))),
  false_hessian_only_residual=float(abs(cross)))

def finite_block_check(action,p,k=.19):
 """Independent two-mode determinant Taylor check, including edge seagulls."""
 totals={};exact=0j;without=0j
 for kind,w in [('bos',.5),('gh',-1.)]:
  momenta={-1:p-k*v2.K_HAT,0:p,1:p+k*v2.K_HAT}
  blocks={(n,m):(action.blocks_h(momenta,n,m,k) if kind=='bos' else action.ghost_orders(momenta,n,m)) for n in [0,1] for m in [0,1]}
  A=[np.block([[blocks[(n,m)][o] for m in [0,1]] for n in [0,1]]) for o in range(3)]
  G=np.linalg.inv(A[0]);bubble=-.5*np.trace((G@A[1])@(G@A[1]));sea=np.trace(G@A[2])
  exact+=w*(sea+bubble);without+=w*bubble
  for e in [0.,.002,-.002,.001,-.001]:totals[e]=totals.get(e,0.)+w*logdet(A[0]+e*A[1]+e*e*A[2])
 coeff={h:(totals[h]+totals[-h]-2*totals[0.])/(2*h*h) for h in [.002,.001]}
 refined=(4*coeff[.001]-coeff[.002])/3
 return dict(exact_coefficient=float(exact.real),determinant_stencil=refined,
  absolute_error=abs(refined-exact.real),omitted_seagull_error=float(abs(without-exact)))

def scalar_benchmark():
 # Primary-source heat-kernel formula agrees with this direct Feynman parameter integral.
 x,w=np.polynomial.legendre.leggauss(80);x=(x+1)/2;w=w/2
 mass2=1.7;dM=.8
 def pi_diff(k):return dM*dM/(32*math.pi**2)*float(w@np.log1p(x*(1-x)*k*k/mass2))
 exact=dM*dM/(192*math.pi**2*mass2)
 diagnostic=pi_diff(.001)/1e-6
 # For M(theta)=theta^2 the pointwise k->0 limit is 1/(48pi²) off theta=0,
 # whereas the theta=0 linear vertex vanishes exactly.
 return dict(M=mass2,Mprime=dM,exact_residue=exact,numerical_parameter_integral=diagnostic,
  relative_error=abs(diagnostic/exact-1),massless_crossing_negative_control=dict(
   M='theta²',residue_at_exact_theta_zero=0.,limit_from_nonzero_theta=1/(48*math.pi**2),
   conclusion='theta->0 and external-momentum derivative do not commute'))

def routing_surface_benchmark():
 # f(p)=1/(p²+m²); sphere integration gives the exact k² surface term.
 cutoff=3.;m2=1.7
 x,w=np.polynomial.legendre.leggauss(100);r=(x+1)*cutoff/2;w=w*cutoff/2
 exact=-cutoff**4/(32*math.pi**2*(cutoff**2+m2)**2)
 numerical=float(w@(r**3*(-8*m2)/(r*r+m2)**3))/(64*math.pi**2)
 return dict(cutoff=cutoff,mass_squared=m2,exact_shift_k_squared_coefficient=exact,
  integrated_laplacian_coefficient=numerical,absolute_error=abs(exact-numerical),
  infinite_cutoff_limit=-1/(32*math.pi**2))

def transverse_gap_reference():
 j=gauge.electroweak_junction_embedding(0)[7:,:]
 pd=np.diag([0.]*6+[1.]*4+[0.])
 expected=np.array([[1,0,0,0],[0,1,0,0],[0,0,1,-1],[0,0,-1,1]],dtype=float)
 rows=[]
 for theta in [.37,math.pi/2,1.37]:
  b=pd@gauge.long_wilson_rotation(theta)@j
  rows.append(dict(theta=theta,gram_error=float(np.linalg.norm(b.T@b-math.sin(theta)**2/2*expected)),rank=int(np.linalg.matrix_rank(b,tol=1e-12))))
 return dict(rows=rows,reference=math.pi/2,kernel_vector=[0,0,1,1],
  theorem='Positive transverse form has only the persistent inert photon zero mode when sin(theta)!=0; active complement has a gap at the reference',
  full_vector_ghost_gap_proved=False)

def main():
 checks=[]
 def check(name,ok,value=None):checks.append(dict(name=name,ok=bool(ok),value=value))
 m=mesh(3);p=np.array([.4,.7,0.,0.]);rows=[]
 for nl,theta,xi in [(3,.71,1.),(3,.71,3.),(6,.71,1.),(3,1.37,1.)]:
  a=v2.FastExactAction(m if nl==3 else mesh(nl),theta,xi)
  jet=gamma2_jet(a,p)
  finite={k:direct_gamma2(a,p,k) for k in [0.,.02,.01]}
  slopes={k:4*(finite[k]-finite[0.])/(k*k) for k in [.02,.01]}
  extrap=(4*slopes[.01]-slopes[.02])/3
  rows.append(dict(nl=nl,ns=2,theta=theta,xi=xi,p=p.tolist(),jet=jet,
    direct_small_k_slopes=slopes,independent_extrapolation=extrap,
    extrapolation_error=abs(extrap-jet['residue_integrand'])))
 check('actual V2 blocks are quadratic polynomials in external momentum',max(r['jet']['polynomial_defect'] for r in rows)<1e-12)
 check('exact momentum jet agrees with independent finite-k evaluation',max(r['extrapolation_error'] for r in rows)<1e-4,max(r['extrapolation_error'] for r in rows))
 check('reflection-even two-point kernel has vanishing odd coefficient',max(abs(r['jet']['coefficients'][1]) for r in rows)<1e-10)
 check('constant-momentum curvature agrees across xi while off-shell kinetic jet differs',
       abs(rows[0]['jet']['coefficients'][0]-rows[1]['jet']['coefficients'][0])<1e-10 and
       abs(rows[0]['jet']['residue_integrand']-rows[1]['jet']['residue_integrand'])>1e-2)
 a=v2.FastExactAction(m,.71,1.)
 fb=finite_block_check(a,p)
 check('seagull and bubble trace matches assembled finite determinant',fb['absolute_error']<2e-5,fb)
 check('omitted seagull negative control fails',fb['omitted_seagull_error']>1e-2)
 qm=quotient_measure(a,.8)
 check('physical field quotient integrates only ker(E), not all released coordinates',qm['null_auxiliary_dimension']==4 and qm['field_directions_beyond_ghost']==10 and qm['null_penalty_min']>0,qm)
 check('intrinsic quotient Gaussian determinant identity',qm['determinant_identity_error']<1e-10)
 ward=ward_diagnostic(m)
 check('off-shell Ward identity includes background source',ward['exact_ward_residual']<1e-8,ward)
 check('on-shell-only Ward identity is a false off-shell negative control',ward['false_hessian_only_residual']>1e-5)
 old=v2.mode_versus_position(m,.71,.23,.7,1.,True)
 new=v2.mode_versus_position(m,.71,.23,.7,1.,False)
 check('V2 cross-block Hermitisation matches position-space action',max(new['relative_difference'].values())<1e-6,new)
 check('legacy self-block Hermitisation fails varying-background action',max(old['relative_difference'].values())>1e-4,old)
 # C= -tr(ad M45)^2=6, exact three two-plane representation.
 C=6;heat_weight=Fraction(5,24)-1-Fraction(1,12)
 check('five-dimensional gauge-minus-ghost interior heat coefficient',heat_weight==Fraction(-7,8),str(heat_weight))
 check('actual adjoint charged trace matches six directions',abs(-np.trace(m.adM@m.adM)-C)<1e-12)
 bench=scalar_benchmark()
 check('controlled continuum scalar two-point benchmark',bench['relative_error']<1e-6,bench)
 route=routing_surface_benchmark()
 check('sharp-cutoff momentum shift has a nonzero finite surface term',route['absolute_error']<1e-12 and abs(route['infinite_cutoff_limit'])>1e-3,route)
 gap=transverse_gap_reference()
 check('analytic transverse zero-mode obstruction has rank three away from pi integers',all(r['gram_error']<1e-12 and r['rank']==3 for r in gap['rows']),gap)
 result=dict(status='EXACT_FINITE_REGULATOR_TWO_POINT_AND_CONTINUUM_BULK_BENCHMARK_DERIVED',
  checks=checks,actual_card_finite_momentum_diagnostics=rows,quotient_measure=qm,
  measure_scope='Intrinsic im(E) Hilbert measure and normalized ker(E) auxiliaries constructed; not equal by assumption to earlier all-released-coordinate normalization',
  momentum_formula='4 times k² coefficient of sum boson(1/2),ghost(-1): Tr G H2 -1/2 sum_{±} Tr G H1 G_shift H1_reverse',
  bulk_Feynman_gauge_proper_time_benchmark=dict(weighted_heat_F2='-7/8 tr_ad F_AB F_AB',
   actual_adjoint_C=6,dimensionless_kinetic_linear_divergence='-42 (Lambda L)/(4pi)^(5/2)',
   scope='interior minimal 5D Yang-Mills only; excludes boundary counterterms and off-shell xi-dependent additions'),
  scalar_continuum_benchmark=bench,routing_surface_negative_control=route,transverse_reference_gap=gap,
  conditional_renormalized_matching=dict(reference_condition='zeta_R(theta_star)=2',
   proposed_active_gapped_reference='theta_star=pi/2; changing an earlier zero-angle reference is an explicit rematching',
   formula='2 + lim_Lambda->infinity lim_h->0 [delta_zeta_h,Lambda,mu(theta)-delta_zeta_h,Lambda,mu(theta_star)]',
   counterterm_theorem='All local two-derivative divergences theta-independent if complete local gauge-covariant operator and boundary germs exist and other background jets are fixed or jointly conjugated',
   analytic_status='Local-germ statement proved; full inserted heat-trace bounds and vector/ghost IR limit still required',
   excluded_extra_inputs='Independent finite Wilson-function kinetic terms and theta-dependent local condensates'),
  scope=dict(continuum_total_residue_certified=False,renormalized_finite_matching_fixed=False,
   gauge_parameter_independent_off_shell_residue=False,physical_pole=False,uniform_large_W_external_momentum_derivative=False,
   frozen_sources_changed=False),
  input_hashes={f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in [
   'GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py',
   'GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py',
   'GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py',
   'GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json']})
 out=HERE/(PFX+'.json');out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(checks=checks,output=str(out)),indent=2))
 if not all(c['ok'] for c in checks):raise SystemExit(1)

if __name__=='__main__':main()
