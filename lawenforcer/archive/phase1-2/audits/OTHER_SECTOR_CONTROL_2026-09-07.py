"""Continuous quark and constant-background gauge control.

New successor only. The v1 coloured engine is read-only and is not silently
identified with its explicitly transported v2 successor. Closed formulas and
exact rational Card inequalities support the sibling proof; samples validate
transcription, not universal bounds. No old certificate main() is executed.
"""
from __future__ import annotations
import copy,hashlib,importlib.util,json,math,sys
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
sys.path.insert(0,str(HERE.parent/'tmp/gate761a_interval_deps'))
PFX='OTHER_SECTOR_CONTROL_2026-09-07'


def load(name,filename):
 spec=importlib.util.spec_from_file_location(name,HERE/filename)
 mod=importlib.util.module_from_spec(spec);sys.modules[name]=mod;spec.loader.exec_module(mod)
 return mod


lw=load('other_sector_actual_limit','LARGE_W_ACTUAL_LIMIT_2026-09-07.py')
coloured=load('other_sector_coloured','GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE.py')
gauge=load('other_sector_gauge','GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py')


def signed_coloured(cfg):
 out=copy.deepcopy(cfg)
 for key in ['Z_short_PsiR','Z_long_Lm_1_2','Z_junction_long_ell','Z_junction_high_e']:
  out[key]=-out[key]
 return out


class Quark(lw.ActualLimit):
 def __init__(self,cfg):
  super().__init__()
  self.cfg=cfg;self.ell0=cfg['short_length'];self.W0=math.pi/(2*self.ell0)
  self.lambda_c=lw.bd(cfg['lambda_ell'],cfg['lambda_e'])
  self.highz_c=lw.bd(cfg['Z_junction_high_ell'],-cfg['Z_junction_high_e'])
  self.longz_c=lw.bd(-cfg['Z_junction_long_ell'],cfg['Z_junction_long_e'])
  self.AL,self.AR=self.short_coefficient(0,'L'),self.short_coefficient(0,'R')

 def long_nd(self,q,theta,neutral=False):
  if neutral:raise ValueError('This is a nonneutral quark slice')
  n,d=self.lr.long_nd_ball(q,q,theta,theta,signed_coloured(self.cfg))
  return n.c,d.c


class TransverseGauge:
 def __init__(self,card):
  self.card=card;self.nu=2/3
  self.arr=gauge.electroweak_arrays(card,self.nu)
  self.j=gauge.electroweak_junction_embedding(0)
  basis,_=np.linalg.qr(self.j,mode='complete');self.w=basis[:,4:]
  self.kshort=self.arr['density_s']*self.arr['ell_s']
  self.z=self.arr['Z_j0']
  self.pn=np.diag([1.0]*6+[0.0]*4+[1.0])
  rawgen=gauge.antisymmetric_generator(3,4)
  bg=gauge.so5_basis();self.gen=np.zeros((11,11))
  for i,x in enumerate(bg):
   for j,y in enumerate(bg):self.gen[i,j]=gauge.generator_inner(x,rawgen@y-y@rawgen)

 def compressed(self,s,q,theta,derivatives=False):
  if not(0<=s<=1 and q>0):raise ValueError('Expected 0<=s<=1, q>0')
  x=s*self.arr['ell_s']*q
  ratio=1.0 if s==0 else x/math.tanh(x)
  hs=ratio/(self.kshort*q*q)
  r=gauge.long_wilson_rotation(theta)
  hl=(self.pn/math.tanh(q)+(np.eye(11)-self.pn)*math.tanh(q))/q
  ds=np.diag([s]*7+[1.0]*11)
  c=self.w.T@(lw.bd(np.diag(hs),r.T@hl@r)+ds@self.z@ds)@self.w
  if not derivatives:return c
  a=(2/(q*math.sinh(2*q)) if q<=1 else 4*math.exp(-2*q)/(q*(1-math.exp(-4*q))))
  e=self.pn@r@self.w[7:,:]
  e1=self.pn@self.gen@r@self.w[7:,:]
  e2=self.pn@self.gen@self.gen@r@self.w[7:,:]
  c1=a*(e1.T@e+e.T@e1)
  c2=a*(e2.T@e+2*e1.T@e1+e.T@e2)
  return c,c1,c2

 def relative(self,s,q,theta):
  return lw.logabs(self.compressed(s,q,theta))-lw.logabs(self.compressed(s,q,0))

 def angular(self,s,q,theta):
  c,c1,c2=self.compressed(s,q,theta,True)
  x1=np.linalg.solve(c,c1)
  values=[np.trace(x1),np.trace(np.linalg.solve(c,c2)-x1@x1)]
  if max(abs(z.imag) for z in values)>1e-10:raise ArithmeticError('Unexpected imaginary angular trace')
  return float(values[0].real),float(values[1].real)


def main():
 card=json.loads((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_text())
 configs=coloured.load_coloured_configurations(card)
 checks=[]
 def check(name,ok,value=None):checks.append(dict(name=name,ok=bool(ok),value=value))
 common=['M_Psi_L','M_Psi_R','M_Lm','Z_short_PsiL','Z_short_PsiR',
         'Z_long_Lm_2_1','Z_long_Lm_1_2','Z_junction_high_ell','Z_junction_long_ell','lambda_ell']
 check('shared quark-doublet frame and bridge preserved',all(configs['Q=+2/3'][k] is configs['Q=-1/3'][k] for k in common))
 quark_models={name:Quark(cfg) for name,cfg in configs.items()}
 cardbounds={};reconstruction=[];quark_limits=[];v1_differences=[];response_ratios=[]
 for name,cfg in configs.items():
  model=quark_models[name]
  b={}
  for key in ['Z_short_PsiL','Z_short_PsiR','Z_long_Lm_2_1','Z_long_Lm_1_2']:
   b[key]=lw.exact_hermitian_lower(cfg[key])>=Fraction(1,12) and lw.exact_norm_upper(cfg[key])<=Fraction(1,4)
  for key in ['Z_junction_high_ell','Z_junction_high_e','Z_junction_long_ell','Z_junction_long_e']:
   b[key]=lw.exact_hermitian_lower(cfg[key])>=Fraction(1,10) and lw.exact_norm_upper(cfg[key])<=Fraction(1,4)
  b['long_mass_at_most_1/2']=all(abs(Fraction.from_float(float(x.real)))<=Fraction(1,2) for x in np.diag(cfg['M_Lm']))
  b['bridge_norm_at_most_1/8']=lw.exact_norm_upper(model.lambda_c)<=Fraction(1,8)
  cardbounds[name]=b
  check(name+' exact rational Card bounds',all(b.values()),b)
  for q,theta in [(.02,.7),(.5,1.3),(3,2.4)]:
   signed=signed_coloured(cfg)
   raw=coloured.charged.matching_parts(q,theta,signed)[0]
   direct=model.charged_matrix(1,q,theta)
   reconstruction.append(lw.norm(raw-direct)/max(1,lw.norm(raw)))
   old=coloured.charged.direct_log_ratio(q,theta,cfg)
   new=model.relative('charged',1,q,theta)
   v1_differences.append(dict(sector=name,q=q,theta=theta,v1=old,v2=new,difference=new-old))
   limit=model.relative('charged',0,q,theta)
   seq=[]
   for s in [.1,.01,.001]:
    value=model.relative('charged',s,q,theta)
    seq.append(dict(s=s,relative=value,limit_error=abs(value-limit)))
    if s*q<=.1:
     err=lw.norm(model.sigma_charged(s,q)-model.sigma_charged(0,q))
     response_ratios.append(err/((13/32)*s*s*q))
   quark_limits.append(dict(sector=name,q=q,theta=theta,literal_limit=limit,finite_s=seq))
 check('v2 quark reconstruction agrees with independently transported frozen parent',max(reconstruction)<1e-11,max(reconstruction))
 check('frozen v1 and transported v2 are distinct actual determinants',max(abs(x['difference']) for x in v1_differences)>1e-3)
 check('samples validate analytic quark response bound',max(response_ratios)<1,max(response_ratios))
 # Only the long 6x6 Schur determinant varies with s after the theta-blind
 # high factor and s-independent long cap cancel. Keep both angles explicit.
 band_prefactor=2*6*2*Fraction(65,16)
 check('exact quark band prefactor includes six Schur dimensions and both angles',
       band_prefactor==Fraction(195,2) and band_prefactor/32==Fraction(195,64),
       dict(schur_dimension=6,angles=2,log_inequality_factor=2,
            relative_log_coefficient=str(band_prefactor),
            integrated_coefficient_before_inverse_pi_squared=str(band_prefactor/32)))

 tg=TransverseGauge(card)
 check('actual gauge tangential and far normal matrices all zero',all(np.count_nonzero(tg.arr[k])==0 for k in ['K_s','K_l','K_j','Z_s','Z_l']))
 check('gauge bulk long densities exactly one',np.array_equal(tg.arr['density_l'],np.ones(11)))
 check('short integrated bulk coefficients between5/8and1',all(Fraction(5,8)<=Fraction.from_float(float(x))<=1 for x in tg.kshort))
 normal=gauge.lift_junction_normal_form(card)
 check('normal action PSD by exact loaded Gershgorin and norm <=1',lw.exact_hermitian_lower(normal)>=0 and lw.exact_norm_upper(normal)<=1)
 check('density inverse contraction for shear bound',all(Fraction.from_float(float(x))>=1 for x in np.r_[tg.arr['density_s'],tg.arr['density_l']]))
 check('complement dimension and numerical orthonormality diagnostic',tg.w.shape==(18,14) and lw.norm(tg.w.T@tg.w-np.eye(14))<1e-13 and lw.norm(tg.j.T@tg.w)<1e-13)
 check('adjoint Wilson generator norm1 diagnostic',abs(lw.norm(tg.gen)-1)<1e-13)
 compression=[];gauge_limits=[];gauge_bounds=[];angular_differences=[]
 family=next(iter(quark_models.values())).mods['family']
 for s in [1.0,.1,.001]:
  fc,_=family.instantiate(card,2*math.pi/s)
  for q,theta in [(.02,.7),(.5,1.3),(3,2.4),(5,.71)]:
   full=lw.logabs(gauge.electroweak_matching_matrix(fc,q,theta,tg.nu))-lw.logabs(gauge.electroweak_matching_matrix(fc,q,0,tg.nu))
   reduced=tg.relative(s,q,theta)
   compression.append(abs(full-reduced))
   c=tg.compressed(s,q,theta);cl=tg.compressed(0,q,theta)
   delta=2*s+s*s/24
   gauge_bounds.append(lw.norm(c-cl)/delta)
   first,second=tg.angular(s,q,theta)
   if q<=1:angular_differences.append(max(abs(first)/(56/q),abs(second)/(224/q**2)))
   else:angular_differences.append(0.0)
   gauge_limits.append(dict(s=s,q=q,theta=theta,R=reduced,literal_limit=tg.relative(0,q,theta),first=first,second=second))
 check('exact positive14x14 gauge compression matches frozen47x47 determinant',max(compression)<1e-9,max(compression))
 check('samples validate proved uniform gauge matrix-limit bound',max(gauge_bounds)<1,max(gauge_bounds))
 check('samples validate proved uniform gauge angular IR bounds',max(angular_differences)<1,max(angular_differences))
 # Check derivative transcription independently of the analytic inequality.
 h=1e-4;q=.7;theta=.9;s=.03
 f=tg.relative(s,q,theta);fp=tg.relative(s,q,theta+h);fm=tg.relative(s,q,theta-h)
 a1,a2=tg.angular(s,q,theta)
 errs=[abs(a1-(fp-fm)/(2*h)),abs(a2-(fp-2*f+fm)/(h*h))]
 check('gauge analytic angular derivatives agree with independent finite differences',max(errs)<2e-5,errs)
 # Actual finite-lattice Ward transcription. The general proof is algebraic
 # in P_t iota=P_0, penalty iota=0 and Pi iota=I; these points are not a Ward
 # or continuum certificate by themselves.
 deriv=load('other_consistent_quartet','GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py')
 gp=load('other_gauge_pilot',deriv.PILOT_PATH.name)
 base=load('other_gauge_mesh_base',gp.BASE_PATH.name)
 package=json.loads((HERE/'GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json').read_text())
 qt={theta:deriv.ConsistentQuartet(gp.Mesh(base,gauge,card,package,2,6,twist=theta)) for theta in [0,.71]}
 ward_rows=[]
 def quartet_measure_term(quartet):
  p=quartet.penalty[np.ix_(quartet.boundary_state_rows,quartet.boundary_state_rows)]
  return .5*lw.logabs(p)-.5*lw.logabs(quartet.m0)
 measure_difference=quartet_measure_term(qt[.71])-quartet_measure_term(qt[0])
 for q in [.5,2.0]:
  target=1.5*(lw.logabs(qt[.71].transverse(q))-lw.logabs(qt[0].transverse(q)))
  for xi in [.5,1.0,3.0]:
   relative=qt[.71].gamma_consistent(q,xi)-qt[0].gamma_consistent(q,xi)
   ward_rows.append(dict(q=q,xi=xi,raw_relative=relative,transverse_target=target,
     raw_difference=relative-target,identified_measure_difference=measure_difference,
     normalized_relative=relative-measure_difference,error=abs(relative-measure_difference-target)))
 check('raw finite lattice has nonzero missing measure factor',abs(measure_difference)>1e-8,measure_difference)
 check('finite lattice validates exact cancellation after explicit measure normalization',max(x['error'] for x in ward_rows)<1e-10,max(x['error'] for x in ward_rows))
 ward_defects=[max(qt[theta].ward_checks(q).values()) for theta in qt for q in [.5,2.0]]
 check('finite lattice validates algebraic Ward intertwining',max(ward_defects)<1e-12,max(ward_defects))
 result=dict(status='EXPLICIT V2 QUARK AND POSITIVE TRANSVERSE GAUGE CONTINUOUS CONTROL DERIVED',
  checks=checks,exact_quark_card_bounds=cardbounds,quark_v1_v2_differences=v1_differences,
  quark_actual_limit_examples=quark_limits,gauge_actual_limit_examples=gauge_limits,finite_lattice_ward_diagnostics=ward_rows,
  quark_theorem=dict(frame='explicit v2 successor, not frozen v1',UV='|R_a|<=1344 exp(-2q), q>=24',
    IR='|R_a|<=138+54 log(1/q),0<q<=1',response='deltaSigma<=13/32 s²q, sq<=1/10',
    band_bound='6-dimensional long Schur; two angles: 12[-log(1-65s²/16)]<=195s²/2',
    integrated_limit='uniform C3; function error O(s² log^4(1/s)); fixed weights preserve convergence',
    angular_UV='orders1,2,3 bounded by(280,322,434)exp(-2q)',
    derivative_rates='first O(s^(4/3)log^(8/3)), second O(s^(2/3)log^(4/3)); explicit M in proof',
    derivative_proof='36-dimensional endpoint construction in ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md'),
  gauge_theorem=dict(operator='constant-background Route-H transverse continuum, synthetic Card and declared trace sidecar',
    matrix_dimension=14,limit='literal s=0 compressed C_W',matrix_error='||C_s-C_0||<=2s+s²/24 for all q>0',
    UV='|R_T|<=448q exp(-2q), q>=4',IR='|R_T|<=28+28log(1/q),0<q<=1',
    angular_IR='|R_T first|<=56/q; |R_T second|<=224/q²',
    angular_UV='|R_T first|<=448q exp(-2q); |R_T second|<=1344q exp(-2q)',
    integrated_limit='uniform C² in Wilson angle; conservative O(s log^6(1/s))',
    gauge_ghost_multiplier='3/2 conditional on specified finite Gaussian measure; raw quartet leaves1/2Delta logdetP-1/2Delta logdetm0',
    measure_selection_status='EXPLICIT_SUCCESSOR_CHOICE_NOT_SELECTED_BY_WARD',
    partition_function_multiplier='sqrt(det P_b)/sqrt(det m0), up to theta-independent factors',
    coordinate_gram_factors='bosonic gauge coordinate sqrt(det m0); ghost-antighost Berezin pair 1/det m0',
    auxiliary_penalty_measure='sqrt(det P_b) dv/(2pi)^(r/2), chosen so the penalty Gaussian integrates to one'),
  newly_identified_issue=dict(raw_quartet_exact_cancellation=False,
    missing_term='1/2 Delta logdetP -1/2 Delta logdetm0(theta)',
    significance='q-independent relative term; raw cancellation fails and unregulated integration diverges; parent measure selection remains a matching requirement'),
  scope=dict(frozen_engines_changed=False,physical_vacuum=False,physical_pole=False,
    normalized_gauge_measure_selected_by_parent=False,
    variable_background_gauge_residue_certified=False,full_nonabelian_Ward_identity=False),
  hashes={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in [
   'GATE761A_SYNTHETIC_VALIDATION_CARD.json','GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE.py',
   'GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py','GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py',
   'LARGE_W_ACTUAL_LIMIT_2026-09-07.py','CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md',
   'ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md']})
 out=HERE/(PFX+'.json');out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(checks=checks,output=str(out)),indent=2))
 if not all(x['ok'] for x in checks):raise SystemExit(1)


if __name__=='__main__':main()
