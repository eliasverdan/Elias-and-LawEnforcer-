"""Exact-constant checker and algebra diagnostics for angular derivative control.

The companion note is the proof. Point checks never choose a bound.
"""
from pathlib import Path
import importlib.util, sys, json, argparse
from fractions import Fraction as F
root=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('p',root/'audits/CONTINUOUS_DETERMINANT_PROOF_2026-09-07.py')
p=importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
u=p.load('u',p.DIAGNOSTIC_PATH)
core=u.load_module('coreang',u.CORE_PATH); neutral=u.load_module('neuang',u.NEUTRAL_PATH)
parent=u.load_module('parang',u.PARENT_PATH); convention=u.load_module('conang',u.CONVENTION_PATH)
cfg=neutral.load_configuration(p.json.loads(u.CARD_PATH.read_text()),parent)
mp=u.mp; mp.dps=80
import numpy as np
i3,z3=mp.eye(3),mp.zeros(3)
K0,M0=u.mpm(core.local_kinetic_base(cfg)),u.mpm(core.local_mass(cfg))
pr=mp.diag([0]*3+[1]*6+[0]*3); co=mp.eye(12)-pr
s2=u.block([[co,-pr],[-pr,co]])
signed=convention.wentzell_signed(cfg)
chi=u.bdiag(u.bdiag(i3,-i3),u.bdiag(-i3,i3))
bridge=u.bdiag(u.mpm(cfg['lambda_ell']),u.mpm(cfg['lambda_e']))
bridge12=u.block([[mp.zeros(6),bridge],[u.conj(bridge).T,mp.zeros(6)]])
zj=u.bdiag(u.bdiag(u.mpm(cfg['Z_junction_high_ell']),u.mpm(cfg['Z_junction_high_e'])),u.bdiag(u.mpm(cfg['Z_junction_long_ell']),u.mpm(cfg['Z_junction_long_e'])))

def setblock(out,rows,cols,block):
 for i,r in enumerate(rows):
  for j,c in enumerate(cols): out[r,c]+=block[i,j]

def extension(q,theta,endpoint_coefficient=mp.mpf(1)/10):
 rot=u.block([[mp.cos(theta/2)*i3,mp.sin(theta/2)*i3],[-mp.sin(theta/2)*i3,mp.cos(theta/2)*i3]])
 aa,bb,dd=mp.zeros(6),mp.zeros(6),mp.zeros(6)
 for ix,m0 in enumerate(list(np.diag(cfg['M_Lm']).real)*2):
  mass=mp.mpf(float(m0)); kap=mp.sqrt(q*q+mass*mass); cc,ss=mp.cosh(kap),mp.sinh(kap)/kap
  aa[ix,ix],bb[ix,ix],dd[ix,ix]=cc+mass*ss,q*ss,cc-mass*ss
 h0=u.block([[aa*bb**-1,-bb**-1],[-bb**-1,dd*bb**-1]])
 vals,vecs=mp.eighe(q*h0-q*q*endpoint_coefficient*mp.eye(12))
 r0=vecs*mp.diag([mp.sqrt(x) for x in vals])*u.conj(vecs).T
 r=r0*u.bdiag(mp.eye(6),u.conj(rot).T)
 edge=mp.zeros(36)
 ui=list(range(12,15))+list(range(9,12))+list(range(15,21)); aux=list(range(24,36))
 setblock(edge,ui,ui,q*endpoint_coefficient*mp.eye(12));setblock(edge,aux,aux,q*mp.eye(12))
 setblock(edge,ui,aux,u.conj(r).T);setblock(edge,aux,ui,-r)
 setblock(edge,list(range(15,18)),list(range(15,18)),q*u.mpm(cfg['Z_long_Lm_2_1']))
 setblock(edge,list(range(21,24)),list(range(21,24)),q*u.mpm(cfg['Z_long_Lm_1_2']))
 setblock(edge,list(range(12,15)),list(range(6,9)),i3);setblock(edge,list(range(6,9)),list(range(12,15)),-i3)
 setblock(edge,list(range(18,21)),list(range(21,24)),-i3);setblock(edge,list(range(21,24)),list(range(18,21)),i3)
 nh,dh=u.high_nd(q,cfg,True)
 setblock(edge,list(range(6)),list(range(6)),-dh**-1*nh)
 fc=edge.copy();setblock(fc,list(range(12)),list(range(12)),q*zj+chi*bridge12)
 # Duplicate edge and its transpose, then move physical rows first.
 doubled=u.bdiag(edge,edge.T)
 inds=list(range(12))+list(range(36,48))+list(range(12,36))+list(range(48,72))
 fn=mp.matrix([[doubled[i,j] for j in inds] for i in inds])
 conjmat=u.bdiag(s2,mp.eye(48));fn=conjmat*fn*conjmat
 setblock(fn,list(range(24)),list(range(24)),u.block([[q*K0,u.conj(M0)],[-M0,q*K0.T]]))
 derivatives=[]
 generator=u.block([[z3,i3/2],[-i3/2,z3]])
 for order in (1,2,3):
  dr=r0*u.bdiag(mp.zeros(6),(-generator)**order*u.conj(rot).T)
  de=mp.zeros(36)
  setblock(de,ui,aux,u.conj(dr).T);setblock(de,aux,ui,-dr)
  dend=u.bdiag(de,de.T)
  dn=mp.matrix([[dend[i,j] for j in inds] for i in inds])
  derivatives.append((de,conjmat*dn*conjmat))
 return fc,fn,edge,derivatives

def analytic_log_derivatives(matrix,ders):
 inv=matrix**-1
 b1,b2,b3=[inv*der for der in ders]
 trace=lambda a: sum(a[i,i] for i in range(a.rows))
 return [mp.re(trace(b1)),mp.re(trace(b2-b1*b1)),
         mp.re(trace(b3-3*b1*b2+2*b1*b1*b1))]


def diagnostics():
 rows=[]
 for q in (mp.mpf('.0001'),mp.mpf('.3'),mp.mpf(1)):
  fc0,fn0,_,_=extension(q,mp.mpf(0))
  c0=u.charged_matching(q,mp.mpf(0),signed)
  n0=u.x24_v2(q,mp.mpf(0),cfg,core.local_kinetic_base(cfg),core.local_mass(cfg))
  for theta in (mp.mpf('.7'),mp.pi):
   fc,fn,edge,ders=extension(q,theta)
   oldc=u.charged_matching(q,theta,signed)
   oldn=u.x24_v2(q,theta,cfg,core.local_kinetic_base(cfg),core.local_mass(cfg))
   ec=abs((mp.det(fc)/mp.det(fc0))/(mp.det(oldc)/mp.det(c0))-1)
   en=abs((mp.det(fn)/mp.det(fn0))/(mp.det(oldn)/mp.det(n0))-1)
   oldw=-u.long_nd(q,theta,cfg,True)[1]**-1*u.long_nd(q,theta,cfg,True)[0]
   sch=edge[:12,:12]-edge[:12,12:]*edge[12:,12:]**-1*edge[12:,:12]
   ew=mp.norm(sch[6:,6:]-oldw)
   assert max(ec,en,ew)<mp.mpf('1e-60')
   dc=analytic_log_derivatives(fc,[a[0] for a in ders])
   dn=analytic_log_derivatives(fn,[a[1] for a in ders])
   xi=[-2*a-b for a,b in zip(dc,dn)]
   assert abs(xi[0])<=1944/q
   assert abs(xi[1])<=972/q+25920/q**2
   assert abs(xi[2])<=486/q+39366/q**2+708588/q**3
   rows.append({'q':str(q),'theta':str(theta),
                'charged_determinant_ratio_identity_error':float(ec),
                'neutral_determinant_ratio_identity_error':float(en),
                'long_response_Schur_identity_error':float(ew),
                'analytic_trace_derivatives_Xi':[str(x) for x in xi]})
 return {'role':'transcription diagnostics only; no sample chooses any proof constant',
         'mpmath_dps':mp.dps,'rows':rows}


def main():
 parser=argparse.ArgumentParser()
 parser.add_argument('--skip-diagnostics',action='store_true')
 parser.add_argument('--output',type=Path,default=root/'audits/ANGULAR_DERIVATIVE_CONTROL_2026-09-07_RESULT.json')
 args=parser.parse_args()
 # Verify the entire established input chain before using its exact Card bounds.
 previous_path=root/'audits/CONTINUOUS_DETERMINANT_PROOF_2026-09-07_RESULT.json'
 previous=json.loads(previous_path.read_text())
 for name,digest in previous['provenance'].items():
  assert p.sha(root/'audits'/name)==digest, f'previous theorem source changed: {name}'
 assert previous['scope']['uniform_in_large_W'] is True
 for key in ('lambda_ell','lambda_e'):
  aa=p.exact_parts(cfg[key])
  assert all(max(abs(aa[i][i][0]),abs(aa[i][i][1])) > sum(
      (abs(aa[i][j][0])+abs(aa[i][j][1]) for j in range(3) if i!=j),F(0))
      for i in range(3)), 'strict diagonal dominance proving bridge invertibility failed'
 # All-q-window and all-angle inequalities, using rational upper constants.
 assert F(9,4)**2>5 and F(8)**2>51
 assert F(1,10)<F(1,5) and F(1,102)<F(1,51)
 assert min(F(1,8),F(1,12),F(1,10),F(1))==F(1,12)
 action_dimension=2*36+72
 assert action_dimension==144
 assert 144*12*F(9,8)==1944
 assert 144*12*F(9,16)==972
 assert 144*12**2*F(5,4)==25920
 assert 144*12*F(9,32)==486
 assert 144*3*12**2*F(9,8)*F(9,16)==39366
 assert 144*2*12**3*F(9,8)**3==708588
 # UV recurrences: ||W^(j)|| <= (5/2,3,4) epsilon.
 eps,aa=F(1,18),F(18,17)
 assert aa*F(9,4)<=F(5,2)
 assert aa*(F(9,4)+5*eps)<=3
 assert aa*(F(9,4)+3*(F(5,2)+3)*eps)<=4
 assert 6*aa<=7
 assert 6*(aa+aa**2*eps)<=7
 assert 6*(aa+3*aa**2*eps+2*aa**3*eps**2)<=8
 assert 24*(F(1,3)*3+F(1,9)*F(25,4)*eps)+14<=40
 assert 24*(F(4,3)+F(5,2)*eps+F(125,108)*eps**2)<=36
 uv_constants=[952,1120,1456]
 assert uv_constants==[4*17*14,4*20*14,4*26*14]
 Q=F(24)
 tail_polynomial=Q**3/2+3*Q**2/4+3*Q/4+F(3,8)
 uv_tails=[p.decimal_upper(F(c)*tail_polynomial/(72*p.exp_lower(48,256))) for c in uv_constants]
 coarse=[144*102,144*3*102**2*4*2,144*2*102**3*4**3]
 assert coarse==[14688,35956224,19560185856]
 M_upper=(coarse[0]*Q**3/3+coarse[1]*Q**2/2+coarse[2]*Q)/72+F(1456)*tail_polynomial/(72*p.exp_lower(48,256))
 ir_examples=[]
 for delta in (F(1,100),F(1,1000),F(1,10000)):
  vals=[648*delta**3,324*delta**3+12960*delta**2,
        162*delta**3+19683*delta**2+708588*delta]
  ir_examples.append({'delta':str(delta),'normalized_IR_derivative_tail_upper':[p.decimal_upper(x/72) for x in vals]})
 limit_examples=[]
 for N in (24,32,48,64,96):
  s_upper=1/p.exp_lower(N,256)
  assert N*s_upper<F(1,10)
  assert F(9,4)*s_upper**2+F(676,1000)/p.exp_lower(F(N,2),256)<F(1,2)
  # Equation (26) at exact s=exp(-N), epsilon=sqrt(s), Q=N, pi>3.
  P=F(N**3,2)+F(3*N**2,4)+F(3*N,4)+F(3,8)
  E=(s_upper**2*(303+54*N)/72+
     (F(27,4)*s_upper**2*N**4+s_upper*(F(144,125)*N**3+F(18,125)*N**4+F(3,625)*N**5))/9+
     F(1120,9)*s_upper**2*P)
  # Report exact rational inputs to interpolation, avoiding nonrigorous roots.
  limit_examples.append({'exact_s':f'exp(-{N})','uniform_C0_error_upper':p.decimal_upper(E),
                         'first_derivative_error_formula':'(4/3) M^(1/3) E^(2/3)',
                         'second_derivative_error_formula':'(14/3) M^(2/3) E^(1/3)'})
 result={
  'result':'PROVED_UNIFORM_C3_AND_LARGE_W_C2_CONVERGENCE_FOR_CURRENT_LEPTON_MAGNITUDE_FUNCTIONAL',
  'scope':{'theta':'every real theta','family':'exact 0<s=W0/W<=1, and the actual limiting operator at s=0',
           'functional':'U=(8 pi^2)^-1 integral q^3 [-2 R_e-R_N] dq',
           'differentiability':'global C3, including massless angles; C4 is not asserted',
           'phases':False,'finite_band_numerical_integral':False,'other_particle_sectors':False},
  'enlarged_matrix':{'charged_dimension':36,'neutral_dimension':72,
    'endpoint_DtN_bounds_q_le_1':'q/5 I <= H_theta <=5/q I',
    'positive_extension':'[[q a I,R_theta^dagger],[-R_theta,q I]], R_theta^dagger R_theta=q H_theta-q^2 a I',
    'a_q_le_1':'1/10','inverse_bound_q_le_1':'12/q',
    'a_q_le_24':'1/102','inverse_bound_q_le_24':'102/q'},
  'IR_derivatives':{'first':'1944/q','second':'972/q+25920/q^2','third':'486/q+39366/q^2+708588/q^3',
    'normalized_tail_first':'648 delta^3/(8 pi^2)',
    'normalized_tail_second':'[324 delta^3+12960 delta^2]/(8 pi^2)',
    'normalized_tail_third':'[162 delta^3+19683 delta^2+708588 delta]/(8 pi^2)',
    'examples':ir_examples},
  'UV_derivatives':{'q_domain':'q>=24','absolute_Xi_derivative_C_times_exp_minus_2q':uv_constants,
    'normalized_Q24_tail_upper':uv_tails},
  'global_third_derivative_norm_upper':p.decimal_upper(M_upper),
  'large_W':{'source':'LARGE_W_ACTUAL_LIMIT_2026-09-07.md, equation (26)',
    'first_derivative_uniform_error':'(4/3) M^(1/3) E(s)^(2/3)',
    'second_derivative_uniform_error':'(14/3) M^(2/3) E(s)^(1/3)',
    'first_derivative_rate':'O(s^(2/3) log(1/s)^(10/3))',
    'second_derivative_rate':'O(s^(1/3) log(1/s)^(5/3))',
    'third_derivative_convergence':'uniform convergence by the common integrable majorant; no explicit rate asserted',
    'examples':limit_examples},
  'zero_mode_structure':{'charged_q0_theta0_kernel_dimension':6,
    'charged_q0_away_from_2piZ_kernel_dimension':0,
    'bridge_invertibility':'proved by exact loaded-entry strict diagonal dominance',
    'C4_status':'not proved; massless branches are present and higher differentiability needs a projected branch analysis'},
  'diagnostics':None if args.skip_diagnostics else diagnostics(),
  'provenance':{name:p.sha(root/'audits'/name) for name in (
      'CONTINUOUS_DETERMINANT_PROOF_2026-09-07_RESULT.json',
      'LARGE_W_ACTUAL_LIMIT_2026-09-07.md',
      'ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md',Path(__file__).name)},
 }
 args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps({k:result[k] for k in ('result','global_third_derivative_norm_upper','UV_derivatives','IR_derivatives','large_W')},indent=2))


if __name__=='__main__':
 main()
