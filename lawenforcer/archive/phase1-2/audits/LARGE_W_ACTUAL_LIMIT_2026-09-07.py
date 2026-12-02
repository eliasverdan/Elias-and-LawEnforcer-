"""Actual s=0 lepton response and determinant limit, with analytic bounds.

New unnumbered audit only. Frozen Card/engines are read-only. The literal
s=0 branches below implement closed formulas, never a large finite-W proxy.
See sibling registration and derivation note for proof and scope.
"""
from __future__ import annotations
from pathlib import Path
import copy,hashlib,importlib.util,json,math,sys
from fractions import Fraction
import numpy as np

HERE=Path(__file__).resolve().parent
DEPS=HERE.parent/'tmp/gate761a_interval_deps'
if DEPS.exists():sys.path.insert(0,str(DEPS))
PFX='LARGE_W_ACTUAL_LIMIT_2026-09-07'
FILES=dict(core='GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py',
 neutral='GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py',
 parent='GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py',
 convention='GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py',
 family='GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_CERTIFICATE.py')


def load(name,path):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec)
 sys.modules[name]=m;spec.loader.exec_module(m);return m


def bd(*parts):
 out=np.zeros((sum(len(x) for x in parts),sum(x.shape[1] for x in parts)),complex)
 i=j=0
 for x in parts:out[i:i+len(x),j:j+x.shape[1]]=x;i+=len(x);j+=x.shape[1]
 return out


def nambu(k,m):return np.block([[m,-k.T],[k,m.conj()]])


def logabs(m):return float(np.linalg.slogdet(m)[1])


def norm(m):return float(np.linalg.norm(m,2))


def rational_norm_upper(m):
 # |a+ib|<=|a|+|b|, then ||M||2<=sqrt(||M||1||M||infty).
 absolute=np.abs(m.real)+np.abs(m.imag)
 return max(float(absolute.sum(axis=0).max()),float(absolute.sum(axis=1).max()))


def exact_absolute_rows(m):
 # Exact rational arithmetic on the entries of the actual binary64-loaded
 # matrix. |a+ib|<=|a|+|b|; no floating summation certifies a bound here.
 return [[abs(Fraction.from_float(float(z.real)))+abs(Fraction.from_float(float(z.imag)))
          for z in row] for row in np.asarray(m)]


def exact_norm_upper(m):
 a=exact_absolute_rows(m)
 return max([sum(row,Fraction(0)) for row in a]
            +[sum(col,Fraction(0)) for col in zip(*a)])


def exact_hermitian_lower(m):
 a=exact_absolute_rows(m)
 if not np.array_equal(m,m.conj().T):raise ValueError('Hermitian premise failed')
 return min(Fraction.from_float(float(m[i,i].real))
            -sum((a[i][j] for j in range(len(a)) if j!=i),Fraction(0))
            for i in range(len(a)))


def integrated_error_bound(s):
 """Evaluate the proved uniform-angle bound; this is not quadrature.

 The small-q and UV constants are proved in the companion continuous
 determinant audit. This function only evaluates the closed inequality.
 """
 if not 0<s<1:raise ValueError('Expected 0<s<1')
 eps=math.sqrt(s);upper=max(24.0,math.log(1/s))
 ec=9/4*s*s
 en=lambda q:ec+40*s*(3/25+q/100)**2/q
 valid=s*upper<=.1 and max(ec,en(eps),en(upper))<=.5
 ir=eps**4*(303+108*math.log(1/eps))/(8*math.pi**2)
 middle=((27/4)*s*s*upper**4+s*((144/125)*upper**3+(18/125)*upper**4+(3/625)*upper**5))/math.pi**2
 uv=1120/math.pi**2*math.exp(-2*upper)*(upper**3/2+3*upper**2/4+3*upper/4+3/8)
 return dict(s=s,ir_cutoff=eps,uv_cutoff=upper,premises_satisfied=valid,
             ir_bound=ir,middle_bound=middle,uv_bound=uv,total_bound=ir+middle+uv)


class ActualLimit:
 def __init__(self):
  self.mods={k:load('lw_actual_'+k,HERE/v) for k,v in FILES.items()}
  self.core=self.mods['core'];self.core.iv.dps=40
  self.lr=load('lw_actual_core_lr',HERE/FILES['core']);self.lr.iv.dps=40
  self.mods['convention'].install_neutral(self.core)
  self.card=json.loads((HERE/'GATE761A_SYNTHETIC_VALIDATION_CARD.json').read_text())
  self.cfg=self.mods['neutral'].load_configuration(self.card,self.mods['parent'])
  self.ell0=self.cfg['short_length'];self.W0=math.pi/(2*self.ell0)
  self.k0=self.core.local_kinetic_base(self.cfg);self.m0=self.core.local_mass(self.cfg)
  p=np.zeros((12,12));p[3:9,3:9]=np.eye(6);q=np.eye(12)-p
  self.p,self.q=p,q
  self.s1=np.block([[q,p],[p,q]]);self.s2=np.block([[q,-p],[-p,q]])
  self.U=[0,1,2,12,13,14];self.H=[3,4,5,15,16,17]
  self.L=[6,7,8,9,10,11,18,19,20,21,22,23]
  self.HIGH=self.U+self.H
  self.lambda_c=bd(self.cfg['lambda_ell'],self.cfg['lambda_e'])
  self.highz_c=bd(self.cfg['Z_junction_high_ell'],-self.cfg['Z_junction_high_e'])
  self.longz_c=bd(-self.cfg['Z_junction_long_ell'],self.cfg['Z_junction_long_e'])
  self.AL,self.AR=self.short_coefficient(0,'L'),self.short_coefficient(0,'R')

 def config_at(self,s):
  if s<=0:raise ValueError('Use explicit s=0 formulas, not a degenerate Card')
  card,_=self.mods['family'].instantiate(self.card,self.W0/s)
  return self.mods['neutral'].load_configuration(card,self.mods['parent'])

 def family_local(self,s,rescaled_u=False):
  # Exact mathematical trajectory of the base loaded matrices, evaluated
  # in floating arithmetic. Do not define it by repeatedly rounded Cards.
  scale=np.diag(([1.0]*3 if rescaled_u else [math.sqrt(s)]*3)
                 +[math.sqrt(s)]*3+[1.0]*6)
  k=scale@self.k0@scale;m=scale@self.m0@scale
  m[3:6,3:6]=self.m0[3:6,3:6] # fixed high Majorana block
  return k,m

 def short_data(self,t,chirality):
  key='Psi_L' if chirality=='L' else 'Psi_R'
  mu=np.diag(self.cfg['M_'+key]).real
  kap=np.sqrt(mu*mu+t*t)
  f=np.empty(3)
  for i,k in enumerate(kap):f[i]=self.ell0 if k==0 else np.sinh(self.ell0*k)/k
  c=np.cosh(self.ell0*kap)
  a=np.diag(c+mu*f);d=np.diag(c-mu*f);f=np.diag(f)
  z=self.cfg['Z_short_PsiL' if chirality=='L' else 'Z_short_PsiR']
  # ND signs are the all-left v2 signs. Right LR numerator has opposite sign.
  if chirality=='L':P=d+t*t*z@f;Q=z@a+f
  else:P=a+t*t*z@f;Q=z@d+f
  return t*Q,-P,Q,P

 def short_coefficient(self,t,chirality):
  _,_,Q,P=self.short_data(t,chirality)
  return np.linalg.solve(P,Q)

 def high_charged_h(self,t):
  return bd(self.cfg['Z_junction_high_ell']+self.short_coefficient(t,'L'),
            -self.cfg['Z_junction_high_e']-self.short_coefficient(t,'R'))

 def long_nd(self,q,theta,neutral):
  core=self.core if neutral else self.lr
  cfg=self.cfg if neutral else self.mods['convention'].wentzell_signed(self.cfg)
  n,d=core.long_nd_ball(q,q,theta,theta,cfg)
  return n.c,d.c

 def charged_matrix(self,s,q,theta):
  t=s*q
  nl,dl,Ql,Pl=self.short_data(t,'L');nr,dr,Qr,Pr=self.short_data(t,'R')
  nh=bd(q*Ql,-q*Qr) # N_high/s, exact also at s=0
  dh=bd(dl,dr)
  nn,dd=self.long_nd(q,theta,False)
  z=np.zeros((6,6));i=np.eye(6);br=self.lambda_c
  return np.block([[nh,z,dh,z],[z,nn,z,dd],
                   [q*self.highz_c,br,i,z],[br.conj().T,q*self.longz_c,z,i]])

 def chartfree(self,n,d,k,m):
  p,q=self.p,self.q;dt=d.T
  r11=q+p@dt@p;r12=p@dt@q;r21=q@dt@p;r22=p+q@dt@q
  r1=np.block([[r11,r12],[r21,r22]]);r2=np.block([[r11,-r12],[-r21,r22]])
  zero=np.zeros((12,12))
  return self.s1.T@np.block([[zero,n.T],[-n,zero]])@self.s2+r1.T@nambu(k,m)@r2

 def neutral_matrix(self,s,q,theta):
  t=s*q
  nl,dl,Ql,Pl=self.short_data(t,'L');nr,dr,Qr,Pr=self.short_data(t,'R')
  # Only the high-left U slots are rescaled by s^-1/2.
  nh=bd(q*Ql,nr);dh=bd(dl,dr)
  nn,dd=self.long_nd(q,theta,True)
  k,m=self.family_local(s,rescaled_u=True)
  return self.chartfree(bd(nh,nn),bd(dh,dd),q*k,m)

 def bulk(self,w):
  z=np.zeros((12,12));return self.s1.T@np.block([[z,-w.T],[w,z]])@self.s2

 def high_free(self,s,q):
  if s:
   k,m=self.family_local(s);k=q*k
   w=bd(s*q*self.short_coefficient(s*q,'L'),s*q*self.short_coefficient(s*q,'R'),np.zeros((6,6)))
  else:
   k,m=self.family_local(0,rescaled_u=True);k=q*k
   w=bd(q*self.AL,np.zeros((3,3)),np.zeros((6,6)))
  return self.bulk(w)+nambu(k,m)

 def sigma_neutral(self,s,q):
  j=self.high_free(s,q);h=self.HIGH;l=self.L
  return j[np.ix_(l,l)]-j[np.ix_(l,h)]@np.linalg.solve(j[np.ix_(h,h)],j[np.ix_(h,l)])

 def sigma_charged(self,s,q):
  return q*self.longz_c-self.lambda_c.conj().T@np.linalg.solve(self.high_charged_h(s*q),self.lambda_c)/q

 def neutral_mass_cross(self,q):
  j=nambu(q*self.k0,self.m0)
  return j[np.ix_(self.H,self.L)],j[np.ix_(self.L,self.H)]

 def mass_matrix_h(self):return nambu(np.zeros((3,3)),self.cfg['M_neutral6'][:3,:3])

 def relative(self,sector,s,q,theta):
  fn=self.charged_matrix if sector=='charged' else self.neutral_matrix
  return logabs(fn(s,q,theta))-logabs(fn(s,q,0))


def main():
 model=ActualLimit();checks=[]
 def check(name,ok,value=None):checks.append(dict(name=name,ok=bool(ok),value=value))
 cfg=model.cfg
 check('pinned units L=1,ell0=1/4',cfg['long_length']==1 and model.ell0==0.25)
 check('dimensionless short mass bound |c|<=7/20',max(np.abs(np.diag(cfg[k])).max()*model.ell0 for k in ['M_Psi_L','M_Psi_R'])<=.35000000000001)
 check('short far kinetic norm upper <=1/8',max(rational_norm_upper(cfg[k]) for k in ['Z_short_PsiL','Z_short_PsiR'])<=.125)
 zmin=min(min(np.diag(cfg[k]).real-(np.abs(cfg[k].real)+np.abs(cfg[k].imag)).sum(axis=1)+np.abs(np.diag(cfg[k]).real)) for k in ['Z_junction_high_ell','Z_junction_high_e'])
 check('high charged junction Gershgorin lower >=1/8',zmin>=.125,float(zmin))
 check('charged bridge norm upper <=1/8',rational_norm_upper(model.lambda_c)<=.125)
 check('neutral high mass min >=2/5 and inverse <=5/2',np.array_equal(cfg['M_neutral6'][:3,:3],np.diag([.4,.5,.6])))
 B0,C0=model.neutral_mass_cross(0);B1,C1=[x-y for x,y in zip(model.neutral_mass_cross(1),(B0,C0))]
 check('neutral cross constant norm <=3/25',max(rational_norm_upper(B0),rational_norm_upper(C0))<=.12)
 check('neutral cross linear norm <=1/100',max(rational_norm_upper(B1),rational_norm_upper(C1))<=.01)
 exact_checks={
  'ell0 exactly1/4':Fraction.from_float(model.ell0)==Fraction(1,4),
  'short mu norm <=7/5':all(abs(Fraction.from_float(float(x.real)))<=Fraction(7,5)
        for k in ['M_Psi_L','M_Psi_R'] for x in np.diag(cfg[k])),
  'short far norm <=1/8':all(exact_norm_upper(cfg[k])<=Fraction(1,8)
        for k in ['Z_short_PsiL','Z_short_PsiR']),
  'short far positive':all(exact_hermitian_lower(cfg[k])>0
        for k in ['Z_short_PsiL','Z_short_PsiR']),
  'high charged junction lower >=1/8':all(exact_hermitian_lower(cfg[k])>=Fraction(1,8)
        for k in ['Z_junction_high_ell','Z_junction_high_e']),
  'all high junction norm <=1/4':all(exact_norm_upper(x)<=Fraction(1,4)
        for x in [cfg['Z_junction_high_ell'],cfg['Z_junction_high_e'],cfg['Z_neutral6'][:3,:3]]),
  'charged bridge norm <=1/8':exact_norm_upper(model.lambda_c)<=Fraction(1,8),
  'neutral high mass lower >=2/5':exact_hermitian_lower(model.mass_matrix_h())>=Fraction(2,5),
  'neutral cross constant norm <=3/25':max(exact_norm_upper(B0),exact_norm_upper(C0))<=Fraction(3,25),
  'neutral cross linear norm <=1/100':max(exact_norm_upper(B1),exact_norm_upper(C1))<=Fraction(1,100),
 }
 check('exact rational checks of actual loaded Card constants',all(exact_checks.values()),exact_checks)
 zr=Fraction.from_float(float(cfg['Z_neutral6'][0,3].real))
 zi=Fraction.from_float(float(cfg['Z_neutral6'][0,3].imag))
 mh=Fraction.from_float(float(cfg['M_neutral6'][0,0].real))
 rho_loaded=(zr*zr+zi*zi)/mh
 check('actual loaded q^2 coefficient is strictlypositive',Fraction(1,10000)<rho_loaded<Fraction(1,8000))
 P2=-C1@np.linalg.solve(model.mass_matrix_h(),B1)
 check('floating q^2 coefficient agrees with exact loaded rational norm',abs(norm(P2)-float(rho_loaded))<1e-14,norm(P2))
 engine_errors=[];rescaled_errors=[];response_bound_ratios=[];schur_bound_ratios=[];relative_rows=[]
 for s in [1.0,.125,.01,.0001]:
  conf=model.config_at(s);signed=model.mods['convention'].wentzell_signed(conf)
  for q in [.03,.7,2.0]:
   n,d=model.core.high_nd_ball(q,q,conf)
   pred=bd(s*q*model.short_coefficient(s*q,'L'),s*q*model.short_coefficient(s*q,'R'))
   engine_errors.append(norm(-np.linalg.solve(d.c,n.c)-pred))
   for theta in [0.0,.7,2.0]:
    raw=model.core.chart_free_x_ball(model.core.Box(q,q,theta,theta,0),conf).c
    scale=np.ones(24);scale[model.U]=1/math.sqrt(s);R=np.diag(scale)
    rescaled_errors.append(norm(R@raw@R-model.neutral_matrix(s,q,theta))/max(1,norm(R@raw@R)))
    nc,dc=model.lr.high_nd_ball(q,q,signed);nl,dl=model.lr.long_nd_ball(q,q,theta,theta,signed)
    z=np.zeros((6,6));i=np.eye(6)
    rawc=np.block([[nc.c,z,dc.c,z],[z,nl.c,z,dl.c],
      [q*bd(signed['Z_junction_high_ell'],signed['Z_junction_high_e']),bd(signed['lambda_ell'],signed['lambda_e']),i,z],
      [bd(signed['lambda_ell'],signed['lambda_e']).conj().T,q*bd(signed['Z_junction_long_ell'],signed['Z_junction_long_e']),z,i]])
    rows=np.ones(24);rows[:6]=1/math.sqrt(s);rows[12:18]=1/math.sqrt(s)
    cols=np.ones(24);cols[:6]=1/math.sqrt(s);cols[12:18]=math.sqrt(s)
    canon=np.diag(rows)@rawc@np.diag(cols)
    rescaled_errors.append(norm(canon-model.charged_matrix(s,q,theta))/max(1,norm(canon)))
   if s*q<=.1:
    for ch in ['L','R']:
     err=norm(model.short_coefficient(s*q,ch)-model.short_coefficient(0,ch))
     response_bound_ratios.append(err/(.6*(s*q)**2))
    ec=norm(model.sigma_charged(s,q)-model.sigma_charged(0,q))
    en=norm(model.sigma_neutral(s,q)-model.sigma_neutral(0,q))
    bc=9/32*s*s*q;bn=bc+5*s*(.12+.01*q)**2
    schur_bound_ratios.append(dict(s=s,q=q,charged_error=ec,charged_bound=bc,neutral_error=en,neutral_bound=bn))
 check('exactshortfamily identity matches frozenv2',max(engine_errors)<1e-11,max(engine_errors))
 check('theta-blindrescaled matrices match frozen engines',max(rescaled_errors)<2e-11,max(rescaled_errors))
 check('samplevalidation of analytic short Taylor bound',max(response_bound_ratios)<1,max(response_bound_ratios))
 check('samplevalidation of provedSchur error bounds',all(x['charged_error']<=x['charged_bound'] and x['neutral_error']<=x['neutral_bound'] for x in schur_bound_ratios))
 for q,theta in [(.1,.7),(1,.7),(3,2.0)]:
  for sector in ['charged','neutral']:
   limit=model.relative(sector,0,q,theta)
   seq=[dict(s=s,R=model.relative(sector,s,q,theta)) for s in [.1,.01,.001,.0001]]
   relative_rows.append(dict(q=q,theta=theta,sector=sector,actual_limit=limit,finite_s=seq))
 # Explicit first-order neutral coefficient, not a fitted derivative.
 first_order=[]
 for q in [.1,1,4]:
  B,C=model.neutral_mass_cross(q);pred=-C@np.linalg.solve(model.mass_matrix_h(),B)
  s=1e-5;observed=(model.sigma_neutral(s,q)-model.sigma_neutral(0,q))/s
  error=norm(observed-pred)
  first_order.append(dict(q=q,coefficient_norm=norm(pred),validation_error=error))
 check('analytic neutral first coefficient validates independently',max(x['validation_error'] for x in first_order)<1e-5)
 origin=[]
 for sector in ['charged','neutral']:
  fn=model.charged_matrix if sector=='charged' else model.neutral_matrix
  for s in [1,.1,0]:
   singular=np.linalg.svd(fn(s,0,0),compute_uv=False)
   origin.append(dict(sector=sector,s=s,numerical_nullity=int(sum(singular<1e-10)),singular_values=singular.tolist()))
 integrated_bounds=[integrated_error_bound(s) for s in [1e-4,1e-6,1e-8,1e-10,1e-12]]
 check('integrated uniform-angle error bound premises',all(x['premises_satisfied'] for x in integrated_bounds))
 # q=0 is checked as a structural diagnostic; no global determinant priming
 # or uniform integrated limit is claimed by this finite singular-value test.
 result=dict(analytical_status='ACTUAL RESPONSE LIMIT AND MOVING_WINDOW SCHUR BOUNDS DERIVED',
  integrated_limit_status='LEPTON UNIFORM_ANGLE LIMIT DERIVED WITH COMPANION CONTINUOUS_DETERMINANT_PROOF; OTHER_SECTORS_AND_ANGULAR_DERIVATIVES_OPEN',checks=checks,
  actual_response_coefficients=dict(AL_real=model.AL.real.tolist(),AL_imag=model.AL.imag.tolist(),AR_real=model.AR.real.tolist(),AR_imag=model.AR.imag.tolist()),
  schur_bound_validation=schur_bound_ratios,neutral_first_order_validation=first_order,
  determinant_limit_examples=relative_rows,origin_diagnostics=origin,
  integrated_uniform_error_bound_examples=integrated_bounds,
  quantitative_theorem=dict(domain='s>0,q>0,sq<=1/10',
   short_bound='||Wh(s,q)/(sq)-A||<=3/5 (sq)^2',
   charged='||Sigma_c(s,q)-Sigma_c(0,q)||<=9/32 s^2 q',
   neutral='||Sigma_N(s,q)-Sigma_N(0,q)||<=9/32 s^2 q+5s(3/25+q/100)^2',
   proposed_alpha1_a1_status='FALSE_ON_EXPANDING_LOG_WINDOW: exact loaded q^2 coefficient norm>1/10000; nominal decimal9/80000',
   valid_alpha1_a2_status='PROVED_ON_sq<=1/10'),
  exact_loaded_neutral_quadratic_norm=dict(numerator=rho_loaded.numerator,denominator=rho_loaded.denominator,
    value=float(rho_loaded),intended_decimal_model='9/80000',strict_rational_lower='1/10000'),
  scope='Exact formulas and analytic majorants define the limit; samples validateimplementation only. FrozenCard/engines and canonical records unmodified.',
  integrated_proof_dependency={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest()
      for name in ['CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md']},
  hashes={v:hashlib.sha256((HERE/v).read_bytes()).hexdigest() for v in FILES.values()})
 path=HERE/(PFX+'.json');path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(checks=[x for x in checks],result_path=str(path),origin=[{k:v for k,v in x.items() if k!='singular_values'} for x in origin]),indent=2))
 if not all(x['ok'] for x in checks):raise SystemExit(1)


if __name__=='__main__':main()
