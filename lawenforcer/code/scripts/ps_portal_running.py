"""One-loop full-PS trajectories, honest tree matching and hierarchy diagnostics."""
from ps_portal_model import *
from ps_portal_beta import monomial
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from fractions import Fraction
LOOP=16*np.pi**2;V=246.22;LOW=172.6;MZ=91.1876
B_SM=np.array([41/6,-19/6,-7.]);GZ=np.sqrt(4*np.pi*np.array([1/(127.951*(1-.23121)),1/(127.951*.23121),.118]))
T=dict(np.load(O/'ps_portal_beta_tensors.npz'));Q=Quartics();DATA=dict(scope=__doc__,cases=[])

def gauge(mu):return 1/np.sqrt(1/GZ**2-2*B_SM*np.log(mu/MZ)/LOOP)
def low_input():
 g=gauge(LOW);alpha=g[2]**2/(4*np.pi);y=172.6*np.sqrt(2)/V/(1+4*alpha/(3*np.pi));return np.r_[g,y,125.2**2/(2*V*V),0.]
def beta_sm(t,z):
 gy,g2,g3,y,h,logK=z
 return np.r_[B_SM*np.array([gy,g2,g3])**3,y*(4.5*y*y-17/12*gy*gy-9/4*g2*g2-8*g3*g3),24*h*h+(12*y*y-3*gy*gy-9*g2*g2)*h-6*y**4+3/8*(gy**4+2*gy*gy*g2*g2+3*g2**4),4*h-3*g2*g2+6*y*y]/LOOP

def beta_eft(t,z):
 # State gy,g2,g3,y,h,logK,log(b),r=c/sqrt(b). Avoid loss of tiny b,c.
 out=beta_sm(t,z[:6]);gy,g2,g3,y,h,lk,lb,r=z;b=np.exp(lb);c=r*np.sqrt(b)
 out[4]+=2*c*c/LOOP
 return np.r_[out,(8*r*r+18*b)/LOOP,r*(6*y*y-(3*gy*gy+9*g2*g2)/2+12*h-3*b+8*c-4*r*r)/LOOP]

def integrate(fn,z,lo,hi,method='DOP853',events=None):
 return solve_ivp(fn,(np.log(lo),np.log(hi)),z,method=method,rtol=2e-11,atol=2e-13,dense_output=True,max_step=.12,events=events)
SM=integrate(beta_sm,low_input(),LOW,1e17)

def beta_ps(t,z):
 g=z[:3];y=z[3:6];l=z[6:22];m=z[22:25];gamma=T['gamma_y']@(y*y)-3*T['casimirs']@(g*g)
 bl=np.einsum('ijk,j,k->i',T['scalar'],l,l)+l*(T['field_counts']@gamma)+T['gauge']@monomial(g*g,T['P2'])+T['fermion']@monomial(y,T['P4'])
 by=T['yukawa']@monomial(y,T['P3'])+np.einsum('ijk,j,k->i',T['yukawa_gauge'],y,g*g)
 bm=np.einsum('ijk,j,k->i',T['mass'],l,m)+2*gamma*m
 return np.r_[T['bg']*g**3,by,bl,bm]/LOOP

def pole_event(t,z):return 4*np.pi-max(abs(z[:22]))
pole_event.terminal=True;pole_event.direction=-1

def candidate_map():
 rng=np.random.default_rng(88213);zz=random_fields(rng,110);vv=np.array([Q.evaluate(z) for z in zz]);basis=[]
 for j in range(5):
  coeff=np.zeros(5);coeff[j]=1;vals=np.array([candidate(z,*coeff) for z in zz]);cc=np.linalg.lstsq(vv,vals,rcond=None)[0];cc=np.array([float(Fraction(float(v)).limit_denominator(10000)) if abs(v)>1e-12 else 0 for v in cc]);assert np.max(abs(vv@cc-vals))<1e-9;basis.append(cc)
 mat=np.array(basis).T
 # Rank-one Delta quartic is l4=b exactly, not a cancellation of O(k) coefficients.
 assert np.array_equal(mat[4],np.array([0,1,0,0,0]))
 save('ps_portal_candidate_map.json',dict(names=Q.names,columns=['a','b','c','k','d'],matrix=mat));return mat
CMAP=candidate_map()

HUNIT=np.zeros(40,complex);HUNIT[4:]=np.einsum('ijk,jk->i',HB,np.eye(8)[6:7].T@np.eye(8)[6:7])
PUNIT=np.zeros(40,complex);PUNIT[0]=1
VPH=Q.evaluate(PUNIT);VH=Q.evaluate(HUNIT);VMIX=(Q.evaluate(PUNIT+HUNIT)-VPH-VH)/2

def radial(l):return np.array([VPH@l,VH@l,VMIX@l])
def ps_boundary(w,eft,a,b,c):
 gy,gL,g4=eft[:3];gR=1/np.sqrt(1/gy**2-2/(3*g4**2));y=eft[3];l=CMAP@np.array([a,b,c,.1,.2]);ff=(V/np.sqrt(2)/w)**2
 m=np.array([-2*a*ff-2*c,-2*b-2*c*ff,-2*b-2*c*ff+.2])
 return np.r_[g4,gL,gR,y,.8,.8,l,m]

def heavy_spectrum(state,r=1.):
 l=state[6:22];m=state[22:];z=HUNIT*r;vv,hh=Q.evaluate(z,True);mass=np.einsum('i,ijk->jk',l,hh)+np.diag(np.r_[np.repeat(m,[4,30,6]),np.repeat(m,[4,30,6])]);ev=np.linalg.eigvalsh(mass)
 tz=ST@z;weights=state[:3][GROUP];mv=2*(tz.conj()@tz.T).real*weights[:,None]*weights[None,:];gev=np.linalg.eigvalsh(mv)
 return ev,gev

def cw(state,r):
 ev,gev=heavy_spectrum(state,r);ev=ev[ev>1e-8];gev=gev[gev>1e-8];mn=state[4]**2*r*r
 return (sum(ev**2*(np.log(ev)-1.5))+3*sum(gev**2*(np.log(gev)-5/6))-2*mn**2*(np.log(mn)-1.5))/(64*np.pi**2)

def cw_curvature(state):
 rows=[]
 for step in (.02,.01,.005,.0025):
  u=np.arange(-3,4)*step;vals=np.array([cw(state,1+x) for x in u]);cc=np.polynomial.polynomial.polyfit(u/step,vals,6);d1=cc[1]/step;d2=2*cc[2]/step**2;rows.append(dict(step=step,curvature=(d2-d1)/2,values=vals))
 return rows

def run_ps(tag,w,initial):
 hi=1e16;sol=integrate(beta_ps,initial,w,hi,events=pole_event);other=integrate(beta_ps,initial,w,np.exp(sol.t[-1]),method='RK45');err=np.max(abs(sol.y[:,-1]-other.y[:,-1]));assert err<1e-7
 tt=np.linspace(sol.t[0],sol.t[-1],201);traj=sol.sol(tt);expected=1/np.sqrt(1/initial[:3]**2-2*T['bg']*(sol.t[-1]-sol.t[0])/LOOP);ge=np.max(abs(expected-traj[:3,-1]));assert ge<1e-7
 rng=np.random.default_rng(6655);zz=random_fields(rng,300)
 # Unit-normalized generic and boundary field directions; not a positivity proof.
 zz/=np.linalg.norm(zz,axis=1)[:,None];zz=np.r_[zz,HUNIT[None,:],PUNIT[None,:]];vv=np.array([Q.evaluate(z) for z in zz]);pot=vv@traj[6:22];rads=np.array([radial(ll) for ll in traj[6:22].T]);schur=rads[:,0]-rads[:,2]**2/rads[:,1]
 endpoint=traj[:,-1];beta0=beta_ps(np.log(w),initial);np.savez(O/('ps_portal_'+tag+'_trajectory.npz'),log_mu=tt,couplings=traj,radial=rads,schur=schur,sampled_potential=pot)
 ev,gv=heavy_spectrum(initial);positive=ev[ev>1e-8];gpositive=gv[gv>1e-8]
 return dict(start=w,end=float(np.exp(sol.t[-1])),reached_cutoff=bool(sol.status==0 and sol.success),max_dimensionless=float(np.max(abs(traj[:22]))),solver_difference=float(err),analytic_gauge_error=float(ge),endpoint=endpoint,initial=initial,min_sampled_quartic=float(pot.min()),minimum_sampled_schur=float(schur.min()),radial_at_start=rads[0],radial_at_end=rads[-1],gauge_relative_spread=float(np.ptp(endpoint[:3])/np.mean(endpoint[:3])),scalar_heavy_mass_ratios=np.sqrt(positive),gauge_heavy_mass_ratios=np.sqrt(gpositive),beta_radial_start=np.array([VPH@beta0[6:22],VH@beta0[6:22],VMIX@beta0[6:22]]))

def main():
 low=low_input();zero=brentq(lambda t:SM.sol(t)[4],np.log(LOW),np.log(1e17));print('C1 SM quartic zero scale',np.exp(zero),'low y',low[3],flush=True);DATA['SM_zero_GeV']=np.exp(zero);DATA['low_inputs']=low
 # Common threshold cases: kappa(low)=y(w)^2/(fD*w)*exp[-integral gamma_kappa].
 def nu_common(w):
  z=SM.sol(np.log(w));return z[3]**2*V*V/(2*.8*w)*1e9*np.exp(-z[5])
 wfit=np.exp(brentq(lambda t:np.log(nu_common(np.exp(t))/.05),np.log(1e10),np.log(1e16)))
 for tag,w in [('common_low',1e6),('common_neutrino',wfit)]:
  eft=SM.sol(np.log(w));b=.2;c=.15;a=eft[4]+c*c/b;state=ps_boundary(w,eft,a,b,c);result=run_ps(tag,w,state);det=a*b-c*c
  row=dict(tag=tag,w=w,Higgs_proxy=125.2,top_QCD_proxy=172.6,neutrino_eV=nu_common(w),a=a,b=b,c=c,determinant=det,lambda_SM=eft[4],global_tree_sufficient=bool(a>0 and b>0 and det>0),PS=result)
  DATA['cases'].append(row);save('ps_portal_running.json',DATA);print('C1',tag,'w',w,'mnu',nu_common(w),'lambda_SM',eft[4],'det',det,'PS endpoint',result['end'],flush=True)
 # Low real-singlet threshold followed by high PS threshold.
 ms=1e4;delta=.08;atms=SM.sol(np.log(ms))
 def split(w,method='DOP853'):
  lb=np.log(ms*ms/(4*w*w));init=np.r_[atms[:4],atms[4]+delta,atms[5],lb,np.sqrt(delta)];sol=integrate(beta_eft,init,ms,w,method=method);assert sol.success
  z=sol.y[:,-1];nu=z[3]**2*V*V/(2*.8*w)*1e9*np.exp(-z[5]);return sol,nu
 ws=np.exp(brentq(lambda t:np.log(split(np.exp(t))[1]/.05),np.log(1e10),np.log(1e16)))
 sol,nu=split(ws);z=sol.y[:,-1];b=np.exp(z[6]);c=z[7]*np.sqrt(b);a=z[4];state=ps_boundary(ws,z,a,b,c);result=run_ps('split',ws,state);other=split(ws,'RK45')[0];err=np.max(abs(sol.y[:,-1]-other.y[:,-1]));assert err<1e-7
 samples=sol.sol(np.linspace(sol.t[0],sol.t[-1],301));lam=samples[4]-samples[7]**2
 det=a*b-c*c;cc=cw_curvature(state);correction=cc[-1]['curvature'];hierarchy=abs(correction)/(4*b)
 # beta l4 is an independent scale-dependence diagnostic of a tiny radial quartic.
 beta_b=result['beta_radial_start'][1]
 row=dict(tag='split',Ms=ms,w=ws,MN=.8*ws,Higgs_proxy=125.2,top_QCD_proxy=172.6,neutrino_eV=nu,a=a,b=b,c=c,delta_at_Ms=delta,delta_at_PS=c*c/b,determinant=det,lambda_effective_at_PS=a-c*c/b,global_tree_sufficient=bool(a>0 and det>0),EFT_solver_difference=float(err),EFT_min_lambda_h=float(samples[4].min()),EFT_min_formal_schur=float(lam.min()),EFT_Ms_lambda_SM=float(atms[4]),PS=result,CW_radial_curvature_checks=cc,CW_delta_ms_squared_over_w_squared=correction,tree_ms_squared_over_w_squared=4*b,CW_to_tree_ratio=hierarchy,beta_b_to_b=abs(beta_b/b),small_hierarchy_stable_without_retuning=bool(hierarchy<1))
 DATA['cases'].append(row);save('ps_portal_running.json',DATA);np.savez(O/'ps_portal_split_eft_trajectory.npz',log_mu=np.linspace(sol.t[0],sol.t[-1],301),couplings=samples,formal_schur=lam)
 print('C2 split w',ws,'a,b,c',a,b,c,'neutrino',nu,'det',det,'delta atPS',c*c/b,flush=True)
 print('C2 split PS to',result['end'],'quartic sample min',result['min_sampled_quartic'],'schur min',result['minimum_sampled_schur'],'gauge spread',result['gauge_relative_spread'],flush=True)
 print('C4 split heavy-loop radial curvature / w^2',correction,'tree',4*b,'ratio',hierarchy,'beta_b/b',abs(beta_b/b),flush=True)
 print('C4 derivative convergence',[(r['step'],r['curvature']) for r in cc],flush=True)
 print('All mass fits are fitted proxies; flavour incomplete. Tree matching plus one-loop running; finite PS matching remains uncompleted. Hierarchy diagnosis is not a universal no-go.',flush=True)
if __name__=='__main__':main()
