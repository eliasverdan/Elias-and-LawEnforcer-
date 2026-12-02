"""Preregistered stronger portal scan and full-spectrum gauge-unification check."""
from ps_portal_running import *
R=dict(trials=[]);ms=1e4;atms=SM.sol(np.log(ms))
def split(w,delta):
 ini=np.r_[atms[:4],atms[4]+delta,atms[5],np.log(ms*ms/(4*w*w)),np.sqrt(delta)]
 sol=integrate(beta_eft,ini,ms,w)
 if not sol.success:raise RuntimeError("EFT integration failed: "+sol.message+"; last mu="+str(np.exp(sol.t[-1]))+"; max |h,r|="+str(max(abs(sol.y[[4,7],-1]))))
 z=sol.y[:,-1];nu=z[3]**2*V*V/(2*.8*w)*1e9*np.exp(-z[5]);return sol,nu
selected=None
for delta in (.10,.12,.15,.18,.20,.25):
 try:
  w=np.exp(brentq(lambda t:np.log(split(np.exp(t),delta)[1]/.05),np.log(1e10),np.log(1e16)))
  sol,nu=split(w,delta);z=sol.y[:,-1];a=z[4];b=np.exp(z[6]);c=z[7]*np.sqrt(b);schur=a-c*c/b;samples=sol.sol(np.linspace(sol.t[0],sol.t[-1],301));maxeft=float(np.max(abs(samples[[0,1,2,3,4,7]])))
  row=dict(delta=delta,w=w,a=a,b=b,c=c,schur=schur,neutrino=nu,max_EFT_dimensionless=maxeft,qualifies=bool(schur>0 and maxeft<1))
  print('D1',row,flush=True)
  if selected is None and row['qualifies']:selected=row.copy()
 except Exception as exc:
  row=dict(delta=delta,error=str(exc),qualifies=False);print('D1 failed trial',row,flush=True)
 R['trials'].append(row);save('ps_portal_followup.json',R)
if selected:
 w=selected['w'];delta=selected['delta'];sol,nu=split(w,delta);z=sol.y[:,-1];state=ps_boundary(w,z,selected['a'],selected['b'],selected['c']);ps=run_ps('strong_portal',w,state);cc=cw_curvature(state);ratio=abs(cc[-1]['curvature'])/(4*selected['b']);selected.update(PS=ps,CW=cc,CW_to_tree_ratio=ratio,global_tree_sufficient=True)
 samples=sol.sol(np.linspace(sol.t[0],sol.t[-1],301));np.savez(O/'ps_portal_strong_eft_trajectory.npz',log_mu=np.linspace(sol.t[0],sol.t[-1],301),couplings=samples,formal_schur=samples[4]-samples[7]**2)
 print('D1 selected delta',delta,'w',w,'fullPS reached',ps['end'],'min_schur',ps['minimum_sampled_schur'],'loop/tree',ratio,flush=True)
R['selected']=selected;save('ps_portal_followup.json',R)
# Inverse couplings are affine in x=log(w/MZ), y=log(Lambda/w).
inv=1/GZ**2
I=np.array([inv[2],inv[1],inv[0]-2*inv[2]/3])
bs=np.array([B_SM[2],B_SM[1],B_SM[0]-2*B_SM[2]/3]);bp=T['bg']
mat=np.array([[bs[0]-bs[1],bp[0]-bp[1]],[bs[2]-bs[1],bp[2]-bp[1]]])
rhs=LOOP/2*np.array([I[0]-I[1],I[2]-I[1]])
x,y=np.linalg.solve(mat,rhs);w=MZ*np.exp(x);cut=w*np.exp(y);unif=1/np.sqrt(I-2*(bs*x+bp*y)/LOOP);assert w>MZ and cut>w and np.ptp(unif)<1e-10
delta=selected['delta'] if selected else .15;sol,nu=split(w,delta);z=sol.y[:,-1];required=.8*nu/.05
rr=dict(w=w,cutoff=cut,g_unified=float(unif.mean()),gauge_residual=float(np.ptp(unif)),delta=delta,neutrino_eV_fD_point8=nu,fD_required=required,perturbative_bound=np.sqrt(4*np.pi),perturbative=bool(required<np.sqrt(4*np.pi)),nu_at_perturbative_bound=nu*.8/np.sqrt(4*np.pi),MN_required=required*w)
R['gauge_unification']=rr;save('ps_portal_followup.json',R);print('D2 gauge unification plus neutrino',rr,flush=True)
print('D2 no full RG run is certified for nonperturbative required fD.',flush=True)

