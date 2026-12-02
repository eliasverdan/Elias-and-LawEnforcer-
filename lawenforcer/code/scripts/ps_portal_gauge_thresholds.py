"""Actual-mass finite gauge thresholds for PS -> SM, arXiv:1302.3401 (21)-(24)."""
from ps_portal_running import *
from scipy.optimize import root
follow=json.loads((O/'ps_portal_followup.json').read_text());selected=follow['selected'];delta=selected['delta'];ms=1e4;atms=SM.sol(np.log(ms))
# Three unbroken generators, normalized as usual in the SM, not GUT-normalized Y.
bl=np.diag([1/6,1/6,1/6,-1/2]);r3=np.diag([.5,-.5]);FY=np.zeros((16,16),complex);FY[:8,:8]=np.kron(bl,np.eye(2));FY[8:,8:]=-np.kron(bl,np.eye(2))-np.kron(np.eye(4),r3)
FG=np.array([FT[12],FT[17],FY]);COEF=np.einsum('aij,bij->ab',FG.conj(),FT).real/2
SG=np.einsum('ab,bij->aij',COEF,ST);RG=np.array([np.block([[-t.imag,-t.real],[t.real,-t.imag]]) for t in SG]);TS2=np.array([-r@r for r in RG])
AD=np.array([np.einsum('aij,bij->ab',FT.conj(),np.array([f@t-t@f for t in FT]))/2 for f in FG]);TV2=AD@AD

def eft_at(w):
 ini=np.r_[atms[:4],atms[4]+delta,atms[5],np.log(ms*ms/(4*w*w)),np.sqrt(delta)]
 sol=integrate(beta_eft,ini,ms,w);assert sol.success;return sol.y[:,-1]

def thresholds(state):
 l=state[6:22];m=state[22:];vv,hh=Q.evaluate(HUNIT,True);m2=np.einsum('i,ijk->jk',l,hh)+np.diag(np.r_[np.repeat(m,[4,30,6]),np.repeat(m,[4,30,6])]);es,us=eigh(m2);ix=es>1e-8;ws=np.einsum('ai,kab,bi->ki',us,TS2,us)[:,ix].real
 tz=ST@HUNIT;weights=state[:3][GROUP];mv=2*(tz.conj()@tz.T).real*weights[:,None]*weights[None,:];ev,uv=eigh(mv);iv=ev>1e-8;wv=np.einsum('ai,kab,bi->ki',uv.conj(),TV2,uv)[:,iv].real
 comm=max(np.max(abs(t@m2-m2@t)) for t in RG);commv=max(np.max(abs(t@mv-mv@t)) for t in AD);assert max(comm,commv)<1e-9
 sums=np.array([ws.sum(axis=1),wv.sum(axis=1)]);assert np.max(abs(sums[0]-[19,1,149/3]))<1e-9;assert np.max(abs(sums[1]-[1,0,14/3]))<1e-9
 slope=ws.sum(axis=1)/6-3.5*wv.sum(axis=1);high=np.array([T['bg'][0],T['bg'][1],T['bg'][2]+2*T['bg'][0]/3]);low=B_SM[[2,1,0]];res=np.max(abs(slope-(high-low)));assert res<1e-9
 shifts=(21*wv@(.5*np.log(ev[iv]))-ws@(.5*np.log(es[ix]))-wv.sum(axis=1))/(48*np.pi**2)
 return shifts,dict(scalar_masses_over_w=np.sqrt(es[ix]),scalar_weights=ws,vector_masses_over_w=np.sqrt(ev[iv]),vector_weights=wv,traces=sums,commutator_scalar=comm,commutator_vector=commv,log_slope_residual=res)

cache={}
def equations(par):
 x,y,ig=par;w=MZ*np.exp(x);invg=ig+2*T['bg']*y/LOOP
 if min(invg)<=0:raise RuntimeError('Non-positive inverse gauge coupling')
 gg=1/np.sqrt(invg);eft=eft_at(w);a=eft[4];b=np.exp(eft[6]);c=eft[7]*np.sqrt(b);state=ps_boundary(w,eft,a,b,c);state[:3]=gg
 shift,info=thresholds(state);pred=np.array([invg[0],invg[1],invg[2]+2*invg[0]/3])+shift;target=1/gauge(w)[[2,1,0]]**2
 cache.update(w=w,cutoff=w*np.exp(y),g_unified=1/np.sqrt(ig),PS_couplings_at_w=gg,finite_inverse_coupling_shifts=shift,thresholds=info,eft=eft)
 return pred-target
old=follow['gauge_unification'];start=np.array([np.log(old['w']/MZ),np.log(old['cutoff']/old['w']),1/old['g_unified']**2]);sol=root(equations,start,tol=1e-10);res=equations(sol.x);assert sol.success and max(abs(res))<1e-9
z=cache.pop('eft');w=cache['w'];nu=z[3]**2*V*V/(2*.8*w)*1e9*np.exp(-z[5]);required=.8*nu/.05
cache.update(residual=res,neutrino_eV_fD_point8=nu,fD_required=required,perturbative=bool(required<np.sqrt(4*np.pi)),scalar_delta=delta)
save('ps_portal_gauge_thresholds.json',cache)
print('E1 heavy scalar/vector traces',cache['thresholds']['traces'],'log slope residual',cache['thresholds']['log_slope_residual'],flush=True)
print('E2 finite thresholds: w',w,'cutoff',cache['cutoff'],'gU',cache['g_unified'],'PS couplings',cache['PS_couplings_at_w'],flush=True)
print('E2 inverse-coupling shifts SU3,SU2,Y',cache['finite_inverse_coupling_shifts'],'equation residual',max(abs(res)),flush=True)
print('E2 neutrino fD=.8:',nu,'eV; required fD:',required,'perturbative:',cache['perturbative'],flush=True)
print('Finite gauge matching completed for this spectrum. No finite scalar/Yukawa or pole matching is claimed.',flush=True)
