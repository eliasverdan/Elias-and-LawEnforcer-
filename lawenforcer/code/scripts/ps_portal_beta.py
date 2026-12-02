"""Derive full one-loop PS equations by overdetermined invariant projection.
General real-scalar/Weyl equations: hep-ph/0211440 (22),(30),(33),(38).
16pi^2 beta_V4 = .5 Tr(H4^2) - Tr[(Mdag M)^2] +1.5 Tr[(MV^2)^2]
 + sum_a gamma_a x_a partial_a V4, gamma=ReTr(Ydag_a Y_b)-3 sum g^2 C(S).
The formula includes the complete field spectrum, not SM singlet substitutions.
"""
from ps_portal_model import *
import itertools

def powers(degree,n=3):
 return [q for q in itertools.product(range(degree+1),repeat=n) if sum(q)==degree]
P3=powers(3);P4=powers(4);P2=powers(2)
def monomial(y,ps):return np.array([np.prod(np.asarray(y)**p) for p in ps])

def universal_yukawa(Y,CFs=None,gs=None):
 yd=Y.conj().transpose(0,2,1);y2=np.sum(yd@Y,axis=0)
 gamma=np.einsum('aij,bij->ab',Y.conj(),Y).real
 ans=.5*(y2.T@Y+Y@y2)+2*np.einsum('iklj,akl->aij',np.einsum('bik,blj->iklj',Y,Y,optimize=True),yd,optimize=True)+np.einsum('ab,bij->aij',gamma,Y)
 if CFs is not None:
  cg=np.einsum('i,ijk->jk',np.asarray(gs)**2,CFs);ans-=3*(cg.T@Y+Y@cg)
 return ans

def controls():
 # Single Majorana real scalar. Four-field O(4) scalar and SM top matrix.
 yy=np.ones((1,1,1),complex);assert abs(universal_yukawa(yy)[0,0,0]-4)<1e-12
 # O(N): V=lambda (x.x)^2/4, 16pi^2 beta_lambda=2(N+8)lambda^2.
 rr=[]
 for n in (1,4,7):
  x=np.arange(1,n+1,dtype=float);x/=np.linalg.norm(x);lam=.31;H=lam*(np.eye(n)+2*np.outer(x,x));res=.5*np.trace(H@H)/(.25)-2*(n+8)*lam*lam;rr.append(float(res))
 ys=np.zeros((4,9,9),complex)
 for i in range(2):
  for c in range(3):ys[i,2*c+i,6+c]=ys[i,6+c,2*c+i]=1/np.sqrt(2)
  ys[i+2]=1j*ys[i]
 gy,g2,g3=.36,.64,1.1;gg=np.array([gy,g2,g3]);cf=np.array([np.diag([1/36]*6+[4/9]*3),np.diag([3/4]*6+[0]*3),np.eye(9)*4/3])
 beta=universal_yukawa(ys,cf,gg);expected=(4.5-17/12*gy*gy-9/4*g2*g2-8*g3*g3)*ys
 yr=float(np.max(abs(beta-expected)));gam=np.einsum('aij,bij->ab',ys.conj(),ys).real;gr=float(np.max(abs(gam-3*np.eye(4))))
 z=np.array([.3+.4j,.8-.2j]);p=np.vdot(z,z).real;T=np.r_[np.eye(2)[None,:,:]/2,sun(2)];weights=np.r_[gy,[g2]*3];tz=T@z;mv=2*(tz.conj()@tz.T).real*weights[:,None]*weights[None,:];source=1.5*np.trace(mv@mv)/p**2
 gauge_expected=3/8*(gy**4+2*gy**2*g2**2+3*g2**4);vr=abs(source-gauge_expected)
 xx=np.r_[z.real,z.imag]*np.sqrt(2);mm=np.einsum('a,aij->ij',xx,ys);fr=abs(-np.trace((mm.conj().T@mm)@(mm.conj().T@mm)).real/p**2+6)
 assert max(abs(np.array(rr)))<1e-12 and max(yr,gr,vr,fr)<1e-9
 out=dict(Majorana_beta_f_coefficient=4,Majorana_beta_lambda_coefficients=[18,4,-4],ON_residuals=rr,SM_top_residual=yr,SM_gamma_residual=gr,SM_gauge_quartic_residual=vr,SM_fermion_quartic_residual=fr)
 print('B2 independent SM / O(N) / real-Majorana controls',out,flush=True)
 return out

def main():
 check=controls();q=Quartics();rng=np.random.default_rng(212121);zz=random_fields(rng,160);VV=[];SS=[];GS=[];FS=[];MS=[]
 dims=[np.r_[np.ones(4),np.zeros(36)],np.r_[np.zeros(4),np.ones(30),np.zeros(6)],np.r_[np.zeros(34),np.ones(6)]]
 md=np.array([np.r_[z,z] for z in dims]);qq=[]
 for n,z in enumerate(zz):
  v,h=q.evaluate(z,True);VV.append(v);SS.append(.5*np.einsum('iab,jab->ij',h,h))
  tz=ST@z;mv=2*(tz.conj()@tz.T).real
  gauge=[]
  for power in P2:
   ix=np.flatnonzero(power)
   if len(ix)==1:
    block=mv[np.ix_(GROUP==ix[0],GROUP==ix[0])];gauge.append(1.5*np.sum(block*block))
   else:
    block=mv[np.ix_(GROUP==ix[0],GROUP==ix[1])];gauge.append(3*np.sum(block*block))
  GS.append(gauge)
  x=np.r_[z.real,z.imag]*np.sqrt(2);M=np.einsum('a,uaij->uij',x,YBASE);J=M.conj().transpose(0,2,1)[:,None]@M[None,:];poly=-np.einsum('abij,cdji->abcd',J,J).real
  ferm=np.zeros(len(P4))
  for inds in itertools.product(range(3),repeat=4):ferm[P4.index(tuple(inds.count(i) for i in range(3)))]+=poly[inds]
  FS.append(ferm);MS.append(np.einsum('iaa,ja->ij',h,md));qq.append([sum(abs(z)**2*dim) for dim in dims])
  if n%40==0:print('B1 full-field beta sample',n,'of',len(zz),flush=True)
 VV=np.array(VV);SS=np.array(SS);GS=np.array(GS);FS=np.array(FS);MS=np.array(MS);qq=np.array(qq)
 train=100
 def project(A,space=VV):
  shape=A.shape[1:];flat=A.reshape(len(A),-1);coef=np.linalg.lstsq(space[:train],flat[:train],rcond=None)[0];res=float(np.max(abs(space[train:]@coef-flat[train:]))/max(1,np.max(abs(flat[train:]))));return coef.reshape((space.shape[1],)+shape),res
 bs,sr=project(SS);bg,gr=project(GS);bf,fr=project(FS);bm,mr=project(MS,qq)
 print('B1 independent closure relative residuals scalar/gauge/fermion/mass',sr,gr,fr,mr,flush=True)
 assert max(sr,gr,fr,mr)<1e-8
 ygram=np.einsum('uaij,vaij->uv',YBASE.conj(),YBASE).real;yc=[];ym=[];yres=0
 for j in range(25):
  y=rng.uniform(-1.1,1.1,3);YY=np.einsum('u,uaij->aij',y,YBASE);BB=universal_yukawa(YY);cc=np.linalg.solve(ygram,np.einsum('uaij,aij->u',YBASE.conj(),BB).real);diff=BB-np.einsum('u,uaij->aij',cc,YBASE);yres=max(yres,float(np.max(abs(diff))));yc.append(cc);ym.append(monomial(y,P3))
 by=np.linalg.lstsq(ym,yc,rcond=None)[0].T;yfit=float(np.max(abs(np.array(ym)@by.T-yc)))
 by_g=np.zeros((3,3,3));ygres=0
 for i in range(3):
  for j in range(3):
   BB=-3*(CF[j].T@YBASE[i]+YBASE[i]@CF[j]);cc=np.linalg.solve(ygram,np.einsum('uaij,aij->u',YBASE.conj(),BB).real);by_g[:,i,j]=cc;ygres=max(ygres,float(np.max(abs(BB-np.einsum('u,uaij->aij',cc,YBASE)))))
 print('B1 Yukawa closure/source-fit/gauge residuals',yres,yfit,ygres,flush=True);assert max(yres,yfit,ygres)<1e-8
 gam_y=np.zeros((3,3))
 for u in range(3):
  ga=np.einsum('aij,bij->ab',YBASE[u].conj(),YBASE[u]).real
  for i,inds in enumerate((np.arange(4),np.arange(4,34),np.arange(34,40))):
   inds=np.r_[inds,inds+40];gam_y[i,u]=np.mean(np.diag(ga)[inds])
  predicted=np.diag(np.r_[np.repeat(gam_y[:,u],[4,30,6]),np.repeat(gam_y[:,u],[4,30,6])]);assert np.max(abs(ga-predicted))<1e-12
 cas=np.array([[0,.75,.75],[4.5,0,2],[2.5,0,0]])
 for i,inds in enumerate((np.arange(4),np.arange(4,34),np.arange(34,40))):
  assert np.max(abs(CS[:,inds[:,None],inds]-cas[i,:,None,None]*np.eye(len(inds))))<1e-12
 gauge_coeff=np.array([-22/3,-3,11/3])
 np.savez(O/'ps_portal_beta_tensors.npz',scalar=bs,gauge=bg,fermion=bf,mass=bm,yukawa=by,yukawa_gauge=by_g,gamma_y=gam_y,casimirs=cas,bg=gauge_coeff,P2=P2,P3=P3,P4=P4,field_counts=q.counts)
 save('ps_portal_beta_checks.json',dict(controls=check,closure_residuals=dict(scalar=sr,gauge=gr,fermion=fr,mass=mr,Yukawa=yres,Yukawa_fit=yfit,Yukawa_gauge=ygres),gamma_y=gam_y,yukawa_cubic_coefficients=by,yukawa_powers=P3,yukawa_gauge_coefficients=by_g,quartic_names=q.names))
 # Human-readable coefficients, with small numerical projector errors rounded only in this report.
 from fractions import Fraction
 lines=['# One-loop PS coupling system','', 'Convention: each right-hand side is divided by 16 pi^2. Numerical tensor archive is authoritative; rational display tolerance 1e-8.','']
 ynames=['y','fD','fS'];gnames=['g4','gL','gR']
 def fmt(c):return str(Fraction(float(c)).limit_denominator(10000))
 def term(c,fac):return ('+' if c>0 else '-')+fmt(abs(c))+'*'+fac
 for i,name in enumerate(ynames):
  terms=[term(by[i,j],'*'.join(ynames[k]+('^'+str(p[k]) if p[k]>1 else '') for k in range(3) if p[k])) for j,p in enumerate(P3) if abs(by[i,j])>1e-8]
  terms +=[term(by_g[i,j,k],ynames[j]+'*'+gnames[k]+'^2') for j in range(3) for k in range(3) if abs(by_g[i,j,k])>1e-8]
  lines.append('beta_'+name+' = '+' '.join(terms))
 lines+=['','Scalar potential basis:']+[str(i)+': '+name for i,name in enumerate(q.names)]
 lines+=['','All 16 quartic equations: scalar quadratic terms + wavefunction term + pure gauge + fermion box.']
 for i,name in enumerate(q.names):
  terms=[]
  for j in range(16):
   for k in range(j,16):
    val=bs[i,j,k]*(1 if j==k else 2)
    if abs(val)>1e-8:terms.append(term(val,'l%d*l%d'%(j,k)))
  waveY=q.counts[i]@gam_y;waveG=-3*q.counts[i]@cas
  terms +=[term(v,'l%d*%s^2'%(i,n)) for v,n in zip(waveY,ynames) if abs(v)>1e-8]
  terms +=[term(v,'l%d*%s^2'%(i,n)) for v,n in zip(waveG,gnames) if abs(v)>1e-8]
  for co,pows,names in [(bg[i],P2,gnames),(bf[i],P4,ynames)]:
   for val,p in zip(co,pows):
    if abs(val)>1e-8:terms.append(term(val,'*'.join(names[k]+'^'+str(p[k]*(2 if names is gnames else 1)) for k in range(3) if p[k])))
  lines+=['','beta_l%d (%s) = '%(i,name)+' '.join(terms)]
 (O/'ps_portal_beta_equations.md').write_text('\n'.join(lines),encoding='utf-8')
 print('B1/B2 complete 16-quartic,3-Yukawa,3-gauge,3-mass one-loop system saved. PASS.',flush=True)
if __name__=='__main__':main()

