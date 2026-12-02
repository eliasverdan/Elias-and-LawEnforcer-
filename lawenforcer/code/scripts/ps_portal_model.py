"""PS 80-real-scalar representation and all 16 CP/phase-neutral quartics.
Numerical orthogonal projectors specify invariants independently of beta functions.
Canonical z=(x+iy)/sqrt(2); complex Frobenius bases have unit norm.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'_deps'))
import json, math
import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import csr_matrix, vstack, save_npz, load_npz
O=Path('../results');N=40

def save(name,obj):
 O.joinpath(name).write_text(json.dumps(obj,indent=2,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else float(x)),encoding='utf-8')
def sun(n):
 out=[]
 for i in range(n):
  for j in range(i+1,n):
   a=np.zeros((n,n),complex);a[i,j]=a[j,i]=.5;out.append(a)
   a=np.zeros((n,n),complex);a[i,j]=-.5j;a[j,i]=.5j;out.append(a)
 for k in range(1,n):
  a=np.zeros((n,n),complex);a[np.arange(k),np.arange(k)]=1/np.sqrt(2*k*(k+1));a[k,k]=-k/np.sqrt(2*k*(k+1));out.append(a)
 return np.array(out)
def sb(n,antisym=False):
 out=[]
 for i in range(n):
  for j in range(i+int(antisym),n):
   a=np.zeros((n,n));a[i,j]=1 if i==j else 1/np.sqrt(2)
   if i!=j:a[j,i]=(-1 if antisym else 1)/np.sqrt(2)
   out.append(a)
 return np.array(out)
PH=np.eye(4).reshape(4,2,2)
DB=np.array([np.kron(c,r) for c in sb(4) for r in sb(2)])
SB=np.array([np.kron(c,r) for c in sb(4,True) for r in sb(2,True)])
HB=np.r_[DB,SB]
assert np.max(abs(np.einsum('iab,jab->ij',HB,HB)-np.eye(36)))<1e-14
G4=sun(4);G2=sun(2)
ST=[];FT=[];GROUP=[]
for group,gens in enumerate((G4,G2,G2)):
 for gg in gens:
  cc=gg if group==0 else np.zeros((4,4));ll=gg if group==1 else np.zeros((2,2));rr=gg if group==2 else np.zeros((2,2))
  aa=np.kron(cc,np.eye(2))+np.kron(np.eye(4),rr)
  tt=np.zeros((40,40),complex)
  tt[:4,:4]=np.einsum('iab,jab->ij',PH,np.array([ll@p-p@rr for p in PH]))
  tt[4:,4:]=np.einsum('iab,jab->ij',HB,np.array([aa@h+h@aa.T for h in HB]))
  ff=np.zeros((16,16),complex);ff[:8,:8]=np.kron(cc,np.eye(2))+np.kron(np.eye(4),ll);ff[8:,8:]=-aa.T
  ST.append(tt);FT.append(ff);GROUP.append(group)
ST=np.array(ST);FT=np.array(FT);GROUP=np.array(GROUP)
CS=np.array([sum(t@t for t in ST[GROUP==i]) for i in range(3)])
CF=np.array([sum(t@t for t in FT[GROUP==i]) for i in range(3)])

def real_generators():
 return np.array([np.block([[-t.imag,-t.real],[t.real,-t.imag]]) for t in ST])

def yukawa_basis():
 Y=np.zeros((3,80,16,16),complex)
 for k,p in enumerate(PH):
  a=np.kron(np.eye(4),p)/np.sqrt(2)
  Y[0,k,:8,8:]=a;Y[0,k,8:,:8]=a.T
  Y[0,k+40]=-1j*Y[0,k]
 for k,h in enumerate(HB):
  t=1 if k<30 else 2
  Y[t,4+k,8:,8:]=h/np.sqrt(2);Y[t,44+k]=1j*Y[t,4+k]
 return Y
YBASE=yukawa_basis()

def symK(K):
 K=(K+K.swapaxes(0,1))/2;K=(K+K.swapaxes(2,3))/2
 return (K+K.transpose(2,3,0,1))/2

def pair_projectors(rep,which,symmetric=True):
 n=rep.shape[1]
 if symmetric:
  U=sb(n).reshape(n*(n+1)//2,n*n).T
 else:U=np.eye(n) # unused
 C=[]
 for group in which:
  T=rep[GROUP==group]
  single=sum(t@t for t in T)
  full=np.kron(single,np.eye(n))+np.kron(np.eye(n),single)+2*sum(np.kron(t,t) for t in T)
  C.append(U.T@full@U)
 ev,vec=eigh(C[0]+(.1*C[1] if len(C)>1 else 0))
 blocks=[]
 for val in sorted(set(np.round(ev,7))):
  ix=np.where(abs(ev-val)<1e-6)[0];Z=vec[:,ix];P=U@Z@Z.conj().T@U.T
  cvals=[float(np.trace(Z.conj().T@c@Z).real/len(ix)) for c in C]
  assert np.max(abs(P.imag))<1e-11
  blocks.append((val,len(ix),cvals,P.real.reshape(n,n,n,n)))
 return blocks

class Quartics:
 def __init__(self,build=False):
  if not build:
   self.pairs=load_npz(O/'ps_portal_Kpairs.npz');self.mixed=load_npz(O/'ps_portal_Kmixed.npz')
   meta=json.loads((O/'ps_portal_basis.json').read_text());self.names=meta['names'];self.counts=np.array(meta['field_counts']);self.metadata=meta
   return
  mats=[];mix=[];names=[];counts=[];channels=[]
  def add(name,K,ns):
   K=symK(K);K[abs(K)<2e-13]=0
   mats.append(csr_matrix(K.reshape(N*N,N*N)));mix.append(csr_matrix(K.transpose(0,1,2,3).transpose(0,2,1,3).reshape(N*N,N*N)))
   names.append(name);counts.append(ns)
  def put(name,small,ix,ns):
   K=np.zeros((N,)*4);K[np.ix_(ix,ix,ix,ix)]=small;add(name,K,ns)
  dd=pair_projectors(ST[:,4:34,4:34],(0,2))
  for val,mult,cas,K in dd:
   put('DD_C4_%g_C2_%g'%tuple(np.round(cas,6)),K,np.arange(4,34),(0,4,0));channels.append(dict(sector='DD',dimension=mult,casimirs=cas))
  ss=pair_projectors(ST[:,34:,34:],(0,))
  for val,mult,cas,K in ss:
   put('SS_C4_%g'%round(cas[0],6),K,np.arange(34,40),(0,0,4));channels.append(dict(sector='SS',dimension=mult,casimirs=cas))
  td=ST[GROUP==0,4:34,4:34];ts=ST[GROUP==0,34:,34:]
  C=7*np.eye(180)+2*sum(np.kron(a,b) for a,b in zip(td,ts));ev,U=eigh(C)
  for val in sorted(set(np.round(ev,7))):
   ix=np.where(abs(ev-val)<1e-6)[0];P=U[:,ix]@U[:,ix].conj().T
   assert np.max(abs(P.imag))<1e-11
   K=np.zeros((N,)*4);K[4:34,34:,4:34,34:]=P.real.reshape(30,6,30,6)
   add('DS_C4_%g'%val,K,(0,2,2));channels.append(dict(sector='DS',dimension=len(ix),casimirs=[float(val)]))
  # Unique real off-diagonal intertwiners between repeated irreducible pair channels.
  K=np.zeros((N,)*4)
  K[4:34,34:,4:34,4:34]=np.einsum('kab,icb,lcd,jad->ijkl',DB,DB,DB,SB,optimize=True)
  add('ReTr_DDdDSd',K,(0,3,1))
  K=np.zeros((N,)*4)
  K[34:,34:,4:34,4:34]=np.einsum('kab,icb,lcd,jad->ijkl',DB,SB,DB,SB,optimize=True)
  add('ReTr_DSdDSd',K,(0,2,2))
  K=np.einsum('ik,jl->ijkl',np.eye(4),np.eye(4));put('p_squared',K,np.arange(4),(4,0,0))
  det=np.zeros((4,4));det[0,3]=det[3,0]=.5;det[1,2]=det[2,1]=-.5
  put('abs_det_phi_squared',np.einsum('ij,kl->ijkl',det,det),np.arange(4),(4,0,0))
  for name,sl,n,ns in [('p_Dnorm',slice(4,34),30,(2,2,0)),('p_Snorm',slice(34,40),6,(2,0,2))]:
   K=np.zeros((N,)*4);K[:4,sl,:4,sl]=np.einsum('ik,jl->ijkl',np.eye(4),np.eye(n));add(name,K,ns)
  K=np.zeros((N,)*4)
  for i in range(4):
   row,aa=divmod(i,2)
   for kk in range(4):
    row2,bb=divmod(kk,2)
    if row!=row2:continue
    K[i,4:34,kk,4:34]=sum(DB[:,2*cc+aa,:]@DB[:,2*cc+bb,:].T for cc in range(4))
  add('Tr_P_RD',K,(2,2,0))
  self.pairs=vstack(mats).tocsr();self.mixed=vstack(mix).tocsr();self.names=names;self.counts=np.array(counts)
  self.metadata=dict(names=names,field_counts=counts,channels=channels,complex_scalar_dimension=N,real_scalar_dimension=2*N,CP=True,independent_phi_H_phase=True)
  save_npz(O/'ps_portal_Kpairs.npz',self.pairs);save_npz(O/'ps_portal_Kmixed.npz',self.mixed);save('ps_portal_basis.json',self.metadata)
 def evaluate(self,z,hess=False):
  nn=len(self.names)
  BB=4*(self.mixed@np.outer(z.conj(),z).ravel()).reshape(nn,N,N)
  vals=np.einsum('i,nij,j->n',z.conj(),BB,z).real/4
  if not hess:return vals
  AA=2*(self.pairs@np.outer(z.conj(),z.conj()).ravel()).reshape(nn,N,N)
  hh=np.empty((nn,80,80));hh[:,:40,:40]=(AA+BB).real;hh[:,40:,40:]=(BB-AA).real
  hh[:,:40,40:]=-(AA+BB).imag;hh[:,40:,:40]=hh[:,:40,40:].transpose(0,2,1)
  return vals,hh

def fields(z):
 return z[:4].reshape(2,2),np.einsum('i,ijk->jk',z[4:34],DB),np.einsum('i,ijk->jk',z[34:],SB)
def candidate(z,a=1,b=2,c=.5,k=1,d=1):
 phi,dd,ss=fields(z);H=dd+ss;P=phi.conj().T@phi;G=H@H.conj().T;p=np.trace(P).real;t=np.trace(G).real;R=np.einsum('iaib->ab',G.reshape(4,2,4,2))
 return float(a*p*p+b*t*t+2*c*p*t+k*(t*t-np.trace(G@G).real)+d*(t*p-np.trace(P@R).real))
def random_fields(rng,count):
 z=(rng.normal(size=(count,N))+1j*rng.normal(size=(count,N)))/np.sqrt(2)
 z[:,:4]/=2;z[:,4:34]/=np.sqrt(30);z[:,34:]/=np.sqrt(6)
 return z

if __name__=='__main__':
 q=Quartics(build=True);rng=np.random.default_rng(210921);zz=random_fields(rng,100)
 V=np.array([q.evaluate(z) for z in zz]);rank=np.linalg.matrix_rank(V);print('B1 basis rank',rank,'count',len(q.names),'condition',np.linalg.cond(V),flush=True)
 assert rank==16
 U=expm(1j*np.einsum('i,ijk->jk',rng.normal(size=21),ST));res=max(np.max(abs(q.evaluate(U@z)-q.evaluate(z))) for z in zz[:12]);print('B1 gauge invariance residual',res,flush=True);assert res<1e-9
 coeff=np.linalg.lstsq(V,np.array([candidate(z) for z in zz]),rcond=None)[0];r=max(abs(V@coeff-np.array([candidate(z) for z in zz])));print('B1 positive candidate basis residual',r,flush=True);assert r<1e-9
 hres=[]
 for z in zz[:8]:
  vals,hh=q.evaluate(z,True);x=np.r_[z.real,z.imag]*np.sqrt(2);v=rng.normal(size=80);v/=np.linalg.norm(v);dz=(v[:40]+1j*v[40:])/np.sqrt(2);eps=.002
  # Symmetric quartic difference eliminates the exactly known fourth derivative.
  f1=q.evaluate(z+eps*dz)+q.evaluate(z-eps*dz)-2*vals
  f2=q.evaluate(z+2*eps*dz)+q.evaluate(z-2*eps*dz)-2*vals
  numeric=(16*f1-f2)/(12*eps*eps);analytic=np.einsum('i,nij,j->n',v,hh,v)
  hres.append(max(abs(numeric-analytic)));assert max(abs(np.einsum('i,nij,j->n',x,hh,x)-12*vals))<1e-9
 print('B1 independent directional Hessian maximum residual',max(hres),flush=True);assert max(hres)<1e-7
 R=real_generators();ycov=0
 for j in range(21):
  for Y in YBASE:
   test=np.einsum('bij,ba->aij',Y,R[j])+1j*(FT[j].T@Y+Y@FT[j]);ycov=max(ycov,np.max(abs(test)))
 print('B1 Yukawa gauge-covariance residual',ycov,flush=True);assert ycov<1e-9
 bg=[];traces=[]
 for group,ca in enumerate((4,2,2)):
  ix=np.where(GROUP==group)[0][0];tf=np.trace(FT[ix]@FT[ix]).real*3;ts=np.trace(ST[ix]@ST[ix]).real
  bg.append(-11/3*ca+2/3*tf+1/3*ts);traces.append(dict(fermion_Weyl_index=tf,complex_scalar_index=ts))
 print('B2 gauge coefficients SU4,SU2L,SU2R',bg,flush=True)
 save('ps_portal_basis_checks.json',dict(rank=rank,condition=np.linalg.cond(V),gauge_residual=res,candidate_residual=r,hessian_residual=max(hres),yukawa_covariance_residual=ycov,bg=bg,traces=traces,candidate_coefficients=coeff))
 np.savez(O/'ps_portal_basis_samples.npz',z=zz,values=V,candidate_coefficients=coeff)
 print('B1 representation, basis and all independent checks PASS',flush=True)
