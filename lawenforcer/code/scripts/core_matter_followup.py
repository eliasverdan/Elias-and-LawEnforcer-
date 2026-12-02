"""Frozen K5. Reuse legacy declarations/functions, suppress no test output, never import legacy runs."""
import ast,itertools,json,pathlib,numpy as np
O=pathlib.Path('../results');rng=np.random.default_rng(918)
I2=np.eye(2);s1=np.array([[0,1],[1,0]],complex);s2=np.array([[0,-1j],[1j,0]]);s3=np.diag([1,-1])
def kr(*ms):
 out=np.array([[1]],complex)
 for m in ms:out=np.kron(out,m)
 return out
def prod(ms,n):
 out=np.eye(n,dtype=complex)
 for m in ms:out=out@m
 return out
ctx=dict(np=np,kr=kr,s1=s1,s2=s2,s3=s3,I2=I2)
for node in ast.parse(pathlib.Path('fst_check2.py').read_text(encoding='utf-8-sig')).body:
 if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('g6','g4') for t in node.targets):exec(compile(ast.Module(body=[node],type_ignores=[]),'legacy_declarations','exec'),ctx)
g6,g4=ctx['g6'],ctx['g4'];chi6=1j*prod(g6,8);chi4=prod(g4,4)
Gam=[np.kron(g,np.eye(4)) for g in g6]+[np.kron(chi6,g) for g in g4]
chi_p=np.kron(chi6,np.eye(4));chi_m=np.kron(np.eye(8),chi4);chi=chi_p@chi_m
C=prod([Gam[i] for i in (0,2,4,7,9)],32);Cinv=np.linalg.inv(C)
assert np.array_equal(C@C.conj(),np.eye(32))
assert all(np.array_equal(C@g.conj()@Cinv,g) for g in Gam)
N=32;I8=np.eye(8);I4=np.eye(4);P4=(np.eye(32)+chi_p)/2;P4b=(np.eye(32)-chi_p)/2
Gm=[g6[0]@g6[a] for a in range(1,6)];Gp=[1j*g for g in g4]+[prod(g4,4)];SGN=-1
# Load functions verbatim from qg_q3c without its imports or computational body.
names={'slash','Jc','E_of','dE_of','Z_of','dZ_of'}
for node in ast.parse(pathlib.Path('qg_q3c_ccm_current.py').read_text(encoding='utf-8-sig')).body:
 if isinstance(node,ast.FunctionDef) and node.name in names:exec(compile(ast.Module(body=[node],type_ignores=[]),'legacy_volume_functions','exec'),globals())
import sys
case_tag=sys.argv[1] if len(sys.argv)>1 else 'equator'
yp=np.array([1,2,0,2,0],float)/3
y={'equator':np.array([1,2,2,0,0],float)/3,'generic':np.array([1,2,1,1,3],float)/4,'pole':np.array([0,0,0,0,1.])}[case_tag]
Pyp=np.eye(5)-np.outer(yp,yp);dyps=[Pyp[:,i] for i in (0,2,3,4)]
Z=Z_of(y,yp);Zmu=[dZ_of(y,yp,np.zeros(5),q) for q in dyps]
assert np.linalg.norm(Z@Z-np.eye(32))<1e-14
idx4=np.flatnonzero(np.diag(chi6).real>0);idxL=np.flatnonzero(np.diag(chi4).real>0);idxR=np.flatnonzero(np.diag(chi4).real<0)
def particle(Yus,Yds,f):
 dp=np.zeros((32*f,32*f),complex)
 for c in range(4):
  for weak,Y in enumerate((Yus[c],Yds[c])):
   il=4*idx4[c]+idxL[weak];ir=4*idx4[c]+idxR[weak]
   dp[il*f:(il+1)*f,ir*f:(ir+1)*f]=Y
   dp[ir*f:(ir+1)*f,il*f:(il+1)*f]=-Y.conj().T
 cc=np.kron(C,np.eye(f));return dp+cc@dp.conj()@np.linalg.inv(cc)
def props(D,f):
 ch=np.kron(chi,np.eye(f));beta=np.kron(chi_m,np.eye(f));cc=np.kron(C,np.eye(f))
 return dict(odd=float(np.linalg.norm(ch@D+D@ch)),J_real=float(np.linalg.norm(cc@D.conj()@np.linalg.inv(cc)-D)),Krein_selfadjoint=float(np.linalg.norm(beta@D.conj().T@beta-D)))
sx=s1;sy=s2;sz=s3
gam=[np.kron(sx,sx),np.kron(sx,sy),np.kron(sx,sz),np.kron(sy,np.eye(2))];gM=prod(gam,4)
def coefficients(D,f):
 n=32*f;zz=np.kron(Z,np.eye(f));zzmu=[np.kron(q,np.eye(f)) for q in Zmu];K=D@zz-zz@D
 A=sum(np.kron(gam[m],zzmu[m]) for m in range(4));BB=np.kron(gM,K)
 co=[np.eye(4*n,dtype=complex)]
 for degree in range(4):
  nxt=[np.zeros_like(A) for k in range(degree+2)]
  for k,u in enumerate(co):nxt[k]+=u@A;nxt[k+1]+=u@BB
  co=nxt
 ret=[]
 for mat in co:
  mm=np.kron(np.eye(4),zz)@mat/24
  ret.append(np.einsum('iaja->ij',mm.reshape(4,n,4,n))/n)
 return np.array(ret),K
cases={}
cases['one_family_colour_universal']=(particle([np.array([[1.]])]*4,[np.array([[2.]])]*4,1),1)
cases['one_family_quark_lepton_split']=(particle([np.array([[1.]])]*3+[np.array([[3.]])],[np.array([[2.]])]*3+[np.array([[4.]])],1),1)
uq=np.array([[1,1j],[0,2]],complex);dq=np.array([[2,1],[1,3]],complex);ul=np.array([[3,0],[1j,1]],complex);dl=np.array([[4,1j],[-1j,2]],complex)
cases['two_family_noncommuting_split']=(particle([uq]*3+[ul],[dq]*3+[dl],2),2)
# Same Majorana construction as cl_onefamily, with complex symmetric family coefficient.
for base in ['one_family_quark_lepton_split','two_family_noncommuting_split']:
 D,f=cases[base];ell=np.eye(32)[:,4*idx4[3]+idxR[0]];jell=C@ell.conj()
 mm=np.array([[2.]]) if f==1 else np.array([[2,1j],[1j,3]],complex)
 dm=np.kron(np.outer(jell,ell.conj()),mm)+np.kron(np.outer(ell,jell.conj()),mm.conj())
 assert np.linalg.norm(np.kron(C,np.eye(f))@dm.conj()@np.linalg.inv(np.kron(C,np.eye(f)))-dm)<1e-12
 cases[base+'_Majorana']=(D+dm,f)
records={}
for name,(D,f) in cases.items():
 pr=props(D,f);assert max(pr.values())<1e-12
 co,K=coefficients(D,f);sizes=[float(np.max(np.abs(q))) for q in co];vol=[complex(np.trace(gM@q)/4) for q in co]
 print('K5',name,'constraints',pr,'order 0..4 matrix max',sizes,'volume coefficients',vol,flush=True)
 np.savez(O/f'core_matter_{case_tag}_{name}.npz',D=D,Z=Z,Zmu=np.array(Zmu),coefficients=co,K=K,y=y,yp=yp,dyps=np.array(dyps),C=C,gam=np.array(gam))
 records[name]=dict(properties=pr,order_max=sizes,volume=[str(q) for q in vol])
O.joinpath(f'core_matter_followup_{case_tag}.json').write_text(json.dumps(records,indent=2))
print('K5 INFORMATIVE: inspect nonzero corrections before any universal exactness claim.',flush=True)

