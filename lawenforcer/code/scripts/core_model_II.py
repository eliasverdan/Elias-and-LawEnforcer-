"""Exact access to the legacy Clifford declarations, without legacy run side effects."""
import ast,pathlib,json,itertools
import numpy as np
import sympy as s
O=pathlib.Path('../results')
def prod(xs,n):
 out=s.eye(n)
 for x in xs:out=out*x
 return s.SparseMatrix(out)
def kr(*xs):
 out=np.array([[1]],complex)
 for x in xs:out=np.kron(out,x)
 return out
ctx=dict(np=np,kr=kr,s1=np.array([[0,1],[1,0]],complex),s2=np.array([[0,-1j],[1j,0]]),s3=np.diag([1,-1]),I2=np.eye(2))
for node in ast.parse(pathlib.Path('fst_check2.py').read_text(encoding='utf-8-sig')).body:
 if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('g6','g4') for t in node.targets):exec(compile(ast.Module(body=[node],type_ignores=[]),'legacy_declarations','exec'),ctx)
def exact(a):return s.SparseMatrix(np.asarray(a).shape[0],np.asarray(a).shape[1],lambda i,j:s.nsimplify(a[i,j]))
g6=list(map(exact,ctx['g6']));g4=list(map(exact,ctx['g4']));cp=s.I*prod(g6,8);cm=prod(g4,4)
def kron(a,b):return s.SparseMatrix(s.kronecker_product(a,b))
Gam=[kron(g,s.eye(4)) for g in g6]+[kron(cp,g) for g in g4]
Cp=kron(cp,s.eye(4));Cm=kron(s.eye(8),cm);chi=Cp*Cm
C=prod([Gam[i] for i in (0,2,4,7,9)],32)
assert C*C.conjugate()==s.eye(32)
def unit(n,i):return s.eye(n)[:,i]
def zero(m):return all(s.expand(x)==0 for x in m.todok().values())
def sign(a,b):
 if zero(a-b):return 1
 if zero(a+b):return -1
 raise ValueError('No exact sign')
def sparse_record(m):return dict(shape=list(m.shape),entries=[[i,j,str(q)] for (i,j),q in sorted(m.todok().items()) if q!=0])
def dump(name,obj):O.joinpath(name).write_text(json.dumps(obj,indent=2,default=str),encoding='utf-8')
class Span:
 """Streaming exact Gaussian elimination; coefficients here are rational complex."""
 def __init__(self,real=False):self.rows={};self.real=real;self.basis=[];self.provenance=[]
 def dictionary(self,m):
  d={}
  for (i,j),val in m.todok().items():
   k=i*m.cols+j;val=s.expand(val)
   if self.real:
    re,im=val.as_real_imag()
    if re:d[2*k]=re
    if im:d[2*k+1]=im
   elif val:d[k]=val
  return d
 def add(self,m,tag=None):
  d=self.dictionary(m)
  while d:
   p=min(d)
   if p not in self.rows:
    a=d[p];self.rows[p]={k:s.cancel(v/a) for k,v in d.items()};self.basis.append(m);self.provenance.append(tag);return True
   a=d[p]
   for k,v in self.rows[p].items():
    q=s.expand(d.get(k,0)-a*v)
    if q:d[k]=q
    elif k in d:del d[k]
  return False
 def rank(self):return len(self.rows)
