import sys; sys.path.insert(0,'../p3')
import numpy as np; from scipy.optimize import linprog
import p3_run as R
S=['X_R(4b,1,2)','X_L(4,2,1)','(1,2,2)']; Ex=['(15,2,2)','(10,1,3)','(6,1,1)']
for lab,g in [('P',[['(15,1,1)'],['(1,3,1)'],['(1,1,3)'],S]),('E',[['(15,1,1)'],['(1,3,1)'],['(1,1,3)'],S+Ex]),('P XF',[['(15,1,1)'],['(1,3,1)'],['(1,1,3)'],S[:2],S[2:]])]:
  A,b=[],[]
  for s in R.SECT:
    if s==R.BII: continue
    A.append([-sum(R.t(f,*R.BII)-R.t(f,*s) for f in gg) for gg in g]); b.append(-(R.LV[R.BII]-R.LV[s])-1e-6)
  n=len(g)
  for obj,name in [([1,-1,0]+[0]*(n-3),'min cV4-cV2L'),([1,0,-1]+[0]*(n-3),'min cV4-cV2R'),([2,-1,-1]+[0]*(n-3),'min 2cV4-cV2L-cV2R')]:
    r=linprog(obj,A_ub=A,b_ub=b,bounds=[(-1e6,1e6)]*n,method='highs')
    print(lab,name,r.status, round(r.fun,4) if r.status==0 else None, np.round(r.x,3) if r.status==0 else '')
