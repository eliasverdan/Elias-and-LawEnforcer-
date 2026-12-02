"""Additional common-H-phase graded character count; original gauge-only counts retained."""
from repair_model_V import *
from collections import Counter
from math import comb
Z=(0,0,0,0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(k,a):return tuple(k*x for x in a)
e=[(1,0,0,0,0,0),(0,1,0,0,0,0),(0,0,1,0,0,0),(-1,-1,-1,0,0,0)]
phi=Counter({(0,0,0,l,r,0):2 for l in [-1,1] for r in [-1,1]});heavy=Counter()
for i in range(4):
 for j in range(i,4):
  color=add(e[i],e[j])
  for r in [-2,0,2]:
   heavy[add(color,(0,0,0,0,r,1))]+=1
   heavy[add(scale(-1,color),(0,0,0,0,r,-1))]+=1
for i in range(4):
 for j in range(i+1,4):
  for charge in [-1,1]:heavy[add(add(e[i],e[j]),(0,0,0,0,0,charge))]+=1
roots=[add(e[i],scale(-1,e[j])) for i in range(4) for j in range(i+1,4)]+[(0,0,0,2,0,0),(0,0,0,0,2,0)]
den=Counter({Z:1})
for root in roots:
 new=Counter(den)
 for w,m in den.items():new[add(w,scale(-1,root))]-=m
 den=Counter({w:m for w,m in new.items() if m})
def chars(weights):
 dp=[{Z:1}]+[{} for _ in range(4)]
 for weight,m in sorted(weights.items()):
  nxt=[Counter() for _ in range(5)]
  for n in range(5):
   for k in range(5-n):
    fac=comb(m+k-1,k);shift=scale(k,weight)
    for w,c in dp[n].items():nxt[n+k][add(w,shift)]+=fac*c
  dp=nxt
 for n in range(5):assert sum(dp[n].values())==comb(sum(weights.values())+n-1,n)
 return dp

def singlet(ch,charge=0):return sum(m*ch.get(tuple(-a for a in w[:-1])+(charge,),0) for w,m in den.items())
H=chars(heavy);allc=chars(phi+heavy)
nh=[singlet(c) for c in H];nt=[singlet(c) for c in allc]
assert nh==[1,0,2,0,13] and nt==[1,0,5,0,26]
# Independent representation-product accounting for balanced pure-H quartics.
# Labels (SU4 Dynkin indices, SU2_R dimension, multiplicity) in Sym²(Delta+S).
channels=[([4,0,0],5,1),([4,0,0],1,1),([0,2,0],5,1),([0,2,0],1,2),([2,1,0],3,2),([1,0,1],3,1),([0,0,0],1,1)]
def dimsu4(dyn):
 a,b,c=dyn;return (a+1)*(b+1)*(c+1)*(a+b+2)*(b+c+2)*(a+b+c+3)//12
size=sum(dimsu4(d)*r*m for d,r,m in channels);count=sum(m*m for d,r,m in channels)
assert size==36*37//2 and count==13
charge_counts={str(q):singlet(allc[4],q) for q in range(-4,5)}
assert sum(charge_counts.values())==46
out={'H_neutral_singlets_degrees0to4':nh,'full_neutral_singlets_degrees0to4':nt,
 'neutral_mixed_quartics':7,'quartic_gauge_singlets_by_H_charge':charge_counts,
 'Sym2_complex_H_channels':channels,'Sym2_complex_H_dimension':size,'sum_of_multiplicity_squares':count,
 'assumption':'common H phase with matching fermion phase charge flow; not claimed anomaly-free nonperturbatively'}
dump('repair_V_phase_selection.json',out)
dump('repair_V_phase_characters.json',[{'degree':n,'weights':[[list(w),m] for w,m in sorted(c.items())]} for n,c in enumerate(allc)])
print(json.dumps(out,default=encode,indent=2));print('PHASE_SELECTION_V_COMPLETED')
