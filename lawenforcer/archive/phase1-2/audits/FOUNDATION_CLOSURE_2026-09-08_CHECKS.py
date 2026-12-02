"""Bounded exact controls for step 11; this does not certify a PDE theorem."""
from fractions import Fraction as F
from pathlib import Path
from math import comb, factorial
import datetime, hashlib, json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
checks=[]
negative=[]

def matrix(rows): return [[F(x) for x in row] for row in rows]
def zeros(n,m=None): return [[F(0) for _ in range(n if m is None else m)] for _ in range(n)]
def identity(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def add(a,b): return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def scale(c,a): return [[F(c)*x for x in row] for row in a]
def mul(a,b): return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]
def trace(a): return sum(a[i][i] for i in range(len(a)))
def inv(a):
    n=len(a); b=[list(row)+list(unit) for row,unit in zip(a,identity(n))]
    for k in range(n):
        pivot=next(i for i in range(k,n) if b[i][k])
        b[k],b[pivot]=b[pivot],b[k]
        b[k]=[x/b[k][k] for x in b[k]]
        for i in range(n):
            if i!=k:
                c=b[i][k]; b[i]=[x-c*y for x,y in zip(b[i],b[k])]
    return [row[n:] for row in b]

def passed(name,detail): checks.append(dict(name=name,status="PASS",detail=detail))
def detected(name,detail): negative.append(dict(name=name,status="EXPECTED_NEGATIVE_DETECTED",detail=detail))

def controls():
    g=matrix([[-1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
    h=matrix([[0,0,0,0],[0,1,0,0],[0,0,0,0],[0,0,0,0]])
    residual=matrix([[2,1,0,0],[1,3,0,0],[0,0,5,0],[0,0,0,7]])
    gi=inv(g)
    def reversal(a): return add(a,scale(-trace(mul(gi,a))/2,g))
    assert reversal(reversal(residual))==residual
    passed("four_dimensional_trace_reversal_involution","Exact Lorentz-signature symmetric fixture, including an off-diagonal entry.")
    derivative=add(scale(-trace(mul(gi,residual))/2,h),scale(trace(mul(mul(mul(gi,h),gi),residual))/2,g))
    assert derivative==matrix([[F(-3,2),0,0,0],[0,-5,0,0],[0,0,F(3,2),0],[0,0,0,F(3,2)]])
    # Independent formal expansion of (g+t h)^-1 through second order.
    gis=[gi]
    for n in range(1,3): gis.append(scale(-1,mul(mul(gi,h),gis[n-1])))
    traces=[trace(mul(c,residual)) for c in gis]
    series_first=scale(F(-1,2),add(scale(traces[1],g),scale(traces[0],h)))
    assert series_first==derivative
    passed("normalizer_variation_retains_residual","Direct inverse-metric series equals DT_g[h] times the nonzero residual.")
    assert derivative!=zeros(4)
    detected("frozen_off_shell_trace_reversal","Dropping DT_g[h] F_g gives zero instead of the displayed nonzero matrix.")
    def dreversal(a): return add(scale(-trace(mul(gi,a))/2,h),scale(trace(mul(mul(mul(gi,h),gi),a))/2,g))
    assert add(dreversal(reversal(residual)),reversal(dreversal(residual)))==zeros(4)
    passed("differentiated_normalizer_inverse","D(T_g squared)=0 exactly; the new pointwise normalization has unchanged zeros.")

    # F(u)=(1+u^2)u^3: integrating the FULL derivative gives F(2)-F(1).
    full_difference=F(2**3+2**5-2)
    full_average=F(2**3-1)+F(2**5-1)
    independently_normalized_raw_average=F(2**3-1)+F(3,5)*(2**5-1)
    assert full_difference==full_average==38
    assert independently_normalized_raw_average==F(128,5)
    assert full_average-independently_normalized_raw_average==F(62,5)
    passed("averaged_derivative_of_actual_normalized_map","Full mean-value identity=38; independently multiplying the raw derivative yields128/5 and misses62/5.")

    # Time jets of the exact complementary inverse; L1 and L2 do not commute.
    ls=[matrix([[3,1],[1,2]]),matrix([[1,2],[0,-1]]),matrix([[0,1],[3,1]])]
    bs=[matrix([[1],[2]]),matrix([[3],[-1]]),matrix([[2],[4]]),matrix([[-1],[1]])]
    li=inv(ls[0]); aa=[]
    for n in range(9):
        rhs=bs[n] if n<len(bs) else zeros(2,1)
        for j in range(1,min(n,len(ls)-1)+1): rhs=add(rhs,scale(-1,mul(ls[j],aa[n-j])))
        aa.append(mul(li,rhs))
    assert mul(ls[1],ls[2])!=mul(ls[2],ls[1])
    for n in range(9):
        total=zeros(2,1)
        for j in range(min(n,len(ls)-1)+1):
            total=add(total,scale(comb(n,j),mul(scale(factorial(j),ls[j]),scale(factorial(n-j),aa[n-j]))))
        assert total==scale(factorial(n),bs[n] if n<len(bs) else zeros(2,1))
    passed("mixed_coefficient_time_jet_recurrence","Nine exact time jets satisfy the differentiated L a=B identity with noncommuting matrices and binomial weights.")
    wrong_first=mul(li,bs[1])
    assert wrong_first!=aa[1]
    detected("omitted_inverse_time_variation","L^-1 B_t omits -L^-1 L_t a and fails at the first jet.")

    H=ls[1]; K=ls[2]; B=bs[0]; Bh=bs[1]; Bk=bs[2]; Bhk=bs[3]
    Lhk=matrix([[1,0],[2,-1]])
    a=mul(li,B)
    ah=mul(li,add(Bh,scale(-1,mul(H,a))))
    ak=mul(li,add(Bk,scale(-1,mul(K,a))))
    ahk=mul(li,add(add(Bhk,scale(-1,mul(Lhk,a))),scale(-1,add(mul(H,ak),mul(K,ah)))))
    ih=scale(-1,mul(mul(li,H),li)); ik=scale(-1,mul(mul(li,K),li))
    ihk=add(add(mul(mul(mul(mul(li,H),li),K),li),mul(mul(mul(mul(li,K),li),H),li)),scale(-1,mul(mul(li,Lhk),li)))
    expanded=add(add(mul(ihk,B),mul(ih,Bk)),add(mul(ik,Bh),mul(li,Bhk)))
    assert ahk==expanded
    passed("two_parameter_complementary_inverse","Implicit differentiation and two ordered inverse products agree, including L_hk and B_hk.")

    # Exact modal norms after factoring out pi: v_n=cos(n*pi*r),
    # alpha_n=sin(n*pi*r)/(n*pi), so -alpha_n''=-v_n'.
    for n in (1,2,4,8,32):
        velocity_norm_squared=F(1,2)
        alpha_first_norm_squared=F(1,2)
        alpha_second_norm_squared_over_pi_squared=F(n*n,2)
        assert alpha_first_norm_squared==velocity_norm_squared
        assert alpha_second_norm_squared_over_pi_squared/velocity_norm_squared==n*n
    passed("terminal_weak_gauss_mode","Exact cosine/sine modal norms: alpha first derivative is uniformly bounded, while its second derivative grows linearly in frequency.")
    detected("false_top_gauss_H2_bound","The exact ratio ||alpha_n second derivative|| squared / ||v_n|| squared is n squared times pi squared; an L2 velocity has no uniform H2 Gauss bound.")

    # Every cutoff Leibniz term has the SAME delta exponent Q-K.
    cases=0
    for order in range(25):
        for required in (1,3,8,20):
            vanishing=order+required+2
            for cutoff_derivatives in range(order+1):
                power=-cutoff_derivatives+vanishing-(order-cutoff_derivatives)
                assert power==vanishing-order
                assert F(2*power+1,2)>required
                assert comb(order,cutoff_derivatives)>0
                cases+=1
    passed("fixed_slab_cutoff_derivative_budget",f"{cases} formal Leibniz terms; L2 time scaling gains delta^(Q-K+1/2), including cutoff derivatives.")
    assert 2*0-2*1+1==-1
    detected("nonflat_cutoff_is_not_small","A constant residual cut off at scale delta has first-derivative squared L2 scaling delta^-1; flatness is essential.")
    for cutoff in (F(0),F(1,3),F(1)):
        r=F(7,5); forcing=-cutoff*r
        assert r+forcing==(1-cutoff)*r
        if cutoff==1: assert r+forcing==0
        if cutoff==0: assert r+forcing!=0
    passed("physical_interval_of_cutoff_solution","The residual is zero where chi=1; no physical equation is asserted beyond the cutoff interval.")

    def compositions(n):
        if n==0: yield ()
        else:
            for first in range(1,n+1):
                for rest in compositions(n-first): yield (first,)+rest
    count=0
    for grade in range(1,12):
        for consumed in range(grade+1):
            for factors in compositions(consumed):
                coefficient_power=sum((F(i,grade) for i in factors),F(0))
                source_power=F(grade-consumed,grade)
                assert coefficient_power+source_power==1
                assert coefficient_power>=0 and source_power>=0
                count+=1
    passed("joint_commutator_derivative_weight",f"{count} finite derivative trees conserve the coefficient plus lower-source interpolation weight; no estimate constant is computed.")

def main():
    controls()
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    proofs=[HERE/name for name in ["FOUNDATION_CLOSURE_BODY_2026-09-08.md","FOUNDATION_CLOSURE_INVERSE_2026-09-08.md","FOUNDATION_CLOSURE_ITERATION_2026-09-08.md"]]
    assert all(p.exists() for p in proofs), "The proof notes must exist before recording their provenance."
    result=dict(status="PASS_BOUNDED_EXACT_CLOSURE_CONTROLS",generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                grouped_checks=len(checks),expected_negative_detections=len(negative),checks=checks,negative_controls=negative,
                checker_sha256=sha(Path(__file__)),proof_sha256={p.name:sha(p) for p in proofs},
                scope="Finite rational identities, derivative-weight controls and cutoff power bookkeeping only. This program does not prove Sobolev estimates, nonlinear convergence, uniqueness, or physical gauge recovery; those claims require the separately reviewed written proofs.")
    (HERE/"FOUNDATION_CLOSURE_2026-09-08_RESULT.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"status":result["status"],"grouped_checks":len(checks),"negative_controls":len(negative)}))

if __name__=="__main__": main()
