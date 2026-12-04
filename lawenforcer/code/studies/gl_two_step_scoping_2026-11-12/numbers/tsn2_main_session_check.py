# Main-session check of TS-N2's decisive lines, 12 Nov 2026 (reads the agent's grid records; computes nothing new
# except the hand estimate of record 0 and the comparison of Lam_b with the record's M_C).
# Run 1 was made from an inline copy of this text (output: tsn2_main_session_check_run1_output.txt). The script
# was saved as a file afterwards, at the referee's request (working/referee_ts.txt item S12); run 2 is from the file.
# Usage, from numbers/tsn2/:  python ../tsn2_main_session_check.py > ../tsn2_main_session_check_runK_output.txt
# The variant-(a) comparison (Lam_b against M_C) is post hoc and outside TS-N2's frozen rule.
import json, math
recs=[]
for fn in ["tsn2_grid_A_run1.jsonl","tsn2_grid_B_run1.jsonl"]:
    for l in open(fn):
        l=l.strip()
        if l: recs.append(json.loads(l))
print("records", len(recs), "status ok", sum(r["status"]=="ok" for r in recs))
MC={1e8:5.421e16, 3.236e10:2.315e15, 1e12:3.575e14, 3.162e13:5.481e13}
# 1. hand estimate at the first record (gauge terms of the published equations only)
r=recs[0]; g=r["g"]; gB=r["gB"]; lam=r["lamN"]; k=16*math.pi**2
brho=3*(3*g**4+4*g*g*gB*gB+2*gB**4)/k
dt=lam/brho
bal=6*g**4/k; ban=-1.5*2*lam*(3*g*g+11*g*g+4*gB*gB)/k
print("hand: ln(Lb/mu*) ~ %.4f (run %.4f); alpha1(mu*) ~ %.5f (run %.5f)"%(dt, r["lnLb_mustar"], 2*lam-(bal+ban)*dt, r["c_star"]["al1R"]))
# 2. doublet mass = alpha1/2 and ranges
def keyf(x):
    for m in MC:
        if abs(x/m-1)<1e-3: return m
print("\n m_R        lamN   Lam_b/M_C (min..max)     Lam_b<=M_C   lighter doublet/M_WR tree (min..max)  alpha1*/2lamN")
import collections
grp=collections.defaultdict(list)
for r in recs: grp[(keyf(r["mR"]), r["lamN"])].append(r)
for (m,l) in sorted(grp):
    rs=grp[(m,l)]
    ratio=[x["Lb_GeV"]/MC[m] for x in rs]
    dm=[]; a1=[]
    for x in rs:
        md=min(min(x["vac"]["tree"]["m2_u"]), min(x["vac"]["tree"]["m2_d"]))
        mwr2=x["g_star"]**2/2
        dm.append(math.sqrt(md/mwr2)); a1.append(x["c_star"]["al1R"]/(2*l))
        assert abs(min(x["vac"]["tree"]["m2_d"])-x["c_star"]["al1R"]/2)<1e-9
    nin=sum(q<=1 for q in ratio)
    print(" %.3e  %.3f  %9.3g .. %9.3g   %3d of %3d    %.3f .. %.3f                      %.2f .. %.2f"%(m,l,min(ratio),max(ratio),nin,len(rs),min(dm),max(dm),min(a1),max(a1)))
# 3. sign (ii)
n=0; pos=0
for r in recs:
    if r["f"]>0 and r["ynu"]>0:
        n+=1; s=min(r["vac"]["tree"]["m2_u"])-min(r["vac"]["tree"]["m2_d"]); pos+= s>0
print("\nf>0, y_nu>0: top/nu^c column heavier at %d of %d (tree)"%(pos,n))
print("first flat NEUTRAL:", sum(r["first_flat"]["neutral"] for r in recs), "of", len(recs))
print("controlled_tree:", sum(r["controlled_tree"] for r in recs), " controlled_loop:", sum(r["controlled_loop"] for r in recs))
both=[r for r in recs if r["controlled_loop"] and r["Lb_GeV"]<=MC[keyf(r["mR"])]]
print("controlled_loop AND Lam_b <= M_C:", len(both), " Lam_b/M_WR range %.3g .. %.3g"%(min(x["Lb_over_MWR"] for x in both), max(x["Lb_over_MWR"] for x in both)))
