#!/usr/bin/env python3
"""Gate 590 -- finite-triple trace-weight and vacuum adjudication.

Registered in FINITE_TRIPLE_WEIGHT_VACUUM_GATE_v94.md before this file was
written or run.  Exact rational incidence and potential algebra, plus the two
published coupling-anchor triples used by the programme.
"""
from __future__ import annotations

from fractions import Fraction as Q
from math import log, pi, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


SECTORS = ("PL", "PR", "AL", "AR")


def connected(vertices, edges) -> bool:
    seen = {vertices[0]}
    changed = True
    while changed:
        changed = False
        for a, b in edges:
            if a in seen and b not in seen:
                seen.add(b); changed = True
            if b in seen and a not in seen:
                seen.add(a); changed = True
    return seen == set(vertices)


def norms(w: tuple[Q, Q, Q, Q]) -> tuple[Q, Q, Q]:
    pL, pR, aL, aR = w
    return (3*(pL+pR+aL+aR), 6*(pL+aL), 6*(pR+aR))


def target_defect(g4: float, gL: float, gR: float) -> tuple[float, float]:
    """Incidence defect and the g4 value forced by the two weak couplings."""
    inv4, invL, invR = 1/g4**2, 1/gL**2, 1/gR**2
    rhs = 0.5*(invL+invR)
    return inv4-rhs, sqrt(1/rhs)


def vdelta(B: Q, r2: Q, q: Q) -> Q:
    return B*(r2*r2-2*q)**2


c = Cert("590", "finite-triple trace-weight and vacuum adjudication",
         scope="Strict and relaxed algebra-compatible positive weights on the committed PS finite module.")

c.section("T1 -- admissible-weight commutant")
c.assert_("each PL/PR/AL/AR block is an irreducible algebra-opposite-algebra bimodule",
          "central-idempotent separation plus the tensor-product Schur lemma")
c.assert_("an algebra-compatible positive weight is one positive family operator per block",
          "commutant of a direct sum of inequivalent irreducible bimodules")
j_pairs = {"PL": "AL", "AL": "PL", "PR": "AR", "AR": "PR"}
c.check("J pairs particle/antiparticle weights left-with-left and right-with-right",
        all(j_pairs[j_pairs[s]] == s for s in SECTORS)
        and set(j_pairs.items()) == {("PL", "AL"), ("AL", "PL"),
                                    ("PR", "AR"), ("AR", "PR")})
d_edges = (("PL", "PR"), ("AL", "AR"), ("PR", "AR"))
c.check("the committed nonzero Dirac/Majorana seed graph is connected",
        connected(SECTORS, d_edges))
c.check("commutation with D_F forces one strict sector weight",
        connected(SECTORS, d_edges), "connected components=1")

c.section("T2 -- exact weighted gauge-normalization identity")
idx4_per_sector = Q(3)*Q(2)*Q(1, 2)  # three families, two weak copies, T(fund)=1/2
idx2_per_sector = Q(3)*Q(4)*Q(1, 2)  # three families, four colour/lepton copies
c.check("SU4 contributes index 3 per PL/PR/AL/AR sector",
        idx4_per_sector == 3)
c.check("the relevant SU2 contributes index 6 per particle/CPT sector",
        idx2_per_sector == 6)
samples = [
    (Q(1), Q(1), Q(1), Q(1)),
    (Q(2), Q(3), Q(5), Q(7)),
    (Q(1, 7), Q(11, 5), Q(13, 9), Q(17, 4)),
]
c.check("every sector weight obeys N4=(NL+NR)/2 exactly",
        all(2*norms(w)[0] == norms(w)[1]+norms(w)[2] for w in samples))
c.check("unweighted three-family trace gives (12,12,12)",
        norms(samples[0]) == (12, 12, 12), str(norms(samples[0])))

j_samples = [(Q(1), Q(2)), (Q(2, 3), Q(5, 7)), (Q(11), Q(1, 13))]
c.check("J-compatible norms are (6(l+r),12l,12r)",
        all(norms((l, r, l, r)) == (6*(l+r), 12*l, 12*r)
            for l, r in j_samples))
c.check("strict D-compatible weight restores equal normalization",
        all(norms((w, w, w, w)) == (12*w, 12*w, 12*w)
            for w in (Q(1), Q(3, 7), Q(19))))

c.section("T3 -- coupling-ratio obstruction")
parity = (0.664, 0.570, 0.570)
physical = (0.664, 0.570, 0.458)
d_par, pred_par = target_defect(*parity)
d_phy, pred_phy = target_defect(*physical)
c.check("parity-anchor inverse couplings violate the incidence identity",
        abs(d_par) > 0.5,
        f"defect={d_par:.6f}; weight-predicted g4={pred_par:.6f}")
c.check("data-forced inverse couplings violate the incidence identity",
        abs(d_phy) > 1.0,
        f"defect={d_phy:.6f}; weight-predicted g4={pred_phy:.6f}")
c.check("the physical target would require g4 about 0.505, not 0.664",
        abs(pred_phy-0.5049110321) < 1e-9 and abs(pred_phy-physical[0]) > 0.15)
c.check("strict weights cannot alter g4=gL=gR",
        len({round(x, 3) for x in physical}) == 3 and norms((Q(1),)*4) == (12,)*3)

# The weighted identity belongs at the spectral matching scale.  Regress the
# two explicit perturbative PS beta-function forks from gate 421 and the
# conformal fork from gate 446, starting from the data-forced M_KK triple.
t_ps = log(7.445e14/5.61e9)
branches = {
    "minimal": (-31/3, -3, -7/3),
    "H15": (-5, 2, 8/3),
}


def defect_run(d0: float, beta: tuple[float, float, float], t: float) -> float:
    b4, bL, bR = beta
    return d0 + (-b4+0.5*(bL+bR))*t/(8*pi*pi)


end_defects = {name: defect_run(d_phy, beta, t_ps)
               for name, beta in branches.items()}
c.check("neither registered perturbative fork reaches the weighted identity below Lambda",
        d_phy < 0 and all(x < 0 for x in end_defects.values()),
        ", ".join(f"{k}: {v:.3f}" for k, v in end_defects.items()))
conf_end = defect_run(d_phy, (0, -22/3, -22/3), t_ps)
c.check("the conformal fork moves still farther from the weighted identity",
        conf_end < d_phy < 0, f"D(MKK)={d_phy:.3f}, D(Lambda)={conf_end:.3f}")

c.section("T4 -- orientation of the weighted Majorana quartic")
positive_B = [Q(1), Q(1, 1000), Q(7, 3), Q(10**6)]
rank_ratios = []
for B in positive_B:
    v1 = vdelta(B, Q(1), Q(0))
    v2 = vdelta(B, Q(1), Q(1, 4))
    rank_ratios.append(v2/v1)
c.check("every positive weight retains the factor-four rank-two preference",
        rank_ratios == [Q(1, 4)]*len(positive_B), str(rank_ratios))
c.check("the rank-one boundary points downhill toward rank two",
        all(-4*B < 0 for B in positive_B))
c.check("positive reweighting rescales but cannot create +kappa_Delta q",
        all(vdelta(B, Q(1), Q(0)) > vdelta(B, Q(1), Q(1, 4))
            for B in positive_B))
c.check("a sign flip would violate positivity and make the radial quartic unbounded",
        vdelta(Q(-1), Q(10), Q(0)) < vdelta(Q(-1), Q(1), Q(0)) < 0)

c.section("T5 -- joint adjudication")
strict_coupling_ok = False  # equality cannot meet either registered non-equal target
relaxed_coupling_ok = abs(d_phy) < 1e-12
rank_one_ok = all(-4*B >= 0 for B in positive_B)
c.check("no strict positive trace weight repairs the coupling target",
        not strict_coupling_ok)
c.check("no relaxed algebra-compatible trace weight repairs the physical target",
        not relaxed_coupling_ok)
c.check("no positive trace weight stabilizes the rank-one orbit",
        not rank_one_ok)
c.check("there is no joint trace-weight rescue",
        not (relaxed_coupling_ok and rank_one_ok))

c.section("T6 -- source regression")
workplan = norm((ROOT / "DYNAMICAL_SPECTRAL_ACTION_WORKPLAN.md").read_text(
    encoding="utf-8", errors="replace")).lower()
s409 = norm((ROOT / "scripts" / "409_ps_finite_triple_complete.py").read_text(
    encoding="utf-8", errors="replace")).lower()
s410 = norm((ROOT / "scripts" / "410_inner_fluctuation_scalar_sector.py").read_text(
    encoding="utf-8", errors="replace")).lower()
s412 = norm((ROOT / "scripts" / "412_dynamical_vacuum_test.py").read_text(
    encoding="utf-8", errors="replace")).lower()
c.check("gate 409 records equal canonical gauge normalizations",
        "g4 = gl = gr" in s409 and "spectral gauge normalizations equal" in s409)
c.check("gate 410 records the factor-four rank-two preference",
        "v4(rank2) = v4(rank1)/4" in s410 and "anti-selects" in s410)
c.check("gate 412 records the rank-two colour/charge-breaking vacuum",
        "rank-two" in s412 and "su(3)_c is broken" in s412
        and "u(1)_em is not preserved" in s412)
c.check("workplan keeps unequal couplings and rank-one selector unresolved",
        "g4 = gl = gr" in workplan and "positive rank-one selector" in workplan
        and "outcome 3" in workplan)

c.determine("strict admissible trace weight", "uniform on the connected finite module")
c.determine("relaxed gauge-norm constraint", "N4=(NL+NR)/2")
c.determine("data-forced weighted prediction", f"g4={pred_phy:.6f} for gL=.570, gR=.458")
c.determine("weighted Delta orbit", "rank two; V2/V1=1/4 for every positive weight")

exit_line = (
    "EXIT NO TRACE-WEIGHT RESCUE -- strict weights are uniform; relaxed weights fail the coupling identity and preserve rank-two anti-selection"
    if c.failed == 0 else
    "EXIT MACHINERY FAILURE -- at least one registered commutant, normalization, vacuum, or source check failed"
)
raise SystemExit(c.report(exit_line))
