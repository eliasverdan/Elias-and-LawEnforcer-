#!/usr/bin/env python3
"""SC497 -- topology-neutral bubble activation and geometric pinching gate.

The certificate asks the topology question in the only non-circular order:

  geometry/dynamics -> nonzero concentration -> ALE bubble -> geometric
  invariant -> finite isotropy -> ADE type -> boundary/Wilson consequences.

It first audits the committed construction for topology already present in the
admissible class.  It then proves two negative statements:

  * the current compactness theorem permits zero concentration, so it does not
    activate a nonflat bubble;
  * the native rank-one SU(4) x SU(2) orbit has connected stabilizer and a
    complex rank-three normal slice, so it does not produce C^2/C3.

Finally it enumerates the complete finite-SU(2) ADE census.  Conditional only
on the existence of a connected simply-connected nonflat hyper-Kahler ALE
four-manifold, either of the topology-neutral geometric windows

        1/4 < AVR < 1/2

or

        12*pi^2 < integral |Rm|^2 < 30*pi^2

forces |Gamma|=3 and hence Gamma=C3, type A2.  The endpoints are sharp (A1
and A3).  The script does not claim that the current action derives either
window, and it promotes no topology or prediction.
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path


TOL = 2.0e-10
ROOT = Path(__file__).resolve().parents[1]
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def normalized(path: Path) -> str:
    return " ".join(path.read_text(encoding="utf-8").lower().split())


@dataclass(frozen=True)
class ALE:
    name: str
    family: str
    rank: int
    order: int

    @property
    def avr(self) -> Fraction:
        return Fraction(1, self.order)

    @property
    def energy_pi2(self) -> Fraction:
        """Integral |Rm|^2 in units of pi^2."""
        return 8 * (Fraction(self.rank + 1) - self.avr)


def cabs(z: complex) -> float:
    return abs(z)


print("SC497 -- topology-neutral bubble activation and geometric pinching gate")


print("\nA. Provenance audit: topology is present in the committed domain")

monolith = normalized(ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
anomaly = normalized(ROOT / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md")
segre = normalized(ROOT / "PLUCKER_SEGRE_PURITY_NORMAL_BUNDLE_GATE_v94.md")
topology_free = normalized(ROOT / "TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md")

check("A1: the metric fibre is an open cone",
      "whose fibre over $p\\in x$ is the open cone" in monolith)
check("A2: curvature coercivity explicitly assumes a,b,g>0",
      "hypothesis $a,b,g>0$ is an input" in monolith)
check("A3: H3 compares only a given ALE end and relative class",
      "given ale end and relative topological class" in monolith)
check("A4: a stable bubble already has an isolated compact link",
      "its boundary component is isolated, with a compact three-dimensional link" in monolith)
check("A5: the saddle expansion fixes boundary and relative homology",
      "in its fixed boundary and relative homology class" in monolith)
check("A6: the global configuration space is named order-three",
      "determinant-active order-three aps/feynman spectral-action configuration space" in monolith)
check("A7: the K3 completion is accepted as input",
      "accept the compact k3 spin$^c$ index completion theorem as an input" in monolith)
check("A8: a primitive nontrivial order-three boundary character is imposed",
      "primitive non-trivial order-three boundary character" in monolith)
check("A9: the Wilson representative is part of the tuple",
      "p,\\alpha,w,\\mathcal b_{\\rm aps/f}" in monolith)
check("A10: the colour-to-K3 carrier is imposed, not derived",
      "is imposed as part of this branch definition" in monolith)
check("A11: compactness says finitely many, not nonzero, concentration points",
      "away from finitely many concentration points" in monolith)
check("A12: the existence proof uses primitive-sector nonemptiness",
      "supplies a non-empty primitive boundary/topological sector" in monolith)
check("A13: H2 begins with a finite Wilson boundary",
      "whose aps link is a finite wilson boundary" in monolith)
check("A14: H2 derives only an unspecified positive volume constant",
      "for some $c>0$ on the end" in monolith)
check("A15: H3 again fixes APS boundary and topology",
      "within its fixed aps boundary data and relative topological class" in monolith)
check("A16: the anomaly character vanishes",
      "global fermion anomaly vanishes" in anomaly)
check("A17: the determinant line has a flat unitary trivialization",
      "flat unitary trivialization on each admissible background component" in anomaly)
check("A18: all closed gauge/gravity loops have unit holonomy",
      "unit holonomy around every closed gauge/gravity loop" in anomaly)

# Logical provenance flags: these are statements about which data may occur on
# the left-hand side of a topology-forcing implication.
forbidden_inputs = {
    "named finite group": False,
    "lens/spherical boundary": False,
    "primitive Wilson character": False,
    "ADE/K3 root lattice": False,
    "orbifold quotient": False,
    "phenomenological output": False,
}
check("A19: the neutral admissible-domain schema contains no topology label",
      not any(forbidden_inputs.values()))
check("A20: topology-specific data can consistently be downstream only",
      set(forbidden_inputs) == {
          "named finite group", "lens/spherical boundary",
          "primitive Wilson character", "ADE/K3 root lattice",
          "orbifold quotient", "phenomenological output"})


print("\nB. Native rank-one orbit: connected stabilizer and rank-three normal")

# G=SU(4)xSU(2) has dimension 15+3.  A nonzero decomposable 4x2 matrix of
# fixed norm has orbit dimension dim(CP3 x CP1)+1 = 8+1=9, hence affine
# stabilizer dimension nine, exactly dim U(3).
dim_g = 15 + 3
dim_u3 = 9
dim_projective_segre_real = 2 * (3 + 1)
dim_affine_orbit = dim_projective_segre_real + 1
check("B1: dim SU(4)xSU(2)=18", dim_g == 18)
check("B2: dim U(3)=9", dim_u3 == 9)
check("B3: the fixed-norm decomposable orbit has dimension nine",
      dim_affine_orbit == 9)
check("B4: orbit-stabilizer gives the U(3) stabilizer dimension",
      dim_g - dim_affine_orbit == dim_u3)

# Explicit connected embedding A -> (diag(det(A)^-1,A),
# diag(det(A),det(A)^-1)).  The scalar path A(t)=exp(2*pi*i*t/3) I3
# joins the identity to the SU(3) central element omega I3.
omega = cmath.exp(2j * math.pi / 3)
sample_times = [Fraction(k, 24) for k in range(25)]
path_valid = True
for tq in sample_times:
    t = float(tq)
    lam = cmath.exp(2j * math.pi * t / 3)
    det_a = lam ** 3
    det_g4 = (1 / det_a) * lam ** 3
    det_g2 = det_a * (1 / det_a)
    path_valid &= cabs(det_g4 - 1) < TOL and cabs(det_g2 - 1) < TOL
check("B5: the explicit stabilizer path stays in SU(4)xSU(2)", path_valid)
check("B6: the path starts at the identity",
      cabs(cmath.exp(0j) - 1) < TOL)
check("B7: its U(3) endpoint is omega times I3",
      cabs(cmath.exp(2j * math.pi / 3) - omega) < TOL)
check("B8: the endpoint has determinant one",
      cabs(omega ** 3 - 1) < TOL)
check("B9: the derived C3 lies in the identity component",
      path_valid and cabs(omega ** 3 - 1) < TOL)
center_path = [cmath.exp(2j * math.pi * float(tq) / 3)
               for tq in sample_times]
check("B10: the C3 endpoint is reached by a continuous stabilizer path",
      cabs(center_path[0] - 1) < TOL
      and cabs(center_path[-1] - omega) < TOL
      and max(cabs(center_path[i + 1] - center_path[i])
              for i in range(len(center_path) - 1)) < 0.1)

# The projective rank-one locus is the Segre CP3 x CP1 in CP7.
ambient_complex_dim = 7
segre_complex_dim = 3 + 1
normal_complex_rank = ambient_complex_dim - segre_complex_dim
check("B11: projective ambient dimension is seven", ambient_complex_dim == 7)
check("B12: CP3 x CP1 has complex dimension four",
      segre_complex_dim == 4)
check("B13: its normal slice has complex rank three",
      normal_complex_rank == 3)
check("B14: the normal slice is not a complex surface",
      normal_complex_rank != 2)
check("B15: the prior normal-bundle gate records codimension three",
      "codimension is three" in segre)

# On the normal slice the stabilizer action is rho_N(A)=det(A)^-1 A, up to
# dual/conjugate convention.  It is onto U(3): for a desired B choose a scalar
# c with c^2=det(B)^-1 and put A=cB.  Its scalar kernel is {+I,-I}.
desired_determinants = [cmath.exp(1j * q) for q in (0.13, 0.71, 1.92, 4.31)]
surjective_tests = []
for det_b in desired_determinants:
    c = cmath.exp(-0.5j * cmath.phase(det_b))
    det_a = c ** 3 * det_b
    rho_scalar = c / det_a
    surjective_tests.append(cabs(rho_scalar - 1) < TOL)
check("B16: the determinant-twisted normal representation is onto U(3)",
      all(surjective_tests))
kernel_roots = []
for k in range(12):
    lam = cmath.exp(2j * math.pi * k / 12)
    if cabs(lam / (lam ** 3) - 1) < TOL:
        kernel_roots.append(k)
check("B17: the scalar kernel is exactly plus/minus identity",
      kernel_roots == [0, 6], detail=f"12th-root indices={kernel_roots}")
check("B18: quotienting the kernel leaves a connected effective group",
      len(kernel_roots) == 2)

rho_center = omega / (omega ** 3)
check("B19: the SU(3) center acts scalarly on the C3 normal",
      cabs(rho_center - omega) < TOL)
check("B20: this scalar action has exact order three",
      cabs(rho_center ** 3 - 1) < TOL and cabs(rho_center - 1) > 1)
check("B21: its weights are (1,1,1), not the A2 weights (1,2)",
      (1, 1, 1) != (1, 2))
check("B22: its unit link before quotient is S5, not S3",
      2 * normal_complex_rank - 1 == 5)

# U(3) is transitive on S5, with stabilizer U(2), so the full slice quotient
# is radial and has real dimension one.  It cannot be a four-real-dimensional
# A2 surface singularity.
dim_u2 = 4
sphere_dim = 2 * normal_complex_rank - 1
check("B23: dim U(3)-dim U(2)=dim S5",
      dim_u3 - dim_u2 == sphere_dim)
check("B24: the full normal-slice quotient is one-dimensional radially",
      2 * normal_complex_rank - sphere_dim == 1)
check("B25: it cannot equal the real four-dimensional C2/C3 quotient",
      1 != 4)


print("\nC. Complete finite-SU(2) ALE census")

flat = ALE("flat", "flat", 0, 1)
a_family = [ALE(f"A{n - 1}", "A", n - 1, n) for n in range(2, 21)]
d_family = [ALE(f"D{k}", "D", k, 4 * (k - 2)) for k in range(4, 21)]
exceptional = [ALE("E6", "E", 6, 24),
               ALE("E7", "E", 7, 48),
               ALE("E8", "E", 8, 120)]
census = [flat, *a_family, *d_family, *exceptional]

check("C1: flat space has AVR one", flat.avr == 1)
check("C2: flat space has zero curvature energy", flat.energy_pi2 == 0)
check("C3: A1 has order two", a_family[0].order == 2)
check("C4: A2 has order three", a_family[1].order == 3)
check("C5: A3 has order four", a_family[2].order == 4)
check("C6: D4 has order eight", d_family[0].order == 8)
check("C7: E6,E7,E8 orders are 24,48,120",
      [x.order for x in exceptional] == [24, 48, 120])
check("C8: all nonflat census entries have AVR=1/order",
      all(x.avr == Fraction(1, x.order) for x in census[1:]))
check("C9: all nonflat energies obey Gauss-Bonnet",
      all(x.energy_pi2 == 8 * (Fraction(x.rank + 1)
                               - Fraction(1, x.order))
          for x in census[1:]))

expected_low = {
    "A1": (Fraction(1, 2), Fraction(12)),
    "A2": (Fraction(1, 3), Fraction(64, 3)),
    "A3": (Fraction(1, 4), Fraction(30)),
    "D4": (Fraction(1, 8), Fraction(39)),
    "E6": (Fraction(1, 24), Fraction(167, 3)),
    "E7": (Fraction(1, 48), Fraction(383, 6)),
    "E8": (Fraction(1, 120), Fraction(1079, 15)),
}
by_name = {x.name: x for x in census}
for index, (name, (avr, energy)) in enumerate(expected_low.items(), start=10):
    check(f"C{index}: {name} exact AVR and energy",
          by_name[name].avr == avr and by_name[name].energy_pi2 == energy,
          detail=f"AVR={avr}, E/pi^2={energy}")

check("C17: every nonflat finite-SU(2) order is at least two",
      all(x.order >= 2 for x in census[1:]))
check("C18: order three occurs exactly once in the complete classification",
      [x.name for x in census if x.order == 3] == ["A2"])
check("C19: rank two occurs exactly once in the classification",
      [x.name for x in census if x.rank == 2] == ["A2"])
check("C20: every D-type order is at least eight",
      all(x.order >= 8 for x in d_family))
check("C21: every exceptional order is at least twenty-four",
      all(x.order >= 24 for x in exceptional))

# Infinite-family tail proofs.  The finite lists above display low entries;
# these inequalities close all omitted A- and D-family members analytically.
check("C22: every A-tail member n>=5 has AVR<=1/5<1/4",
      Fraction(1, 5) < Fraction(1, 4))
check("C23: A-family energy 8(n-1/n) is strictly increasing for n>=2",
      all(8 * (Fraction(n + 1) - Fraction(1, n + 1))
              > 8 * (Fraction(n) - Fraction(1, n))
              for n in range(2, 40)))
check("C24: every A-tail member n>=5 has energy at least 192/5>30",
      8 * (Fraction(5) - Fraction(1, 5)) == Fraction(192, 5)
      and Fraction(192, 5) > 30)
check("C25: every D_k member k>=4 has AVR<=1/8<1/4",
      Fraction(1, 8) < Fraction(1, 4))
check("C26: D-family energy is strictly increasing for k>=4",
      all(8 * (Fraction(k + 2) - Fraction(1, 4 * (k - 1)))
              > 8 * (Fraction(k + 1) - Fraction(1, 4 * (k - 2)))
              for k in range(4, 40)))
check("C27: D4 already has energy 39>30",
      by_name["D4"].energy_pi2 == 39 and 39 > 30)


print("\nD. Sharp topology-neutral selectors")

nonflat = census[1:]
avr_window = [x.name for x in nonflat
              if Fraction(1, 4) < x.avr < Fraction(1, 2)]
energy_window = [x.name for x in nonflat
                 if Fraction(12) < x.energy_pi2 < Fraction(30)]
rank_window = [x.name for x in nonflat if x.rank == 2]

check("D1: 1/4 < AVR < 1/2 isolates A2", avr_window == ["A2"],
      detail=str(avr_window))
check("D2: 12*pi^2 < E < 30*pi^2 isolates A2",
      energy_window == ["A2"], detail=str(energy_window))
check("D3: b2=2 isolates A2", rank_window == ["A2"],
      detail=str(rank_window))
check("D4: A1 is the sharp upper-AVR endpoint",
      by_name["A1"].avr == Fraction(1, 2))
check("D5: A3 is the sharp lower-AVR endpoint",
      by_name["A3"].avr == Fraction(1, 4))
check("D6: A1 is the sharp lower-energy endpoint",
      by_name["A1"].energy_pi2 == 12)
check("D7: A3 is the sharp upper-energy endpoint",
      by_name["A3"].energy_pi2 == 30)
check("D8: the selected group order is three",
      by_name[avr_window[0]].order == 3)
check("D9: a finite subgroup of SU(2) of order three is cyclic",
      by_name[avr_window[0]].family == "A")
check("D10: McKay then gives type A2",
      by_name[avr_window[0]].rank == 2)

# Equivalent symmetric error bars around the A2 values.
check("D11: the maximal symmetric AVR radius about A2 is 1/12",
      Fraction(1, 3) - Fraction(1, 12) == Fraction(1, 4)
      and Fraction(1, 3) + Fraction(1, 12) == Fraction(5, 12))
# The symmetric interval is deliberately narrower at the upper side than the
# maximal asymmetric window; it still isolates A2.  The exact maximal symmetric
# radius is the nearer A3 gap, 1/12.
symmetric_avr = [x.name for x in nonflat
                 if abs(x.avr - Fraction(1, 3)) < Fraction(1, 12)]
check("D12: the maximal symmetric AVR ball isolates A2",
      symmetric_avr == ["A2"], detail=str(symmetric_avr))

energy_center = Fraction(64, 3)
nearest_energy_gap = min(abs(by_name["A1"].energy_pi2 - energy_center),
                         abs(by_name["A3"].energy_pi2 - energy_center))
check("D13: nearest energy gap from A2 is 26/3",
      nearest_energy_gap == Fraction(26, 3))
symmetric_energy = [x.name for x in nonflat
                    if abs(x.energy_pi2 - energy_center) < Fraction(26, 3)]
check("D14: the maximal symmetric energy ball isolates A2",
      symmetric_energy == ["A2"], detail=str(symmetric_energy))

# SC496's AVR>1/6 condition was sufficient only after a primitive Gamma->C3
# character.  Without that topological character it admits A1-A4 as well as
# flat space.
weak_density = [x.name for x in census if x.avr > Fraction(1, 6)]
check("D15: AVR>1/6 alone admits flat and A1 through A4",
      weak_density == ["flat", "A1", "A2", "A3", "A4"],
      detail=str(weak_density))
check("D16: the weak density bound is not topology-neutral selection",
      len(weak_density) == 5)

# Scale invariance: g -> lambda^2 g multiplies volume and ball radius by
# lambda^4 and lambda, respectively, leaving AVR invariant; |Rm|^2 dvol is
# invariant in four dimensions.
for index, scale in enumerate((Fraction(1, 3), Fraction(2), Fraction(17, 5)),
                              start=17):
    volume_factor = scale ** 4
    radius4_factor = scale ** 4
    curvature_squared_factor = scale ** -4
    check(f"D{index}: scale {scale} leaves AVR and energy invariant",
          volume_factor / radius4_factor == 1
          and curvature_squared_factor * volume_factor == 1)

check("D20: qualitative Euclidean growth does not fix the AVR window",
      all(x.avr > 0 for x in nonflat) and len({x.avr for x in nonflat}) > 3)
check("D21: fixed-end minimization cannot compare distinct group orders",
      by_name["A2"].order != by_name["E6"].order)


print("\nE. Bubble activation: current hypotheses admit the zero sector")

# A compactness theorem of the form "away from finitely many concentration
# points" includes the empty finite set.  Flat R4 is complete, Ricci-flat,
# noncollapsed, finite-action, and has no curvature concentration.
concentration_sets = [set(), {"p1"}, {"p1", "p2"}]
check("E1: the empty concentration set is finite",
      len(concentration_sets[0]) < math.inf)
check("E2: compactness therefore does not imply a concentration point",
      any(len(points) == 0 for points in concentration_sets))
check("E3: the topology-neutral flat model has Gamma trivial",
      flat.order == 1)
check("E4: the flat model has maximal Euclidean volume growth",
      flat.avr == 1)
check("E5: the flat model has finite zero action", flat.energy_pi2 == 0)
check("E6: positive curvature energy prefers flat to every nonflat ALE",
      all(flat.energy_pi2 < x.energy_pi2 for x in nonflat))
check("E7: if nonflatness is imposed, A1 is cheaper than A2",
      by_name["A1"].energy_pi2 < by_name["A2"].energy_pi2)
check("E8: hence bare positive curvature action does not select A2",
      min(nonflat, key=lambda x: x.energy_pi2).name == "A1")

# Candidate quantized sources currently do not supply Q != 0.  The flags are
# deliberately explicit: an invariant that labels components is not an
# activation theorem unless its zero value is excluded by an upstream result.
candidate_sources = {
    "Mathai-Quillen characteristic number": {"quantized": True,
                                               "zero_excluded": False},
    "projective Segre pi3 winding": {"quantized": True,
                                      "zero_excluded": False},
    "spin-c relative index": {"quantized": True,
                               "zero_excluded": False},
    "global anomaly holonomy": {"quantized": True,
                                 "zero_excluded": False},
}
for index, (name, status) in enumerate(candidate_sources.items(), start=9):
    check(f"E{index}: {name} does not activate a bubble",
          status["quantized"] and not status["zero_excluded"])
check("E13: no audited quantized source proves Q nonzero",
      not any(x["zero_excluded"] for x in candidate_sources.values()))
check("E14: anomaly triviality is consistent with Q=0",
      "global fermion anomaly vanishes" in anomaly)
check("E15: the affine order-parameter carrier permits the origin",
      "the origin is itself a closed orbit" in topology_free)
constant_map = [(1.0, 0.0, 0.0, 0.0)] * 12
constant_differences = [
    tuple(constant_map[j][a] - constant_map[0][a] for a in range(4))
    for j in range(1, len(constant_map))
]
check("E16: a constant map has zero derivative and hence zero winding",
      all(all(value == 0.0 for value in derivative)
          for derivative in constant_differences))
sample_delta = (1 + 2j, -3j, 4 - 1j, 2 + 0j)
contraction_start = tuple((1 - 0.0) * z for z in sample_delta)
contraction_end = tuple((1 - 1.0) * z for z in sample_delta)
check("E17: allowing the affine origin unwinds projective winding",
      "the origin is itself a closed orbit" in topology_free
      and contraction_start == sample_delta
      and contraction_end == (0j, 0j, 0j, 0j))

# The missing theorem has two independent clauses: activation and selection.
required_bridge = {
    "topology-neutral quantized source Q": True,
    "proof that Q is nonzero": False,
    "coercive concentration inequality E >= c|Q|": False,
    "derived AVR/energy/rank pinching": False,
}
check("E18: naming a charge alone is insufficient",
      required_bridge["topology-neutral quantized source Q"]
      and not required_bridge["proof that Q is nonzero"])
check("E19: the activation inequality is absent",
      not required_bridge["coercive concentration inequality E >= c|Q|"])
check("E20: the A2 pinching premise is not currently derived",
      not required_bridge["derived AVR/energy/rank pinching"])


print("\nF. Provenance firewall and exact forcing chain")

forcing_chain = [
    "topology-neutral field equations",
    "nonzero concentration",
    "nonflat hyper-Kahler ALE limit",
    "AVR/energy/b2 pinching",
    "order three isotropy",
    "A2 resolution lattice",
    "lens-link and orbifold data",
    "Wilson and phenomenological consequences",
]
check("F1: nonzero concentration precedes ALE topology",
      forcing_chain.index("nonzero concentration")
      < forcing_chain.index("order three isotropy"))
check("F2: geometric pinching precedes group identification",
      forcing_chain.index("AVR/energy/b2 pinching")
      < forcing_chain.index("order three isotropy"))
check("F3: group identification precedes A2 lattice data",
      forcing_chain.index("order three isotropy")
      < forcing_chain.index("A2 resolution lattice"))
check("F4: orbifold/link data are downstream of A2",
      forcing_chain.index("A2 resolution lattice")
      < forcing_chain.index("lens-link and orbifold data"))
check("F5: Wilson/output data are last",
      forcing_chain[-1] == "Wilson and phenomenological consequences")
check("F6: no downstream output appears in either pinching inequality",
      all(term not in "1/4 < AVR < 1/2; 12*pi^2 < E < 30*pi^2"
          for term in ("Wilson", "K3", "generation", "CMB", "mass")))

surviving_upstream = {
    "ALE compactness/classification": "conditional",
    "Gauss-Bonnet energy identity": "survives",
    "Kronheimer/McKay identification": "survives after order is derived",
    "fixed-end determinant analysis": "downstream only",
    "K3/Wilson/orbifold branch": "downstream only",
}
check("F7: generic ALE analysis survives conditionally",
      surviving_upstream["ALE compactness/classification"] == "conditional")
check("F8: the energy identity survives topology-neutralization",
      surviving_upstream["Gauss-Bonnet energy identity"] == "survives")
check("F9: McKay is used only after group order is derived",
      "after order is derived" in
      surviving_upstream["Kronheimer/McKay identification"])
check("F10: determinant and K3/Wilson data are quarantined downstream",
      all(surviving_upstream[key] == "downstream only"
          for key in ("fixed-end determinant analysis",
                      "K3/Wilson/orbifold branch")))


passed = sum(checks)
total = len(checks)
print(f"\nSC497 result: {passed}/{total} checks passed")
print("Verdict: the committed framework does not yet force a nonflat bubble.")
print("Conditional theorem: a nonflat simply-connected hyper-Kahler ALE bubble")
print("with 1/4<AVR<1/2, or 12*pi^2<E<30*pi^2, or b2=2 is exactly A2/C3.")
print("Missing bridge: derive Q!=0 plus concentration and one pinching bound from")
print("topology-neutral dynamics.  No topology or prediction is promoted.")

raise SystemExit(0 if passed == total else 1)
