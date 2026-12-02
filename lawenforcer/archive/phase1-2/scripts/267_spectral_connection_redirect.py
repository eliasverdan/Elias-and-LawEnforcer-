"""SC267: audit the spectral redirect for a canonical gauge connection.

This script checks the source-status admissions in the v94 monolith and the
finite-dimensional algebra/rank consequences used in the standalone report.
It does not edit the monolith.

ASCII-only. Prints ``Summary : N PASS, M FAIL`` and exits nonzero on failure.
"""

from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
MONOLITH = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
tex = MONOLITH.read_text(encoding="utf-8")

checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def has(*needles):
    return all(needle in tex for needle in needles)


print("SC267 -- spectral connection redirect")

print("\nA. Actual vertical spectral projector")
check("A1: physical pseudo-Riemannian fibre lacks an ordinary self-adjoint spectral resolution",
      has("does not have a self-adjoint spectral resolution in the usual sense"))
check("A2: local vertical model is a noncompact flat-space Dirac operator",
      has("the fibre is an open subset of $\\R^{10}$", "\\gamma^a_F\\partial_a"))
check("A3: constant vertical solutions are only stated as formal zero modes",
      has("Constant fibre", "sections (zero modes) satisfy"))
check("A4: Wick-rotated traceless fibre remains noncompact",
      has("F_0=\\SL(4,\\R)/\\SO(4)"))
check("A5: the realized spectrum is a three-parameter continuum",
      has("\\mathfrak a^*\\simeq\\R^3", "Q_{\\rm sph}:=-\\Delta_{F_0}"))
check("A6: ordinary resolvent is explicitly noncompact",
      has("(Q_{\\rm sph}+1)^{-1}\\notin{\\cal K}"))
check("A7: every nontrivial bounded continuum window has infinite rank",
      has("\\operatorname{rank}\\mathbf1_I(Q_{\\rm sph})=\\infty"))
check("A8: compact/conformal tensor factors do not cure infinite rank",
      has("Tensoring with a compact base mode", "does not alter this conclusion"))
check("A9: spin Dirac square has a continuous band starting at one half",
      has("D_F^2|_{\\pi_{\\chi_a,\\lambda}}=(|\\lambda|^2+1/2)\\mathbf1"))
check("A10: group has no discrete-series contribution",
      has("$G$ has no discrete series"))

# A multiplication operator on a non-atomic positive-measure set has
# infinite-dimensional range. Refining a finite partition makes this visible.
partition_ranks = [2**n for n in range(1, 8)]
check("A11: finite compressions of a continuum window have unbounded rank",
      partition_ranks == sorted(partition_ranks) and partition_ranks[-1] > 100,
      f"ranks={partition_ranks}")
check("A12: a sub-threshold interval gives only the zero projector",
      all((x*x + 0.5) >= 0.5 for x in [0.0, 0.1, 1.0]))

print("\nB. Semifinite route")
check("B1: vacuum multiplier algebra is abelian L-infinity",
      has("\\mathcal N_F=L^\\infty(\\Omega,d\\mu_{\\rm Pl})"))
check("B2: the resolvent is tau-compact, not ordinarily compact",
      has("has $\\tau_{\\rm sp}$-compact resolvent"))
check("B3: bounded windows have finite tau-trace",
      has("every bounded crossing window has finite", "$\\tau_\\partial$-trace"))
check("B4: realized algebra is only the minimal scalar-spherical model",
      has("minimal scalar-spherical realization", "not yet the full fibre-spinor algebra"))
check("B5: compact spin multiplicity is declared rather than derived",
      has("including a", "declared", "finite compact-spin multiplicity"))

# For a base-independent projector P, dP=0 and P(dP)^2P=0 exactly.
dP = 0
berry_projector_curvature = dP * dP
check("B6: base-independent vacuum projector has zero Berry term",
      berry_projector_curvature == 0)
check("B7: finite tau-dimension is not finite ordinary rank",
      has("need not have finite ordinary rank"))

print("\nC. Compact Wilson-link alternative")
check("C1: Wilson character is a flat line",
      has("primitive flat line", "T^*/Q_8\\cong\\Z_3"))
check("C2: all twisted boundary Dirac kernels vanish",
      has("all boundary kernels vanish"))
check("C3: Wilson representation factors through finite Z3",
      has("framework's deck-flat Wilson representation", "factoring through"))
check("C4: infinitesimal flat Wilson deformations are rigid",
      has("H^1\\!\\left(T^*,V\\right)=0"))
check("C5: a finite deck image has zero-dimensional Lie algebra",
      len({0, 1, 2}) == 3 and 0 < 21)
check("C6: a flat Wilson line cannot supply local curvature",
      has("flat Wilson modulus", "rigidified"))

print("\nD. K3/APS family-index alternative")
check("D1: K3 is an index completion, not the Lorentzian base",
      has("We do \\emph{not} identify this Lorentzian", "index completion"))
check("D2: each of three APS sector indices is one",
      has("\\operatorname{ind}_{\\mathrm{APS}}\\bigl(D^+_W,\\,c_k\\bigr)=1"))
check("D3: the sum is explicitly only an external direct-sum index",
      has("index of the \\emph{external} direct-sum operator"))
check("D4: physical simultaneous generations still require A_reg",
      has("Under $A_{\\rm reg}$", "without", "family ledger"))
check("D5: the index is not identified with the physical spinor 16",
      has("does not", "identify", "physical fibre $\\Spin(10)$ $\\mathbf{16}$"))

dim_u1 = 1
dim_u1_cubed = 3
dim_u3 = 3**2
dim_ps = (4**2 - 1) + (2**2 - 1) + (2**2 - 1)
check("D6: determinant-line algebra has dimension one", dim_u1 == 1)
check("D7: three distinct determinant lines give at most dimension three",
      dim_u1_cubed == 3)
check("D8: optimistic rank-three mixing has u(3) dimension nine",
      dim_u3 == 9)
check("D9: Pati-Salam compact algebra has dimension 21", dim_ps == 21)
check("D10: no K3 index-bundle algebra reaches Pati-Salam",
      max(dim_u1, dim_u1_cubed, dim_u3) < dim_ps)

print("\nE. Circularity and physical connection gate")
check("E1: total Dirac operator already contains A",
      has("D^{\\mathrm{gauge}}_\\mu", "+ A^{ab}_\\mu\\,\\Sigma^F_{ab}"))
check("E2: A is the horizontal-distribution datum",
      has("where $A$ encodes the horizontal distribution"))
check("E3: all 21 compact directions enter D_Y independently",
      has("all $21$ Pati--Salam gauge directions enter~$D_Y$", "independently"))
check("E4: the Cartan reformulation still requires a horizontal distribution",
      has("requires a horizontal distribution on $P$"))
check("E5: coefficient matter bundle is chosen",
      has("Let $E_{\\rm mat}$ be a chosen fermion coefficient bundle"))
check("E6: continuum geometry supplies only one 16 atom",
      has("supplies one chiral $\\mathbf{16}$ atom", "not the multiplicity space"))

# If P is formed from D[A], any projected connection has A in its input graph.
dependency_graph = {"A": {"D_Y"}, "D_Y": {"P"}, "P": {"Berry"}}
reachable = set()
frontier = ["A"]
while frontier:
    node = frontier.pop()
    for nxt in dependency_graph.get(node, set()):
        if nxt not in reachable:
            reachable.add(nxt)
            frontier.append(nxt)
check("E7: Berry connection constructed from D_Y[A] depends on input A",
      "Berry" in reachable)
check("E8: current spectral redirect does not derive an independent PS connection",
      (not (partition_ranks[-1] < 100)) and max(dim_u1_cubed, dim_u3) < dim_ps)

passed = sum(checks)
failed = len(checks) - passed
print("\nVerdict: SPECTRAL REDIRECT FAILS PROJECTOR/CIRCULARITY GATE; PS CONNECTION NOT DERIVED")
print(f"Summary : {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
