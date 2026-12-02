#!/usr/bin/env python3
"""Gate 597 -- restricted microlocal Lorentzian spectral action.

Preregistered in
RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md before this
file was written or run.

The certificate uses only the Python standard library plus the repository's
standard reporting helper. It checks programme/source boundaries and exact
four-dimensional coefficient arithmetic. Analytic and microlocal theorems
are reported as sourced assertions, not as finite computations.

Hard stop: nothing here applies to the full multi-time Y or to the physical
curved-fibre Krein--Dirac expression.
"""
from __future__ import annotations

from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def text(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def phrase(src: str, value: str) -> bool:
    return norm(value).lower() in norm(src).lower()


def symmetric_antisymmetric_contraction(metric, two_form) -> Q:
    return sum(
        metric[mu][nu] * two_form[mu][nu]
        for mu in range(len(metric))
        for nu in range(len(metric))
    )


c = Cert(
    "597",
    "restricted microlocal Lorentzian spectral action",
    scope=(
        "Four-dimensional base-EFT scalar/Dirac-square trace densities and "
        "their hypothesis map. No global trace, BV supertrace, or full-Y claim."
    ),
)

gate = text("RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md")
contract = text("FOUNDATION_CONTRACT_v94.md")
g587 = text("CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md")
g591 = text("PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md")
g255 = text("LORENTZIAN_DOMAIN_HADAMARD_GATE_v94.md")
g256 = text("LOCAL_CAUSAL_RENORMALIZATION_GATE_v94.md")
selection = text("RELATIVE_VACUUM_LORENTZIAN_EFT_SELECTION_v94.md")
g270 = text("FIXED_DOMAIN_SPECTRAL_ACTION_GATE_v94.md")
bv = text("CLASSICAL_BV_CLOSURE_GATE_v94.md")


c.section("T0 -- preregistration, contract and hard-stop scope")
c.check(
    "Gate 597 was preregistered before certificate execution",
    phrase(gate, "preregistered before execution of")
    and "scripts/597_restricted_microlocal_lorentzian_spectral_action.py"
    in gate,
)
c.check(
    "all four exits and all nine kill rules were registered",
    all(
        value in gate
        for value in (
            "EXIT B -- restricted full base-EFT theorem",
            "EXIT R -- restricted scalar or single-operator density only",
            "EXIT N -- no applicable base theorem",
            "EXIT F -- certificate/source failure",
            "Kill K0",
            "Kill K1",
            "Kill K2",
            "Kill K3",
            "Kill K4",
            "Kill K5",
            "Kill K6",
            "Kill K7",
            "Kill K8",
        )
    ),
)
c.check(
    "the registered gate is base-X-only and hard-stops before full Y",
    "four-dimensional" in gate
    and "base-EFT" in gate
    and "No outcome of this gate licenses" in gate
    and "full multi-time" in gate
    and "If the theorem reaches only an on-diagonal" in gate,
)
c.check(
    "contract S0-KREIN keeps the fibre canonical-operator obstruction",
    "S0-KREIN" in contract
    and phrase(contract, "does not determine a")
    and phrase(contract, "invariant positive Hilbert majorant")
    and phrase(contract, "No spectrum, kernel, zero-mode or mass theorem follows"),
)
c.check(
    "contract S1-SA still requires domain, cutoff and trace prescription",
    "S1-SA" in contract
    and phrase(
        contract,
        "a compatible fundamental symmetry/Hilbert topology and closed domain",
    )
    and phrase(contract, "the cutoff data")
    and phrase(contract, "trace or relative-determinant prescription"),
)
c.check(
    "contract S3-LOR still denies a general absolute Lorentzian trace",
    "S3-LOR" in contract
    and phrase(contract, "A general absolute Lorentzian spectral trace")
    and phrase(contract, "do not establish a global absolute trace"),
)
c.check(
    "Gates 587/591 forbid importing an unresolved fibre operator",
    phrase(g587, "leaves the physical operator/domain open")
    and phrase(g587, "no comparison theorem currently transfers")
    and phrase(g591, "No invariant positive majorant exists")
    and phrase(g591, "no more general invariant positive Hermitian form"),
)


c.section("T1 -- actual surviving base-EFT operator facts")
c.check(
    "Gate 255 fixes an admissible globally hyperbolic class",
    phrase(g255, "admissible EFT background class")
    and phrase(g255, "oriented, time-oriented, spin and globally hyperbolic")
    and phrase(g255, "space-compact relative to the SC247 diagonal vacuum"),
)
c.check(
    "the common BV test domain is compactly supported smooth sections",
    "mathcal D_0" in g255 and "Gamma_c^\\infty(X,E_{\\rm BV})" in g255,
)
c.check(
    "boson and ghost blocks have scalar wave principal symbol",
    "g^{\\mu\\nu}(x)k_\\mu k_\\nu\\,\\mathbf 1_{E_b}" in g255
    and phrase(g255, "Hence these blocks are normally hyperbolic"),
)
c.check(
    "fermion blocks are only asserted pre/Green hyperbolic here",
    phrase(g255, "fermion blocks are Dirac type")
    and phrase(g255, "prenormally/Green hyperbolic"),
)
c.check(
    "Gate 255 constructs causal/Hadamard data, not a fibre trace",
    phrase(g255, "unique retarded and advanced Green maps")
    and phrase(g255, "The Hadamard singularity is local")
    and phrase(g255, "no absolute fibre heat trace is required"),
)
c.check(
    "local causal renormalization is density/local-jet based",
    phrase(g256, "uses the Hadamard singularity and local jets")
    and phrase(
        g256,
        "does not use an absolute trace over the noncompact metric fibre",
    ),
)
c.check(
    "quantum BRST Ward closure remains conditional on anomaly",
    phrase(g256, "BRST Ward identities when the anomaly class")
    and phrase(g256, "Condition 9 is intentionally not assumed here"),
)
c.check(
    "classical BV closure is not mislabeled as analytic supertrace closure",
    phrase(bv, "preserves the master equation")
    and phrase(
        gate,
        "using classical BV closure as an analytic supertrace theorem",
    ),
)


c.section("T2 -- exact four-dimensional pole/order bookkeeping")
n = 4
raw_complex_power_poles = list(range(n // 2, 0, -1))
gamma_weighted_orders = [n - 2 * k for k in range(3)]
c.check("the base dimension is even and equals four", n == 4 and n % 2 == 0)
c.check(
    "the unweighted complex-power diagonal has positive poles alpha=2,1",
    raw_complex_power_poles == [2, 1],
    str(raw_complex_power_poles),
)
c.check(
    "the first three spectral-action orders are Lambda^4,Lambda^2,Lambda^0",
    gamma_weighted_orders == [4, 2, 0],
    str(gamma_weighted_orders),
)
c.check(
    "the Yang--Mills term is an a4/u2-level constant term in four dimensions",
    gamma_weighted_orders[2] == 0 and 2 * 2 == n,
)

# At a2/u1 order, tr_spin(gamma^mu gamma^nu) is symmetric in mu,nu.
# Its contraction with an antisymmetric gauge two-form vanishes exactly.
eta = [
    [Q(-1), Q(0), Q(0), Q(0)],
    [Q(0), Q(1), Q(0), Q(0)],
    [Q(0), Q(0), Q(1), Q(0)],
    [Q(0), Q(0), Q(0), Q(1)],
]
f = [[Q(0) for _ in range(4)] for _ in range(4)]
values = [Q(2), Q(-3), Q(5), Q(7), Q(-11), Q(13)]
for value, (i, j) in zip(
    values,
    ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)),
):
    f[i][j], f[j][i] = value, -value
c.check(
    "the traced linear Clifford-curvature contraction cannot be F^2",
    symmetric_antisymmetric_contraction(eta, f) == 0,
)


c.section("T3 -- exact existing local Yang--Mills normalization")
# Gate 270 uses tr_spin(E_F^2)=-2 tr(F^2) and
# tr_spin(Omega_F^2)=4 tr(F^2).
heat_numerator = Q(180) * Q(-2) + Q(30) * Q(4)
heat_factor = heat_numerator / Q(360)
coefficient_before_pi2 = heat_factor / Q(16)
c.check(
    "the local a4 spin trace coefficient is exactly -1/(24 pi^2)",
    heat_numerator == -240
    and heat_factor == Q(-2, 3)
    and coefficient_before_pi2 == Q(-1, 24),
    f"numerator={heat_numerator}, coefficient/pi^-2={coefficient_before_pi2}",
)

dynkin = {
    "SU(4)": Q(2) * Q(1, 2) + Q(2) * Q(1, 2),
    "SU(2)_L": Q(4) * Q(1, 2),
    "SU(2)_R": Q(4) * Q(1, 2),
}
c.check(
    "all three Pati--Salam factors have Dynkin index two on S+",
    dynkin
    == {"SU(4)": Q(2), "SU(2)_L": Q(2), "SU(2)_R": Q(2)},
    str(dynkin),
)
per_factor_before_pi2 = Q(2) * Q(1, 24)
inverse_coupling_before_pi2 = Q(4) * per_factor_before_pi2
c.check(
    "Gate 270's local coefficients are M/(12 pi^2) and g^-2=M/(3 pi^2)",
    per_factor_before_pi2 == Q(1, 12)
    and inverse_coupling_before_pi2 == Q(1, 3),
)
c.check(
    "the exact formulas occur in the fixed-domain local gate",
    "\\frac1{24\\pi^2}" in g270
    and "\\frac{\\mathcal M_\\chi(\\Lambda)}{12\\pi^2}" in g270
    and "\\frac{\\mathcal M_\\chi(\\Lambda)}{3\\pi^2}" in g270,
)
c.check(
    "Gate 270 labels this object a local relative spectral density",
    phrase(g270, "Consequently the local relative spectral density contains"),
)


c.section("T4 -- preregistered applicability matrix")
allowed = {
    "PROVED",
    "CONDITIONAL",
    "PLAUSIBLE EXTENSION",
    "OPEN",
    "INAPPLICABLE",
}
matrix = [
    ("H1", "X", "PROVED",
     "the programme base is four-dimensional and Lorentzian"),
    ("H2", "P_BV and D", "PROVED",
     "two-derivative blocks are normal or prenormally hyperbolic"),
    ("H3a", "P_sc on B_DW", "CONDITIONAL",
     "ESA follows from the restricted asymptotic theorem"),
    ("H3b", "generic P_BV on B_adm", "OPEN",
     "causal well-posedness does not prove spacetime-L2 ESA"),
    ("H4", "background inclusion", "CONDITIONAL",
     "B_DW is a strict added scattering/ultrastatic/nontrapping restriction"),
    ("H5", "P_sc on B_DW", "CONDITIONAL",
     "uniform Feynman resolvent exists only on the named restricted class"),
    ("H6a", "finite matrix P_BV", "PLAUSIBLE EXTENSION",
     "scalar principal symbol is not a published systems theorem"),
    ("H6b", "-Dirac^2", "CONDITIONAL",
     "2024 preprint only for small nontrapping scattering perturbations"),
    ("H7", "graded BV supertrace", "OPEN",
     "no common BRST complex-power/cancellation theorem is cited"),
    ("H8", "diagonal trace density", "CONDITIONAL",
     "restricted scalar theorem and narrower Dirac-square preprint"),
    ("H9", "global trace/determinant", "OPEN",
     "no trace-class or spacetime-integrability theorem"),
    ("H10", "Lorentzian Pati--Salam F^2 coefficient", "OPEN",
     "the cited Dirac preprint computes a2, not four-dimensional a4"),
    ("H11", "full multi-time Y", "INAPPLICABLE",
     "outside gate and blocked by S0/S1/S3 plus Gate 591"),
]
c.check(
    "every matrix status is one of the preregistered statuses",
    all(status in allowed for _, _, status, _ in matrix),
)
c.check(
    "the matrix covers every registered hypothesis H1 through H11",
    all(
        any(row[0] == h or row[0].startswith(h) for row in matrix)
        for h in [f"H{i}" for i in range(1, 12)]
    ),
)
status = {row[0]: row[2] for row in matrix}
c.check(
    "the BV supertrace, global trace, and Yang--Mills bridges stay open",
    status["H7"] == status["H9"] == status["H10"] == "OPEN",
)
c.check(
    "the scalar theorem is conditional rather than generic",
    status["H3a"] == "CONDITIONAL" and status["H3b"] == "OPEN",
)
c.check(
    "the base/fibre/full-Y boundary is explicit in the matrix",
    status["H11"] == "INAPPLICABLE",
)


c.section("T5 -- primary-source theorem assertions")
c.assert_(
    "Dang--Wrochna prove scalar on-diagonal complex-power meromorphy on even globally hyperbolic nontrapping Lorentzian scattering spaces, with the complete ultrastatic case also covered",
    "Dang--Wrochna, JEMS 27 (2025), Theorem 1.1 and Remark 1.2, "
    "doi:10.4171/JEMS/1389",
)
c.assert_(
    "their scalar spectral-action expansion uses an i-epsilon prescription and a restricted Schwartz class with Fourier transform in the positive half-line",
    "Dang--Wrochna, JEMS 27 (2025), Theorems 1.3 and 8.4, "
    "doi:10.4171/JEMS/1389",
)
c.assert_(
    "the JEMS paper explicitly does not treat functions of Dirac operators or generalizations needed for the whole Standard Model",
    "Dang--Wrochna, JEMS 27 (2025), p. 978, "
    "doi:10.4171/JEMS/1389",
)
c.assert_(
    "compactly supported perturbations of complete static spacetimes give scalar ESA and a uniform Feynman resolvent under Hypothesis 1.1",
    "Wrochna--Zeitoun, Theorems 1.2--1.3, arXiv:2204.08767; "
    "doi:10.1007/978-3-031-24311-0_1",
)
c.assert_(
    "global hyperbolicity and geodesic completeness alone do not imply essential self-adjointness of the Klein--Gordon operator",
    "Kaminski, Ann. Henri Poincare 23 (2022), 4409--4427, "
    "doi:10.1007/s00023-022-01201-0",
)
c.assert_(
    "a weaker local Hadamard-parametrix zeta analogue holds generally without the global Feynman condition, but is not a global operator complex power",
    "Dang--Wrochna, J. Ecole polytechnique 9 (2022), pp. 1248--1249, "
    "doi:10.5802/jep.205",
)
c.assert_(
    "the 2024 Dirac preprint proves diagonal meromorphic zeta density for -Dirac^2 only on small/nontrapping Lorentzian scattering perturbations with its stated auxiliary-positive-product and resonance-contour hypotheses",
    "Dang--Vasy--Wrochna, Theorems 1.1--1.2 and Definition 5.3, "
    "arXiv:2412.12714v1",
)
c.assert_(
    "that Dirac preprint computes the a2/u1 scalar-curvature plus Clifford-contracted twisting-curvature residue, not a stated four-dimensional a4 F^2 coefficient",
    "Dang--Vasy--Wrochna, Theorem 5.7 and Remark 5.8, "
    "arXiv:2412.12714v1",
)


c.section("T6 -- trace, BRST and ledger consequences")
c.check(
    "the selected programme branch is already local and density-valued",
    phrase(
        selection,
        "local, relative-vacuum Lorentzian effective field theory",
    )
    and phrase(
        selection,
        "not as an exact theory defined by an absolute spectral trace",
    )
    and phrase(selection, "global trace does not exist"),
)
c.check(
    "the density/global-trace distinction is registered in Gate 597",
    phrase(gate, "The first is local")
    and phrase(
        gate,
        "require independent convergence or relative trace-class control",
    ),
)
c.check(
    "no global contract input is removed by the restricted theorem",
    phrase(
        gate,
        "whether any input is removed rather than merely exchanged",
    )
    and "S1-SA" in contract
    and "S3-LOR" in contract,
)

full_base_theorem = False
restricted_single_operator_density = True
global_trace = False
brst_supertrace = False
lorentzian_ym_a4 = False
full_y_applicability = False

c.check(
    "EXIT B is rejected",
    not (full_base_theorem and brst_supertrace and lorentzian_ym_a4),
)
c.check(
    "EXIT R is selected",
    restricted_single_operator_density
    and not full_base_theorem
    and not global_trace
    and not lorentzian_ym_a4
    and not full_y_applicability,
)
c.kill(
    "K2 -- scalar theorem silently promoted to complete matrix BV Hessian",
    fired=True,
    detail="published JEMS theorem is scalar; systems bridge remains open",
)
c.kill(
    "K5 -- classical BV closure promoted to analytic supertrace theorem",
    fired=True,
    detail="no common complex-power supertrace or doublet-cancellation theorem",
)
c.kill(
    "K6 -- diagonal density called a global trace",
    fired=True,
    detail="noncompact spacetime integration/trace class is not proved",
)
c.kill(
    "K7/K8 -- a2 twist or O(Lambda^0) remainder called the YM a4 theorem",
    fired=True,
    detail="the Lorentzian F^2 coefficient remains an analytic bridge",
)
c.kill(
    "H11 -- restricted base theorem promoted to full multi-time Y",
    fired=True,
    detail="hard stop applied; Gates 587/591 and S0/S1/S3 are unchanged",
)

c.determine(
    "direct published positive result",
    "scalar local zeta/spectral-action density on a strict DW background class",
)
c.determine(
    "narrower Dirac evidence",
    "conditional 2024 preprint for -Dirac^2 on small nontrapping scattering backgrounds",
)
c.determine(
    "full base-EFT bridge",
    "open for a common finite-matrix/BV functional calculus and BRST supertrace",
)
c.determine(
    "Yang--Mills normalization",
    "exact in the existing Euclidean/Wick local a4 gate; not yet a Lorentzian theorem",
)
c.determine(
    "ledger effect",
    "no global input removed; scalar AX-SA is discharged only after imposing B_DW",
)
c.determine(
    "next analytic target",
    "BRST-compatible finite-rank normally-hyperbolic complex powers and a4 supertrace density on one common restricted background class",
)

exit_line = (
    "EXIT R -- RESTRICTED SCALAR/SINGLE-DIRAC-SQUARE LOCAL DENSITY ONLY; FULL BV SUPERTRACE, GLOBAL TRACE, AND LORENTZIAN YM a4 OPEN"
    if c.failed == 0
    else "EXIT F -- CERTIFICATE OR SOURCE-BOUNDARY FAILURE"
)
raise SystemExit(c.report(exit_line))
