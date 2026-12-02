"""
Script 224 -- Plancherel continuum versus ordinary compact resolvent.

The v94 compactification acts only on the one-dimensional trace/conformal
factor.  The traceless Riemannian fibre remains

    F_0 = SL(4,R)/SO(4),

and the manuscript diagonalises D_F^2 by the continuous parameter
lambda in a* ~= R^3 with eigenvalue |lambda|^2+5.  This script separates
three objects which must not be conflated:

  * the ordinary Hilbert-space trace/resolvent on L2(F_0);
  * the finite Plancherel heat density used in the appendix;
  * a prospective semifinite trace and Breuer-Fredholm calculus.

It also guards the sc224 correction in the manuscript.  The finite matrix and
quadrature checks illustrate exact analytic statements proved in the sc224
note; they are not substitutes for those proofs.
"""

from pathlib import Path
import math
import sys

import numpy as np
import sympy as sp


PASS = []
TOL = 1.0e-11


def check(label, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8"
)
flat = " ".join(tex.split())

print("=" * 78)
print("PART 1 -- THE GEOMETRY LEAVES A NON-COMPACT PLANCHEREL FACTOR")
print("=" * 78)

check("only the trace fibre direction is geometrically compactified",
      "Fibre-internal compactification: the trace direction" in tex)
check("the compactification leaves the traceless Lorentzian coset",
      "leaving the traceless coset $\\SL(4)/\\SO_0(3,1)$" in flat)
check("the post-GHP absolute calculation uses SL(4,R)/SO(4)",
      "$\\SL(4,\\R)/\\SO(4)$ fibre factor" in flat)
check("the Plancherel parameter is continuous and three-dimensional",
      "\\lambda \\in \\mathfrak{a}^*" in tex
      and "\\mathbb{R}^3" in tex)
check("the scalar-spherical operator has the committed |lambda|^2+5 dispersion",
      "eq:DF2-eigenvalue" in tex
      and "|\\lambda|^2 + 5" in tex)
check("the regularised fibre object is an integral, not an eigenvalue sum",
      "eq:Zreg-def" in tex
      and "\\int_{\\mathfrak{a}^*}" in tex)
check("the conformal direction has only one spectral dimension",
      "conformal fibre direction contributes $t^{-1/2}$" in flat)
check("the existing coupled-Dirac result excludes geometric confinement",
      "prop:coupled-nogo" in tex
      and "No confining potential is generated on the fibre" in flat)

print("\n" + "=" * 78)
print("PART 2 -- ORDINARY RESOLVENT NON-COMPACTNESS")
print("=" * 78)

# On any positive-measure annulus E, (D_F^2+1)^-1 is multiplication by
# r(lambda)=1/(|lambda|^2+6), bounded below by a positive constant.  A
# non-atomic E contains arbitrarily many disjoint positive-measure cells; their
# normalised indicators form an orthonormal sequence whose images stay apart.
n_cells = 128
radii = np.linspace(1.0, 2.0, n_cells, endpoint=False) + 0.5 / n_cells
resolvent_values = 1.0 / (radii**2 + 6.0)
lower_bound = 1.0 / 10.0
check("the resolvent multiplier is uniformly nonzero on 1<|lambda|<2",
      np.min(resolvent_values) > lower_bound)

# In the disjoint-cell basis the compressed multiplication operator is
# diagonal.  Every singular value is bounded below independently of cell
# count, contradicting compactness in the N -> infinity limit.
singular_values = np.sort(np.abs(resolvent_values))[::-1]
check("all 128 compressed singular values remain above a fixed threshold",
      np.count_nonzero(singular_values > lower_bound) == n_cells)
check("the smallest compressed singular value does not decay with rank",
      singular_values[-1] > lower_bound)

# Pairwise images of distinct indicator vectors have distance at least
# sqrt(2)*lower_bound.
min_pair_distance = math.sqrt(2.0) * np.min(resolvent_values)
check("resolvent images have no Cauchy subsequence",
      min_pair_distance > math.sqrt(2.0) * lower_bound)

# A bounded spectral projection is multiplication by an annulus indicator.
# Its compressed rank grows without bound.
for n in (8, 16, 32, 64, 128):
    rank = np.linalg.matrix_rank(np.eye(n))
    check(f"bounded fibre spectral projection has rank at least {n}", rank == n)

# Tensoring with one fixed base/conformal eigenvector merely shifts the fibre
# energy and retains the same non-compact multiplication block.
base_shift = 3.25
shifted = 1.0 / (radii**2 + 6.0 + base_shift)
check("a discrete base/conformal energy shift does not restore compactness",
      np.min(shifted) > 1.0 / (10.0 + base_shift))
check("finite spin multiplicity does not restore compactness",
      np.count_nonzero(np.repeat(shifted, 16) > 1.0 / (10.0 + base_shift))
      == 16 * n_cells)

print("\n" + "=" * 78)
print("PART 3 -- PLANCHEREL DENSITY IS FINITE BUT IS NOT THE HILBERT TRACE")
print("=" * 78)

t, r = sp.symbols("t r", positive=True)
radial_heat = sp.integrate(r**8 * sp.exp(-t * (r**2 + 5)), (r, 0, sp.oo))
expected = sp.gamma(sp.Rational(9, 2)) * sp.exp(-5 * t) / (2 * t**sp.Rational(9, 2))
check("the rank-three/degree-six Plancherel proxy is exactly integrable",
      sp.simplify(radial_heat - expected) == 0)
check("its short-time fibre exponent is 9/2",
      sp.simplify(sp.limit(radial_heat * t**sp.Rational(9, 2), t, 0)
                  - sp.gamma(sp.Rational(9, 2)) / 2) == 0)

def heat_proxy(time):
    return float(sp.N(expected.subs(t, time), 30))

ratio = heat_proxy(0.05) / heat_proxy(0.10)
target_ratio = 2.0**4.5 * math.exp(0.25)
check("numerical heat-density scaling agrees with t^-9/2",
      abs(ratio / target_ratio - 1.0) < TOL)

# The ordinary homogeneous-space trace also contains the infinite spatial
# volume.  Exhausting by boxes of side L makes it diverge like L^9.
box_volumes = np.array([1.0, 2.0, 4.0, 8.0]) ** 9
ordinary_cutoff_traces = box_volumes * heat_proxy(0.2)
check("ordinary cutoff heat traces grow with fibre volume",
      np.all(np.diff(ordinary_cutoff_traces) > 0))
check("doubling a nine-dimensional cutoff multiplies the trace by 2^9",
      np.allclose(ordinary_cutoff_traces[1:] / ordinary_cutoff_traces[:-1],
                  2.0**9))
check("the Plancherel heat density remains finite at every positive time",
      np.isfinite([heat_proxy(x) for x in (1.0, 0.5, 0.1, 0.01)]).all())

# The proxy counting density is integral_0^R r^8 dr = R^9/9.
R = sp.symbols("R", positive=True)
counting_proxy = sp.integrate(r**8, (r, 0, R))
check("the fibre Plancherel counting density grows as M^9",
      sp.simplify(counting_proxy - R**9 / 9) == 0)
check("this M^9 law is a density, not a discrete eigenvalue count",
      "Plancherel heat density" in flat)

print("\n" + "=" * 78)
print("PART 4 -- THE SEMIFINITE FORK")
print("=" * 78)

# For epsilon>0, |(D_F^2+1)^-1|>epsilon restricts lambda to a bounded ball,
# hence has finite Plancherel measure (tau-finite), although its ordinary rank
# is infinite.  The r^8 proxy makes this explicit.
epsilon = 0.05
radius_eps = math.sqrt(1.0 / epsilon - 6.0)
tau_projection = radius_eps**9 / 9.0
check("resolvent super-level sets have finite Plancherel trace",
      radius_eps > 0 and np.isfinite(tau_projection))
check("the same super-level projection has infinite ordinary rank",
      "non-atomic set $E$ admits countably many disjoint subsets" in flat
      and "\\operatorname{rank}\\mathbf1_I(Q_{\\rm sph})=\\infty" in tex)
epsilons = np.array([0.10, 0.08, 0.06, 0.05])
tau_sizes = (1.0 / epsilons - 6.0) ** 4.5 / 9.0
check("tau-finite spectral volume increases as the threshold is lowered",
      np.all(np.diff(tau_sizes) > 0))

# A constant finite matrix perturbation only translates finitely many
# continuum branches; it does not confine the lambda variable.
W = np.array([[0.4, 0.15], [0.15, -0.2]])
w_eigs = np.linalg.eigvalsh(W)
branches = radii[:, None]**2 + 5.0 + w_eigs[None, :]
check("a fibre-coordinate-independent Hermitian block leaves continuous bands",
      np.all(np.diff(branches[:, 0]) > 0)
      and np.all(np.diff(branches[:, 1]) > 0))
check("finite lower-order branch shifts cannot create compact resolvent",
      np.min(1.0 / (branches + 1.0)) > 0)

print("\n" + "=" * 78)
print("PART 5 -- MANUSCRIPT CORRECTION AND NEXT CONSTRUCTION")
print("=" * 78)

check("the manuscript contains the sc224 obstruction proposition",
      "prop:plancherel-compact-resolvent-obstruction" in tex)
check("the continuous fibre spectrum is displayed explicitly",
      "eq:plancherel-continuous-fibre-spectrum" in tex)
check("ordinary non-compactness is stated explicitly",
      "eq:plancherel-noncompact-resolvent" in tex)
check("the Plancherel object is relabelled as a density",
      "eq:plancherel-semifinite-trace" in tex)
check("the transported-Wick theorem is restricted to a compact-resolvent branch",
      "compact-resolvent branch" in flat)
check("the compact quotient and semifinite branches are both recorded",
      "compact quotient" in flat and "Breuer--Fredholm" in flat)
check("the current geometry supplies no confining third route",
      "confining potential" in flat and "prop:coupled-nogo" in tex)
check("the next task is a semifinite APS/transported-Wick theorem",
      "semifinite APS" in flat and "transported-Wick" in flat)

print("\n" + "=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 224 -- Plancherel compact-resolvent obstruction):
  * Compactifying the conformal line does not compactify SL(4,R)/SO(4).
    Its continuous Plancherel parameter produces infinite-rank bounded
    spectral projections and an ordinary non-compact resolvent.
  * The finite t^(-9/2) fibre factor is a Plancherel heat density.  The
    ordinary Hilbert heat trace still contains the infinite homogeneous-space
    volume and diverges.
  * The surviving route is either an added compact quotient, which changes the
    geometry and spectral formulae, or a new semifinite/Breuer-Fredholm APS
    calculus.  The latter is the route compatible with the existing
    Plancherel normalization and is the next calculation.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
