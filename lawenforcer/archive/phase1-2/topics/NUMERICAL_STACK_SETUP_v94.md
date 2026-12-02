# The numerical stack: assessment and staged setup plan

**2026-08-09.** Written to support the decision named at the end of the
522–526 arc: **commission the numerical stack, or formally park the sector.**
This document is an assessment, not a gate. It commits nothing.

---

## 1. What is actually blocked

Eleven consecutive gates — **462, 463/464, 465, 466, 467, 468, 474, 478, 488,
490, 491** — close with the same sentence: *the Gate-465 physical family
package is 0/8.* Gate 490 stated the cause without euphemism:

> "the local machine lacks the global desingularization/mesh/PDE/PETSc/SLEPc
> stack: no Ricci-flat metric/operator/profile/action solve was fabricated."

That is eleven different approaches — invariant scans, selector coefficients,
quotient Hessians, period lifts, model seeds — hitting **one** wall. It is not
eleven near-misses.

What it guards: **prediction rows 2 and 10** (neutrino ordering; solar flavour
content). Those are the only places the framework can still falsify itself
from the inside, with no new experiment.

## 2. The eight missing objects

| # | object | nature |
|---|---|---|
| 1 | global period-to-atlas / crepant resolution | geometry, symbolic + numeric |
| 2 | **Ricci-flat K3 metric** | the hard core — nonlinear PDE |
| 3 | connection on the bundle | follows from 2 |
| 4 | completed-wall Dirac operator | operator assembly |
| 5 | normalised spatial modes / profiles | large sparse eigenproblem |
| 6 | complex overlap two-jets | quadrature on 5 |
| 7 | matching functional | assembly |
| 8 | determinant / action family | assembly + differentiation |

Items 3–8 are conventional once 1–2 exist. **Item 2 is the project.**

## 3. Environment inventory (this machine, 2026-08-09)

```
OK      numpy 2.3.3   scipy 1.16.2   sympy 1.14.0   mpmath 1.3.0
OK      numba 0.62.1  matplotlib 3.10.6
MISSING petsc4py  slepc4py  dolfinx  firedrake  gmsh  meshio  h5py
MISSING torch  jax  cupy  (no GPU stack of any kind)
12 logical CPUs, 31.7 GB RAM, Windows 11
```

Symbolic and light numerics are covered. **Every component needed for items
1–5 is absent**, and there is no GPU path.

## 4. Honest assessment before spending anything

Three things must be said plainly, because the decision turns on them.

**(a) Item 2 is solved in the literature — for generic Calabi–Yaus.**
Numerical Ricci-flat metrics are a mature subfield: Donaldson's balanced-metric
algorithm, Headrick–Wiseman Ricci flow, and the modern machine-learning route
(`cymetric`, Larfors–Lukas–Ruehle–Schneider). K3 is the best-studied case.
Getting *a* numerical Ricci-flat K3 metric is a known quantity.

**(b) What this programme needs is not generic.** It needs the **marked** K3 of
gate 490's candidate 29 — rank three, prescribed $E_6$ structure, a specific
period point, root-wall-free. Prescribing the complex structure *and* the
marking *and* resolving the $E_6$ locus is materially harder than the
benchmark problem. **This is a research project, not a turn-the-crank
computation.**

**(c) Some of the blockage is conceptual, not computational.** Gate 462 found
two exact completions satisfying every certified constraint that give invariant
phases `0` and `1.1 rad`. That is not a resolution problem — it says the
*specification* does not yet pin the answer. Buying compute will not fix an
underdetermined specification. `SELECTED_SPATIAL_OPERATOR_PACKAGE_SCHEMA_v94.md`
exists precisely to close that, and it is not closed.

**Therefore: compute is necessary but not sufficient.** Anyone deciding to
spend here should do so knowing that stage 2 below carries real risk of
returning "the specification is incomplete" rather than a number.

## 5. Staged plan, with a kill after every stage

The point of staging is that each stage is cheap enough to abandon.

### Stage 0 — environment (half a day, near-zero risk)

PETSc/SLEPc on native Windows is not worth attempting. Use WSL2.

```bash
wsl --install -d Ubuntu
```

then inside the WSL shell:

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh" && bash Miniforge3-Linux-x86_64.sh -b
```

```bash
mamba create -n k3 -c conda-forge python=3.11 numpy scipy sympy matplotlib h5py meshio gmsh petsc4py slepc4py fenics-dolfinx mpich
```

**Kill 0:** if `petsc4py` and `slepc4py` do not import and solve a toy
eigenproblem, stop — the rest is unreachable.

### Stage 1 — reproduce a known Ricci-flat K3 (about a week, low risk)

```bash
pip install git+https://github.com/pythoncymetric/cymetric.git
```

Target: a numerical Ricci-flat metric on a *generic* quartic K3, validated
against published $\sigma$-measure / Monge–Ampère residuals.

**Kill 1:** if the benchmark cannot be reproduced on this hardware at usable
resolution, the honest conclusion is that the sector needs a cluster or a GPU
node, and that is a budget decision, not a research one.

### Stage 2 — the marked geometry (weeks; **this is where the risk is**)

Impose candidate 29's period point and $E_6$ structure. Deliverables: the
crepant resolution atlas, then the metric on it.

**Kill 2:** if the marking cannot be imposed — or if, as gate 462 warns,
distinct admissible completions still give different invariant phases — then
the blocker was never compute. Report that and stop. **This is a legitimate and
valuable outcome**: it converts "0/8, blocked" into "the specification is
underdetermined, here is the proof", which is a publishable negative and closes
eleven gates' worth of ambiguity.

### Stage 3 — operator and spectrum (weeks, conventional if stage 2 lands)

Dirac operator on the resolved space, eigenmodes via SLEPc. Items 3–5.

### Stage 4 — overlaps and the five-vector (weeks)

Items 6–8. This is what rows 2 and 10 actually need.

## 6. Hardware

- **Stages 0–1:** this machine is adequate for prototyping. 32 GB / 12 cores
  will handle coarse resolutions.
- **Stages 2–4:** realistically wants a GPU node (for the ML route) or a
  modest cluster (for PETSc/SLEPc at production resolution). A single
  workstation GPU with 24 GB VRAM would likely suffice for the ML path.
- Nothing here needs a supercomputer. It needs *a* dedicated machine.

## 6a. REVISION, 2026-08-09 — a gap in this plan, found while executing it

**Stage 1 as specified does not feed Stage 2.** This is a defect in §5 above and
is recorded rather than quietly patched.

Stage 1 targets a **quartic K3 in $\P^3$** — the standard benchmark, generic
Picard rank 1, no fibration structure. But the Stage-2 target, gate 490's
candidate 29, is a **marked partial-$E_6$ Weierstrass K3**: an *elliptic*
fibration with

> "one II\* plus fourteen $I_1$ fibres, Euler 24, a complete eight-component
> crepant $E_8$ blow-up tree, $H_0^2=130$ with null locus exactly $E_6$, and
> sharp ample ray $0<\epsilon<1/8$" (gate 491)

A II\* fibre alone forces Picard rank $\ge9$ (fibre components + section +
fibre class). These are different models of K3 requiring different machinery:
`cymetric` operates on hypersurfaces in projective/toric ambients, whereas an
elliptic Weierstrass K3 lives in a weighted projective bundle, and the $E_8$
resolution and the prescribed period point are further impositions on top.

**Stage 1 → Stage 2 is not a step; there is a missing stage between them.**

### Revised staging

- **Stage 1** (unchanged) — quartic benchmark. Still worth finishing: it
  validates the machinery, the point sampler and the $\sigma$-measure end to
  end, and the foundation is now built (§6b).
- **Stage 1.5 (NEW)** — get *any* elliptic K3 in Weierstrass form working:
  ambient realisation, resolution of the II\* fibre, $\sigma$-measure on it.
  **Kill 1.5:** if a generic elliptic K3 cannot be handled, candidate 29
  certainly cannot, and the answer is that this tooling is the wrong tooling.
- **Stage 2** (unchanged in intent) — impose candidate 29's marking and period.
  Its original kill still stands and is still the most likely outcome.

Finding this before spending a week training a quartic metric that does not
transfer is the whole value of staging.

## 6b. Execution status, 2026-08-09

**Environment.** WSL2 is enabled on this machine but has **no distro
installed**. It turns out not to be needed for Stage 1: `tensorflow` ships
native Windows wheels, and PETSc/SLEPc are only required from Stage 3. An
isolated venv was created at `v94/numerics/venv` (Python 3.11.9) to avoid the
Windows-Store Python's file-redirection quirks. `tensorflow==2.19.0` install
was still in progress when this note was written.

**Stage 1 foundation — BUILT AND VALIDATED, 12/12.**
`v94/numerics/k3_sampler.py`, pure numpy, no ML dependency. This is the part of
Stage 1 where bugs are silent, so it was built and checked before any network
was attached:

- points sampled by intersecting random lines with the quartic (exact, 4 roots
  per line, no iteration): **max $|Q(z)|=2.5\times10^{-13}$**;
- the ratio $r=(\omega^2/2)/(\Omega\wedge\bar\Omega)
  =\det g_{\rm pullback}\cdot|\partial Q/\partial a_{\rm dep}|^2$, with the
  patch chosen at $\arg\max|z_i|$ and the eliminated coordinate at
  $\arg\max|\partial Q/\partial a|$ so both denominators are best-conditioned;
- sampling weights $w=1/r_{\rm FS}$ converting the line-induced Fubini–Study
  measure to $\Omega\wedge\bar\Omega$;
- **Fubini–Study baseline $\sigma_{\rm FS}=0.376$** (Fermat) and $0.352$
  (Dwork $\psi=0.5$), stable to $<2\%$ across independent halves and invariant
  under rescaling of projective representatives.

**Not done.** The training run itself (hours to days), and all of Stage 2.
Stage 1 is complete only when a trained metric drives $\sigma$ down by roughly
an order of magnitude and the result is compared against published values.

## 7. The recommendation

**Do Stage 0 and Stage 1.** Together they are about a week, cost nothing but
time, and they resolve the question that has actually been open for eleven
gates: *is this blocked on compute, or on specification?*

Stage 1 answers it cheaply. If the benchmark reproduces, the blocker is
specification (Stage 2's kill) or budget (hardware), and either way you know
which. If it does not reproduce on this hardware, the answer is budget, and
that is a clean decision to put to yourself rather than a research
uncertainty.

**Do not commit to Stages 2–4 up front.** Eleven gates' worth of evidence says
the failure mode here is subtle, and gate 462's two-completions result is a
specific warning that the target may not be well-posed yet.

**And write the park either way.** Whatever is decided, the paper should state
plainly that rows 2 and 10 are blocked on a numerical package that does not
exist, and say what it would take. That is the same honesty as row 11's
published refutation and row 22's published debt — both of which strengthen the
manuscript rather than weakening it.
