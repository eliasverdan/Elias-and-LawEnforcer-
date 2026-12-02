# Session brief: can the Pati–Salam connection emerge dynamically from the matter sector?

> **RESOLVED 2026-08-07 — CLOSED NEGATIVE.** Scripts `516` (42/42) and `517`
> (17/17), no pre-registered kills fired. The loophole does not open: a parton
> redundancy fixes χ and hence every functional of χ, so the 𝔨-current remains
> an observable in every rewriting (WW persists; emergent vectors are
> 𝔨-neutral); reading 𝔨 itself as a redundancy without a connection empties
> the charged one-particle spectrum (singlet content (0,0,2)); the parton data
> are inputs (redundancy = full GL(n,ℂ), never K_PS; carrier dichotomy); and
> the committed dynamics has no formation channel (free ⟨JJ⟩ has no δ(s);
> quadratic action; no dial), while the induced kinetic term is healthy
> (1/12π² control, two agreeing routes, screening sign, PS-symmetric
> T(16)=2) — the failure is exactly at the existence of the field.
> Paper I §8(B) now has FIVE premise-disjoint arguments
> (thm:ww-persistence, lem:gauge-reading, prop:parton-inputs,
> prop:induced-kinetic; ancillary S15/S16; 24pp clean).
> **The connection question is finished.** Do not re-open from this brief.

**Status of the question:** ~~the last genuinely open crack in the connection
obstruction~~ (see resolution above). Everything else has been closed. Read this whole brief before
computing — several attractive routes are already closed and re-deriving them
wastes the session.

---

## 1. The question, stated precisely

The metric-bundle framework ($Y^{14} = \mathrm{Met}(X^4)$, DeWitt fibre metric,
structure group $SO(6,4)$, maximal compact $\mathfrak k = \mathfrak{so}(6)
\oplus \mathfrak{so}(4)$, $\dim \mathfrak k = 21$) determines the fermion
representation content but provably **not** the gauge connection.

Every established obstruction concerns deriving $A$ **from the metric $g$** or
**from the fibre geometry**. None concerns $A$ arising as a *collective /
emergent* degree of freedom of the **matter sector**.

**The question:** can a $\mathfrak k$-valued gauge field emerge dynamically from
the chiral matter spinor $\chi$, in the sense that condensed-matter systems
produce emergent gauge fields (spin liquids, slave-particle constructions,
hidden local symmetry) — i.e. as a constraint field / Lagrange multiplier whose
kinetic term is *generated*, rather than as a composite operator built from
$\chi$?

**Why this specific crack is open.** Weinberg–Witten (WW) bites in this
framework *because* $K$ acts trivially on $g$, which makes the $\mathfrak
k$-current a gauge-invariant local observable. If the gauge field emerged from
the matter sector with a genuine **redundancy** (gauge constraint) structure,
the current would not be an observable and WW's premise would fail — exactly as
it fails for fundamental Yang–Mills. That is the loophole. It must be
*established*, not assumed.

---

## 2. What is already closed — do not re-derive

All scripts in `v94/scripts/`, all passing, all with pre-registered kills.

| Result | Script | Statement |
|---|---|---|
| Reach, odd orders | `507` | Odd derivative orders vanish identically on the complement $\mathfrak n$ by a half-integer parity law ($j_L \equiv j_R \equiv k/2 \bmod 1$). Verified $k=3,5,7,9$. Covers **all** of $\mathfrak n$ including $(1,1)$. |
| Reach, even orders | `507` | No Schur/parity no-go is available at even orders; multiplicities grow $(4,4,7) \to (7030,7030,7708)$ for $k = 4 \dots 10$. The method is silent there. |
| **Naturality obstruction** | `507` | Any natural $\omega[g]$ is a $\le 10$-function family; a $\mathfrak k$-gauge orbit is a $21$-function family. No orbit fits inside the image ⇒ never gauge-stable, **at any derivative order**. Order-independent; makes the reach chase moot. |
| Weinberg–Witten | `508` | $\lvert 2h\rvert \le r$. $\mathfrak k$ semisimple, rank 5 ⇒ **16 charged root directions forbidden as composites**, at most the 5-dim Cartan allowed. Concords with the order-4 shadow closing only on its $U(1)^2$. |
| Matter composite (kinematic) | `506` | $\psi^A_\alpha = \chi^I_\alpha \bar\nu_J (\Sigma^A)^J{}_I$ is the **unique** equivariant map (mult 1). $\mu_\nu$ has rank 15, $\mathrm{coker} = \mathrm{stab}_{\mathfrak k^{\mathbb C}}(\nu)$, dim 6. Composite rank **74 of 84**. **Generations do not help** (flat at 74 for $G=1,2,3,4$). Closes at $k^\star = 2$ *independent* $\nu$ fields. |
| No second $\mathbf{16}$ | `509` | $\mathbf{16}\otimes\mathbf{16} = \mathbf{10}\oplus\mathbf{120}\oplus\mathbf{126}$ (integer weights vs the $\mathbf{16}$'s half-integer) ⇒ no second $\mathbf{16}$ from $\chi$. The $\overline{\mathbf{16}}$ half is CPT-determined, not independent ($\delta\nu^* = \overline{\delta\nu}$). Lorentz components $\chi_1,\chi_2$ *are* independent $\mathbf{16}$s but $\mathrm{Hom}_{Spin(1,3)}((\mathbf 2,\mathbf{16}),(\mathbf 1,\mathbf{16})) = 0$. **Counting backstop: MW spinor = 64 real vs 84 target.** |
| Isometry obstruction | `512` | $\dim\,\mathrm{isom}(GL(4,\mathbb R)/O(3,1)) = 16 < 21$. **The PS group does not act on the metric fibre at all.** Isotropy $= \mathfrak{so}(3,1)$, dim 6 $=$ the established 6-of-45 reach. |
| Frame bundle | `513` | Max compact of $\mathrm{isom}$(frame bundle) $= \mathfrak{so}(4)\oplus\mathfrak{so}(4) = 12 < 21$. $\mathfrak{su}(4)$ needs complex $4\times4$; $\mathfrak{gl}(4,\mathbb R)$ hasn't got them. |
| NCG / Clifford | `513` | $\mathcal A_F = \Cl^0(6,0)\oplus \Cl^0(0,4) = M_4(\mathbb C)\oplus\mathbb H\oplus\mathbb H$, unimodular unitary algebra $= 21 = \dim\mathfrak k$ **exactly**. |

### Closed in the existing corpus (NOT by this session) — check before reusing

- `spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex`, **`thm:envelope`**:
  already proves $\mathcal A_{PS} = M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R$,
  dims 32/4/4. SC348 shows it is *forced* by order-zero.
- Monolith **`thm:kps-carrier-branching-no-go`**: the algebra reconstructs, **but
  (a) the canonical Berry connection starts at $\tfrac12[\phi,d\phi]+O(\phi^3)$
  — no term linear in an independent vector field; (b) there is no
  $\iota: Spin(4)\to K_{PS}$ with $S^+|_\iota \cong S_9 = (\mathbf 4,\mathbf 2)
  \oplus(\mathbf 2,\mathbf 4)$.** A full vertical $K_{PS}$ carrier costs 21 new
  spectral directions, order $13\to 34$, new trace and scale.
- Monolith **`thm:full-carrier-gauge-no-go`**: geometric generators $J_X$ are
  **not relatively bounded** by $D_{F_0}$; the radial trace does not extend to
  their quadratic insertions; **no Yang–Mills coefficient can be derived for
  that family**. Also displays $K_{\rm iso}$ dim 6 vs $K_{PS}$ dim 21.
- Coset / hidden-local-symmetry with a reduction field $\sigma: X \to
  SO(6,4)/K$ would evade the counting ($10+24 > 21$) **but fails because
  $\sigma = \sigma[g]$** — Definition 6.1 of Paper I constructs the splitting
  from $g$.

**⚠ Cost of ignoring this section:** two turns of the previous session were
spent enthusiastically re-deriving `thm:envelope` and then proposing an
inner-fluctuation route that `thm:kps-carrier-branching-no-go` had already
refuted. Audit the corpus before synthesising.

---

## 3. What would count as success, and what would not

**Not success:**
- Another *composite operator* built from $\chi$ (e.g. $J^A_\mu = \bar\chi
  \gamma_\mu \Sigma^A \chi$). This transforms in the **adjoint** — homogeneously,
  not inhomogeneously — so it is a tensor, not a connection. `506`/`509` bound
  this route: 64 real components against an 84-component target.
- Anything that reintroduces $\omega[g]$ dependence — `507` applies immediately.
- Deriving the *algebra* $\mathcal A_{PS}$ again. Already done twice.

**Success:**
1. A formulation in which the $\mathfrak k$ transformation acts on $\chi$ as a
   **local redundancy** (gauge constraint), not a global symmetry — so that the
   $\mathfrak k$-current is *not* a gauge-invariant observable and WW's premise
   demonstrably fails.
2. A **generated kinetic term**: $A$ enters with no bare kinetic term, and one
   is induced at one loop by integrating out $\chi$ (the standard
   emergent-gauge-boson mechanism). Compute the coefficient and its sign.
3. A demonstration that the emergent $A$ is *not* a function of $g$ — i.e. that
   the naturality counting does not apply because the configuration space is
   larger than $\mathrm{Met}(X)$.

---

## 4. Concrete lines of attack, in suggested order

**(a) Slave-particle / parton decomposition.** Write $\chi$ as a bilinear in
new variables with a redundancy, $\chi \sim f\,b$, where the redundancy group is
$\mathfrak k$ (or a subgroup). The gauge field is the constraint field enforcing
the redundancy. **Key question:** does the framework's own $\mathbf{16}$ admit a
factorisation whose redundancy group is exactly $\mathfrak k$ — or exactly the
$U(1)^2$ Cartan that WW permits? Note `513`'s result that $\mathcal A_{PS} =
M_4(\mathbb C)\oplus\mathbb H\oplus\mathbb H$ is the *derived* algebra; a parton
construction respecting that factorisation is the natural candidate.

**(b) The WW premise, examined directly.** This is cheap and decisive, do it
early. Establish precisely what would have to be true of the emergent current
for WW not to apply, then test whether the framework can satisfy it. If WW
cannot be evaded even in principle for an emergent $\mathfrak k$-field, the
whole line dies quickly and cheaply — a good outcome.

**(c) Induced-kinetic-term computation.** Even before the redundancy structure
is settled: integrate out $\chi$ at one loop in a background $\mathfrak
k$-connection and compute the induced $F^2$ coefficient. Compare with the
spectral-action value already computed: `512` gives $\mathrm{tr}_{16}(\Sigma_A
\Sigma_B) = -4\delta_{AB}$ and $a_4|_{\rm gauge} = -(4\pi)^{-d/2}\tfrac13
F^A_{\mu\nu}F^{A\mu\nu}$. Agreement would be a strong consistency check;
disagreement is informative.

**(d) The 5-dimensional escape.** WW permits at most the rank-5 Cartan. `508`
found a non-trivial concordance: the *only* part of the order-4 metric shadow
that closes as a subalgebra is a $U(1)\times U(1)$ — precisely the WW-allowed
sector. **Is there a consistent theory in which only the Cartan is emergent and
the root directions are massive / confined?** This would not give Pati–Salam,
but it might give a defensible reduced claim, and it is the one place where two
independent arguments already agree on what survives.

---

## 5. Standing rules for this programme

- **Pre-register kills** before running anything: state what result would refute
  the hypothesis, then honour it. Several real bugs this session were caught
  only because a kill was fixed in advance (`503` hardcoded verdict; `505`
  ambient-vs-root-span; `506` per-generation $\nu$; `513` one-block-vs-two).
- **Verdicts must be read off the computation, never hardcoded into the print.**
- Scripts: `v94/scripts/NNN_name.py`, self-contained, exact arithmetic where
  possible, print `Summary: N PASS, M FAIL`, exit non-zero on failure. **Next
  free number: 516.**
- Run with `PYTHONIOENCODING=utf-8`.
- Distinguish **complex** from **real** dimensions explicitly. The "6-dimensional
  stabiliser" of `506` is $\mathfrak k^{\mathbb C}$; over the real algebra a
  generic $\nu$ has *trivial* stabiliser. This caused a genuine error.
- Negative results are results. A clean, cheap death for this line is a good
  session outcome and should be reported as such, not padded.

## 6. Deliverable

A verdict on whether an emergent-from-matter gauge field is viable in this
framework, with pre-registered kills honoured, plus either (i) the construction
and its induced kinetic term, or (ii) the obstruction that closes it — stated to
the same standard as the four arguments in §2, so it can join them.

If it closes: Paper I §8(B) gains a fifth argument and the connection question
is finished. If it opens: it is the only known route to a derived Pati–Salam
connection, and everything downstream changes.
