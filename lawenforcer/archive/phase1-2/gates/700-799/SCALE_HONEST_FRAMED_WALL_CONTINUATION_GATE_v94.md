# Gate 738: corrected scale-honest charged-mode continuation (v94)

**Planned certificate:**
`scripts/738_scale_honest_framed_wall_continuation.py`, with complete
machine-readable output in `scripts/_738_payload.json`.

**Registration frozen on 2026-08-27 before the certificate was created or
run.**  Author authorization is the commissioned Track-B Gate 1 in
`workplans/TWO_TRACK_DYNAMICS_PIVOT_WORKPLAN.md`.  Read-only inputs are Gates
684, 686 and 687; Gate 675 and its `_675_state.json`, `_675_payload.json` and
`_675_evals.jsonl`; and the Gate-549 Kronheimer--Nakajima prelude.

## The correction

Gate 687's formal threshold was one half of the interior `z=0` first positive
eigenvalue.  Because that eigenvalue was already about `1e-4`, the threshold
made the sub-threshold count empty by construction.  Its reported `0.00044`
mode was the first positive mode on the **unframed** `alpha_6` wall, not the
framed `alpha_4` wall, and its charge was inferred from one vector expectation
inside a potentially degenerate eigenspace.  Gate 687 itself therefore marked
the scientific light-mode question inconclusive and requested this successor.

This gate asks the corrected question without interpreting a dimensionful
mass.  At each path point it diagonalizes

`M(eta) = A(eta,z=0)^dagger A(eta,z=0)`

and reports both `lambda` and the scale-invariant ratio

`rho = lambda / median(lambda_4,...,lambda_99)`.

The four smallest eigenvalues are the structural rank-four kernel.  A common
rescaling of `A` changes `lambda` and the median equally and leaves `rho`
unchanged.  No conversion to a physical mass is made: the FI-to-proper-distance
kinetic normalization is not committed.

## Frozen paths and solves

Two fixed-radius normalized chord paths are used.

1. `U` (unframed control): Gate 675's `S1-002` point to its exact
   `alpha_6` projection.
2. `F` (framed target): Gate 675's deepest converged interior endpoint (the
   descent from `S1-018`) to its exact `alpha_4` projection.  Node 4 is the
   `chi^1` node carrying all three nontrivial framing legs.

For `x` and its wall projection `w`,
`eta(s)=R0*((1-s)x+s*w)/norm((1-s)x+s*w)`, `0 <= s <= 1`.
Each path is run on a 9-point coarse grid and a 17-point fine grid.  The first
point is a deterministic cold KN solve and every later point is warm-started
from the immediately preceding solution.  The fine grid is repeated from an
independent cold seed.  No failed warm solve is silently replaced by a cold
one.

## Exact deck sectors and branch matching

The order-three deck operator `D` is the Gate-687 operator on the 100-dimensional
domain.  Charge sectors are formed before spectral analysis using

`P_q = (I + omega^(-q) D + omega^(-2q) D^2)/3`,  `q=0,1,2`.

The Hermitian compression `P_q M P_q` is diagonalized in an orthonormal basis
of `im(P_q)`.  This avoids assigning a charge from a single phase expectation
when different charge sectors are accidentally degenerate.  Within each fixed
charge sector, adjacent-point branches are matched by maximum eigenvector
overlap using a global linear assignment.  Sorted index alone is not used for
the continuation.  Low-spectrum tables nevertheless report the lowest twenty
nonstructural modes in energy order for readability.

## Frozen diagnostics and numerical envelope

- Kernel tolerance: `rho < 1e-10`; the kernel rank must remain exactly four.
- KN relative moment residual: `sqrt(f)/||Z||_F <= 1e-8`.
- Relative deck commutator: `||DM-MD||_F/||M||_F <= 1e-10`.
- Charge-purity and projector errors: at most `1e-10`.
- The scale-normalized eigensolver residual is reported for every low mode.
- The empirical ratio error `E` for a proposed branch is the maximum of
  (i) coarse/fine disagreement at common knots, (ii) the nearest same-charge
  spectral-set disagreement under the independent KN seed, and
  (iii) the normalized eigensolver residual.  This is an empirical robustness
  envelope, not a theorem converting moment-map residual into metric error.
- A matched branch is unambiguous only if every adjacent overlap is at least
  `0.50`, its overlap advantage over the second choice is at least `0.05`, and
  its nearest same-charge spectral separation is greater than `5 E`.

## Registered exits

**EXIT L -- genuine charged closing branch.**  The framed path contains a
nonstructural charge-1 or charge-2 branch which, on the fine grid and under
refinement,

1. is monotone non-increasing up to `2 E`;
2. ends at `rho_wall <= 1e-3` and at no more than one quarter of its interior
   ratio;
3. has total descent greater than `10 E`;
4. is isolated and overlap-unambiguous by the diagnostics above; and
5. passes every kernel, solver, equivariance and charge-purity check.

Only this exit licenses Gate 739.  It establishes a scale-separated spectral
closing branch, not a physical mass law or trapping mechanism.

**EXIT G -- genuinely gapped.**  All diagnostics pass and every
nonstructural charged branch on both paths has `rho > 1e-3 + 5 E` throughout.

**EXIT A -- anomalous.**  Exact-sector integrity fails: deck equivariance or
charge purity fails, or the structural kernel rank is unstable.

**EXIT I -- inconclusive.**  Neither `L` nor `G` is established: for example,
the branch is nonmonotone, seed/refinement errors compete with the descent,
or overlap/isolation is ambiguous.  Gate 739 is forbidden.

Everything above this line was frozen before the certificate was created or
run.  The audited evaluation record will be appended after reproducible runs.

## Post-registration clarification and run history

The numerical value `CLOSE_RHO = 1e-3` was frozen above before the first run.
It is a **dimensionless sensitivity convention**, chosen to mean an eigenvalue
three orders below the local nonzero median (equivalently a singular-value
ratio below `sqrt(1e-3) = 0.0316`).  It is not a physical mass threshold.  The
additional factor-of-four descent condition is essential: a mode which was
already below `1e-3` in the interior does not become a wall-created mode merely
by remaining light.

Likewise, the individual-overlap rule is deliberately conservative at an
exact same-charge degeneracy.  Eigenvectors inside such a degenerate subspace
can rotate even though its spectral projector is stable.  This certificate
uses the exact `P_q` projectors to prevent **charge** mixing, but does not use a
post-hoc cluster size to rescue a branch identity.  If the registered
same-charge isolation or overlap margins fail, `EXIT I` is the honest result.

**First implementation run (2026-08-27):** all nine integrity checks passed
and the provisional classification was `EXIT I`,
`sc738-84892ae491b12ad1391f`.  Inspection showed that the payload headline
reported only the branch with the largest fractional descent.  Because the
registered exit asks whether *any* charged branch closes, the report logic was
corrected to evaluate and serialize every nonstructural charged branch, while
leaving every path, solve, threshold and exit criterion unchanged.  The final
audited record below is from the corrected implementation.

## Audited evaluation record (2026-08-27)

```text
9/9 checks passed
EXIT I -- INCONCLUSIVE: no framed branch meets the registered closing
criteria and a uniform charged gap is not established
Gate 739 licensed: NO
COMMON_ID=sc738-e3e5699e69484ad32762
PAYLOAD_SHA256=e3e5699e69484ad32762e7e3060bb52b813ec6f3ba53d5fb261deebe297d8488
PAYLOAD_FILE=scripts/_738_payload.json
PAYLOAD_FILE_SHA256=6acce277bdda67e3b838f314b2cb5b583e09051ff6e5468bec858532a28aa6c5
```

Two consecutive corrected invocations reproduced the same common ID,
canonical payload hash and payload-file hash byte for byte.

The canonical payload hashes the frozen registration prefix and the final
certificate source, but deliberately excludes this post-run evaluation prose;
otherwise writing the payload hash back into the report would create a
self-referential, non-reproducible digest.

Two further audit corrections were made before the final digest: the
eigensolver contribution to `E` is now `||Mv-lambda v||/median`, in the same
`rho` units as seed/refinement differences (the relative-to-spectral-maximum
residual is retained as a separate diagnostic); and `EXIT G` now requires
`min(rho_branch)-5 E_branch > 1e-3` separately for every one of the 132
assessed path/charge branches.  Previously its uncertainty term came only from
the two headline branches.  Neither correction changes any eigenvalue or the
`EXIT I` verdict; both close an audit loophole.

**Numerical integrity passed.**  The exact deck sectors have dimensions
`(34,34,32)` for charges `(0,1,2)`.  Across all 86 cold/warm solves, the
maximum relative moment residual was `7.23e-10`; the structural kernel rank
was exactly four everywhere (all four kernel modes were neutral); the maximum
relative deck commutator was `3.86e-16`; maximum charge-purity error was
`3.56e-15`; the maximum low-mode residual divided by the spectral maximum was
`7.60e-16`, and the maximum low-mode residual in `rho` units was `6.43e-15`.
The computation itself is therefore not failing at the linear-algebra or deck
bookkeeping level.

**The framed result.**  All 66 nonstructural charged branches were tested and
zero passed.  The lightest framed-path branch is charge 1 and changes

`rho: 3.582002e-5 -> 3.589492e-5`,

so it rises slightly rather than closes.  The next sub-threshold charge-1
branch changes `3.725218e-4 -> 3.704596e-4` (factor `0.9945`), and the
sub-threshold charge-2 branch changes `9.131982e-4 -> 9.299516e-4` (factor
`1.0183`).  None is remotely near the registered factor-of-four descent.

The largest fractional descent on the framed path belongs instead to a much
heavier charge-1 mode,

`rho: 0.125144 -> 0.102878` (factor `0.822`).

It also fails decisively: its descent `0.0223` is below the independent-seed
envelope `E=0.0622`, and at the wall its nearest same-charge separation is
only `1.16e-11`.  The latter is the anticipated same-charge degeneracy where
an individual eigenvector label is not invariant.

**The unframed control.**  The lightest branch changes
`9.428362e-5 -> 9.986819e-5` and also rises.  Its strongest fractional descent
is only a factor `0.926`, with `E=0.0308` exceeding the observed descent.
Thus Gate 687's isolated absolute `0.00044` datum was not evidence for a new
wall-closing mode: the corrected continuation exposes already-light charged
structure throughout the interior-to-wall path.

**Why `I`, not `L` or `G`.**  `L` fails because no framed branch closes by the
registered scale, descent, error and isolation tests.  `G` also cannot be
claimed because genuine charged branches already lie below `rho=1e-3` in the
interior and remain there.  Independent KN seeds move those very-low spectral
sets by amounts comparable to or larger than their wall drift.  The valid
result is therefore narrow but useful: the old low-wall-mode claim is not
confirmed, the current operator family contains pre-existing seed-sensitive
light charged modes, and no nonadiabatic trapping calculation is licensed.
No Gate-739 file was created.

**Independent artifact verification:**
`scripts/738_verify_scale_honest_framed_wall.py` passed `15/15` checks.  It
recomputed the canonical payload and frozen-registration hashes, verified all
recorded input hashes, all 86 low-twenty tables, solver/kernel/deck tolerances,
both exit-negations and the Gate-739 prohibition without importing or rerunning
the generator.  Verifier SHA-256:
`ee4885685608479037a7eb51894c02b09e132ba4a5e820148737c419647faad6`.
