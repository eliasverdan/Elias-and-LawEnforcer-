# Can the physical fermion bundle be forced to be the regular pushforward?

## Result

Not from the present construction.  The canonical cover

`p : S^3/Q8 -> S^3/T*`

does canonically define the rank-three local system `p_* 1`, but the existence
of that local system does not make it the coefficient bundle of the physical
fermion.  That additional identification is exactly `A_reg/G_ind`.

The obstruction is stronger than a missing argument:

1. The fixed APS problem has boundary data in one character line `ell_v`.
   Its three index modes therefore transform as `3 chi_v`, not as
   `chi_0 + chi_1 + chi_2`.
2. The boundary cover does not extend over the index-carrying complement `W`.
   The bulk Dirac operator therefore cannot be the pushforward of one
   untwisted operator on a threefold cover of `W`.
3. Summing partition functions over the three flat backgrounds makes three
   superselection sectors.  It does not make three local particle species in
   one background.

## Exact criterion

For a rank-three boundary local system `E`, the following are equivalent:

- `E = p_* 1` equivariantly;
- its deck character on `(1,g,g^2)` is `(3,0,0)`;
- it decomposes as `ell_0 + ell_1 + ell_2` with multiplicity one each;
- a local field has three independent sheet values permuted freely by the
  deck group.

This gives a sharp target for any proposed derivation.  Merely finding three
solutions, an index equal to three, or three admissible twists is insufficient.
One must construct the independent-sheet field or an equivalent regular
module in the physical Hilbert space.

## Route audit

| Proposed route | What it supplies | Why it does not force `A_reg` |
|---|---|---|
| Degree-three cover | A canonical available bundle `p_*1` | A cover permits every associated representation; it does not select the regular one |
| Fixed character APS problem | Three index modes in `ell_v` | Representation is `3 chi_v` |
| Character inversion | Equality of multiplicities of `chi_1` and `chi_2` | Allows multiplicities `(a,b,b)`; does not force `a=b` |
| Gauged finite symmetry | Gauge projection and possibly a sum over bundle sectors | Projection selects invariants; bundle sums are superselection sums |
| Discrete anomaly cancellation | Congruence conditions on total charges | Both `(0,1,2)` and `(1,1,1)` have vanishing total charge mod 3 |
| Faithful deck action | A nontrivial `Z3` representation | One character `chi_1` is already faithful |
| CPT/real structure | Pairs `chi_1` with `chi_2` | Does not add the trivial character |
| `E8 -> E6 + A2` glue cosets | A three-coset lattice ledger | Does not turn lattice cosets into three physical fibre spinors without `G_geom/G_ind` |
| Sum over spin-c structures | Three quantum-gravity histories/sectors | Does not produce three coexisting local fermions |

## The branch conflict found

Two inequivalent matter implementations occur in the manuscript:

1. **Inert-copy branch:** three identical `16`s with the deck group acting by
   one scalar character.  This is the branch used by the perturbative,
   spectral-action and instanton factorisation no-go theorems.
2. **Regular branch:** generation charges `q=0,1,2`.  This is used by the later
   McKay-tip, instanton-hierarchy, neutrino, CKM and PMNS analyses.

They cannot both be used unconditionally.  The regular branch changes allowed
bilinears, instanton zero modes and flavour selection rules.  The manuscript
has therefore been corrected so that the entire inter-generation chain in the
second branch explicitly assumes `A_reg/G_ind`; the intra-generation Wilson
texture does not require that premise.

## Smallest genuine evasion

The least expansive new structure would be a **boundary-cover matter
postulate**:

> The fundamental boundary fermion is one unconstrained field on `S^3/Q8`,
> with independent values on the three lifts, and its physical boundary
> operator is pushed down without taking a deck-invariant or fixed-character
> projection.

This would give `p_*1` and the regular character automatically.  It is still a
new physical postulate, and because the cover does not extend over `W`, it also
needs a relative boundary-to-bulk coupling that produces
`D_0 + D_1 + D_2`.  A groupoid spectral triple or a three-defect free orbit
would be equivalent additional structures, not consequences of the current
metric bundle.

## Realistic conclusion

The research target has been reduced to a binary choice:

- retain the existing ontology and report `n_char=3`, with physical
  `n_gen=3` conditional; or
- add and defend a boundary-cover/groupoid matter postulate, then re-audit the
  flavour and instanton sectors in the regular branch.

There is no remaining route by which ordinary cover theory, APS gluing,
anomaly cancellation or the existing symmetries silently force the regular
physical bundle.

The finite-character criteria and manuscript scope guards are verified by
`scripts/242_regular_pushforward_obstruction.py` (`27/27 PASS`). The proposed
groupoid route is resolved in `BOUNDARY_GROUPOID_SPECTRAL_ATTACK_v94.md`:
the free-cover crossed product is Morita-equivalent to the quotient and does
not force generations; only an added local sector algebra with factorised
minimal faithfulness closes the regular module conditionally.
