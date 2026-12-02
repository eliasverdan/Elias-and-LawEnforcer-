# The 3-dim-irrep fork: substrate certified, exclusion localised on the Q8 class (v94)

**Gate 382 - 2026-07-30**
**Certificate:** `scripts/382_three_dim_irrep_substrate.py` (19/19; exact quaternion arithmetic, no floats, no group-theory library)
**Addresses:** `rem:three-dim-irrep-residual` (the family hypothesis's second residual); round-7 §14's named open sub-item; audit avenue **A5** (`PROGRAMME_AUDIT_2026-07-30.md`)

---

## The fork

After round 7, the family coefficient K has exactly two rep-theoretic
survivors: the **regular deck-character module** χ₀+χ₁+χ₂, or the
**3-dimensional irreducible of T\*** (through A₄, commutant ℂ, gauge-invisible
— the gauge-viability scan does not engage it). The character branch of (I4)
excludes the triplet, but (I4) is an input. This gate certifies every
group-level fact the (I4)-independent exclusion needs, and finds where the
decision actually lives.

## Certified (T1–T7)

- **T2** [T\*,T\*] = Q₈, |T\*^ab| = 3: every 1-dim (gauge/Wilson) character is
  trivial on all of Q₈.
- **T3** the triplet's kernel is exactly {±1}: it factors through A₄
  (order-12 image), **not** through the deck ℤ₃.
- **T4 — the correlation dichotomy, now exact:** the image of Q₈ in the
  triplet is V₄ (nontrivial family action); in every 1-dim rep it is trivial;
  in the spinorial 2 it is faithful. On a triplet family, deck elements of
  Q₈ move the family index and the spinor and touch no gauge charge —
  round-7 §14's attack premise, certified.
- **T5 — abelian-level blindness:** Res_{ℤ₃}(triplet) = χ₀⊕χ₁⊕χ₂, the
  regular ℤ₃ module. Every deck-character computation (masks, ℤ₃-graded
  bookkeeping, abelianisation-level index counts) is **blind to the fork**.
- **T6 — the survivor list is complete:** Frobenius–Schur over all seven
  irreps: trivial +1, χ₁/χ₂ 0, spinorial −1, both complex 2-dims 0, triplet
  +1. The only carriers of an invariant nondegenerate *symmetric* form are
  the 1-dim characters and the triplet — so round-7 §11's {regular, triplet}
  is the complete answer, and **Majorana nondegeneracy alone can never kill
  the triplet**.
- **T7 — the stake:** Sym²(3) = 1⊕1′⊕1″⊕3 exactly. If the triplet survives,
  the standard A4-flavour-model Yukawa channels (1′, 1″) exist — the same
  fork is simultaneously the **last flavour escape** (G374/G375): excluded ⟹
  the flavour anchors are permanent; not excludable ⟹ a derived A4-triplet
  channel opens on the reactor-angle gap.

## The decisive localisation (T8)

As class functions on the seven classes (1, −1, order-4, order-3 ×2,
order-6 ×2):

    (χ₀+χ₁+χ₂) − χ_triplet = (0, 0, 4, 0, 0, 0, 0)

— supported **exactly on the order-4 (Q₈∖{±1}) class**. Consequences:

1. Any spectral functional (equivariant η, index, heat trace) separates the
   two family candidates **iff its order-4-class term is nonzero**. The
   exclusion computation localises on Q₈ — precisely where the correlation
   attack said to look, and precisely the class where the programme's
   S³/Q₈-vs-S³/T\* η-ledger machinery already computes nonzero terms.
2. If that term is nonzero where the family coefficient enters the committed
   spectral data, the triplet is **spectrally decided** (excluded or forced —
   either way the residual closes).
3. If it cancels, η/index cannot see the fork, and the exclusion must come
   from the **cover-module route**: Gate 333's unique conditional expectation
   lives on the threefold cover, whose GNS modules decompose in deck
   characters only, and the triplet is not pulled back from the deck quotient
   (T3) — in that case **residual (ii) merges with residual (i)** (the
   cover-pushforward identification, audit avenue A9): proving the
   identification would exclude the triplet automatically.

## Next

**Script 383 (named, not run):** exact equivariant η for the triplet twist on
S³/T\* by Hurwitz continuation (sc.330 machinery), extracting the
order-4-class term explicitly and comparing the triplet-twisted index/η
against the three index-one character sectors' requirement.

Either branch of T8's dichotomy advances the spine: a nonzero term closes
residual (ii) outright; a cancelling term proves A5 ≡ A9 and retires one of
the two residuals as an independent item.
