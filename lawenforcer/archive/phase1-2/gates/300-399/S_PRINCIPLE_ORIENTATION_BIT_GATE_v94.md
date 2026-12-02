# The (S)-principle gate on the charged determinant-line orientation bit (v94)

**Gate:** 414 — 2026-08-03
**Certificate:** `scripts/414_s_principle_orientation_bit.py` (15/15; numpy only)
**Consumes:** Gate 413 (kappa_Delta accounting), Gate 324 §3 (sign audit),
Gate 336 (bosonic-exchange positivity), sc.244/245 ((S)-bit precedent),
sc.302 / three-gate closure (spectral gap)
**Question (as posed by Gate 413):** is the charged determinant-line
orientation bit — the one escape that could flip the Gate-324 six-channel
factor \(\omega+\bar\omega=-1\to+1\) — fixed by the committed
(S)-principle, following the sc.244/245 precedent?

## Executive verdict

**The question dissolves: there is no charged orientation bit to fix.**
Within the committed kinematics (deck-covariant, \(J\)-real, gapped shell
operator with a deck-invariant inner product) the following are theorems,
each verified exactly on an explicit finite model:

1. **J-conjugate pairing (T1).**  The antilinear \(J\) flips the deck
   character, so the Majorana bilinear
   \(\mathcal A(\psi,\phi)=\langle J\psi,\mathscr B\phi\rangle\) is
   character-off-diagonal on the charged sector: \(W_1\) pairs only with
   \(W_2\).  The charged Pfaffian factorizes,
   \(\operatorname{Pf}(\mathcal A_{\rm ch})=\varepsilon\det(\mathscr
   B_{12})\) with a single ordering constant, and every \(J\)-compatible
   frame change multiplies it by \(|\det V_1|^2>0\).  The charged
   determinant line is **canonically oriented**; the frame that would flip
   the sign is provably \(J\)-incompatible, i.e.\ not a symmetry of the
   committed data.
2. **Where a bit could live (T2).**  On the physical \(J^2=-1\) branch,
   \(J\)-commuting (quaternionic) neutral frames have \(\det V_0=+1\)
   exactly: no bit exists anywhere.  On a \(J^2=+1\) internal branch a
   \(\mathbb Z_2\) Pfaffian bit exists — but only in the
   \(J\)-self-conjugate **neutral** sector, as one **global** sign of the
   fermionic measure.
3. **Global bits are self-energy-invisible (T3).**  A field-independent
   measure sign shifts \(\log\operatorname{Pf}\) by the constant
   \(i\pi\) and cancels in every two-point function: \(\Pi_S\) and
   \(\Pi_6\) are invariant.  This is precisely the status of the
   committed (S)-bit of sc.244/245 — a global measure orientation.  The
   (S)-principle fixed it there; whichever way it is fixed, it bears on
   no self-energy.
4. **Consequence (T4).**  The determinant-only contribution to
   \(\Pi_6\) is **sign-definite negative**: the arithmetic
   \(\omega+\bar\omega=-1\) is unconditional under the canonical
   orientation.  Gate-324's "nontrivial determinant orientation" escape
   is **closed** — upgrading sc.413's magnitude bound (flip would supply
   \(\le0.043\) of threshold) to a structural exclusion.  With
   wall-crossing excluded locally by the committed spectral gap
   (premise verified on the probe path; sc.302 strict gap, Feshbach
   \(\delta\)-gap), the Gate-324 escape list for the six-channel reduces
   to its bosonic/vertex entries.

## Standing after this gate

\[
\boxed{\ \kappa_\Delta>0\iff\text{supercritical bosonic mediator data.}\ }
\]

Within the committed record the Gate-334 two-mediator plane is now the
**unique** surviving route, and it is an existence/magnitude question
only: bosonic exchange has the right sign automatically
(\(\Pi_6=L^TH^{-1}L\succeq0\), Gate 336), and the requirement is
\(\operatorname{Tr}T_6>4\mu\kappa^2\), i.e.\ \(c_6>\mu\kappa^2/75\)
with the \(\pm18\%\) one-loop band of Gate 413.  Equivalently: either
the boundary/ALE sector contains a supercritical bosonic exchange in the
exterior-square channel, or the rank-one selector is a boundary datum of
the theory.  The sign side of the selector problem is settled; only the
existence side remains, and it coincides with the mediator-existence
question the programme has already isolated (Gates 334–337).

## Scope and honesty

- The theorems are basis-free consequences of deck covariance,
  \(J\)-reality, deck invariance of the inner product, and the gap; the
  finite model in the certificate realizes exactly these committed
  properties and nothing else.
- This gate computes no microscopic \(\Pi_6\) magnitude; it eliminates
  the last fermionic sign escape.  Wall-crossing is excluded only
  locally at the gapped background (the regime in which Gate-324's
  two-point inequalities are formulated), not globally in field space.
- Nothing here uses or constrains the value of the (S)-bit itself; the
  gate shows the six-channel question is independent of it.
