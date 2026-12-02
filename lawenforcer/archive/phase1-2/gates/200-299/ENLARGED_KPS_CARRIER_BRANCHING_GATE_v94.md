# Enlarged Pati--Salam carrier branching gate (SC282)

## Outcome

The remaining non-postulatory carrier route reaches a precise obstruction at
its first representation-theoretic gate.

There is a canonical *form* for an enlarged principal carrier:

\[
 P_\iota
 =SL(4,\mathbb R)\times_{\mathrm{Spin}(4)}K_{\rm PS},
 \qquad
 K_{\rm PS}
 =\mathrm{Spin}(6)\times\mathrm{Spin}(4).
\]

But it requires a homomorphism

\[
 \iota:\mathrm{Spin}(4)\longrightarrow K_{\rm PS}
\]

whose associated chiral sixteen restricts to the actual homogeneous spin
type used by SC226--SC280. No such homomorphism exists:

\[
 \boxed{
 S^+|_{\iota(\mathrm{Spin}(4))}
 \not\cong S_9
 \quad\text{for every }\iota.
 }
\]

Thus one may construct an abstract \(K_{\rm PS}\)-bundle, or preserve the
actual \(S_9\) spectral carrier, but not both by canonical extension of
structure group. A full vertical \(K_{\rm PS}\) Dirac avoids this finite-module
branching problem only by adding 21 spectral directions, changing the total
spectral order from 13 to 34.

No monolith edit has been made.

## 1. The canonical candidate

Put

\[
 G=SL(4,\mathbb R),\qquad
 H=\mathrm{Spin}(4),\qquad
 F_0=G/H.
\]

The actual spin bundle is

\[
 E_{S_9}=G\times_HS_9.
\]

If the Cartan-stabilizer group \(K_{\rm PS}\) is to act as a genuine principal
gauge symmetry over the same homogeneous base, the natural construction is
extension of structure group:

\[
 P_\iota=G\times_HK_{\rm PS}.
\]

The associated chiral spin bundle would be

\[
 E_\iota=P_\iota\times_{K_{\rm PS}}S^+
 \cong G\times_H\left(S^+|_\iota\right).
\]

Consequently, recovering the already derived vacuum bundle and its
SC226/SC279 trace requires

\[
 \boxed{S^+|_\iota\cong S_9.}
\]

This is not optional bookkeeping. The Plancherel carrier, its \(M\)-characters,
the forced \(D_2^\pm\) sector and the absolute trace coefficients all depend
on the isotropy representation.

## 2. The two representations

Write

\[
 H=SU(2)_A\times SU(2)_B.
\]

The actual tangent-spin module derived in SC226 and reconstructed explicitly
in SC275 is

\[
 \boxed{
 S_9=({\bf4},{\bf2})\oplus({\bf2},{\bf4}),
 }
\]

where \({\bf n}\) denotes the \(n\)-dimensional irreducible \(SU(2)\)
representation. Both summands are irreducible, inequivalent and occur with
multiplicity one.

The Cartan chiral module from SC268 is

\[
 \boxed{
 S^+
 =({\bf4}_C,{\bf2}_L,{\bf1})
  \oplus(\overline{\bf4}_C,{\bf1},{\bf2}_R)
 }
\]

under

\[
 K_{\rm PS}
 =SU(4)_C\times SU(2)_L\times SU(2)_R.
\]

The equality of their complex dimensions does not imply equality as
\(H\)-modules.

## 3. Classification of the weak restrictions

For a homomorphism

\[
 SU(2)_A\times SU(2)_B\longrightarrow SU(2),
\]

the two simple images must commute. Since the centralizer of a noncentral
connected subgroup in \(SU(2)\) is its centre, at most one simple factor can
map nontrivially. Hence a defining weak doublet restricts in exactly one of
the following ways:

\[
 ({\bf2},{\bf1}),\qquad
 ({\bf1},{\bf2}),\qquad
 2({\bf1},{\bf1}).
\]

This applies independently to \(SU(2)_L\) and \(SU(2)_R\).

## 4. Exact branching obstruction

Each of the two eight-dimensional summands of \(S^+\) is invariant under
\(\iota(H)\). If their direct sum were \(S_9\), which contains precisely two
inequivalent multiplicity-one eight-dimensional irreducibles, each block
would have to equal one target block.

To obtain

\[
 ({\bf4},{\bf2})
\]

from the first block, the restriction is forced to be

\[
 {\bf4}_C|_H=({\bf4},{\bf1}),
 \qquad
 {\bf2}_L|_H=({\bf1},{\bf2}).
\]

To obtain

\[
 ({\bf2},{\bf4})
\]

from the second block, it is forced to be

\[
 \overline{\bf4}_C|_H=({\bf1},{\bf4}),
 \qquad
 {\bf2}_R|_H=({\bf2},{\bf1}).
\]

But every finite-dimensional \(SU(2)\) representation is self-conjugate.
Therefore, for any embedding of \(H\) into \(SU(4)_C\),

\[
 \overline{\bf4}_C|_H
 \cong{\bf4}_C|_H.
\]

It cannot be simultaneously \(({\bf4},{\bf1})\) and
\(({\bf1},{\bf4})\). Thus

\[
 \boxed{\text{no compatible embedding }\iota\text{ exists}.}
\]

The exhaustive representation-ring calculation in SC282 includes reducible
four-dimensional colour restrictions as well. They cannot evade the proof:
tensoring a reducible colour restriction with a weak doublet leaves an
invariant decomposition, whereas each target eight-dimensional block is
irreducible. The remaining irreducible possibility
\(({\bf2},{\bf2})\) also splits because

\[
 {\bf2}\otimes{\bf2}={\bf3}\oplus{\bf1}.
\]

Finite central quotients do not repair this Lie-algebra branching failure.

## 5. Classification of alternative sixteen-dimensional extensions

There is an abstract loophole, but it does not preserve the derived Cartan
spin/Clifford module.

Because \(S_9\) contains exactly two inequivalent irreducible
eight-dimensional \(H\)-summands, any semisimple 16-dimensional extension
must be a sum of two eight-dimensional \(K_{\rm PS}\)-irreducibles. SC282
exhausts all such product representations. Faithful extensions exist, for
example

\[
 ({\bf4},{\bf2},{\bf1})
 \oplus({\bf1},{\bf4},{\bf2}),
\]

with a suitable embedding of \(H\). It restricts to
\(({\bf4},{\bf2})\oplus({\bf2},{\bf4})\).

But every compatible extension has a colour-singlet eight-dimensional block.
No compatible extension has \(SU(4)\) acting on both target blocks, and none
is

\[
 ({\bf4},{\bf2},{\bf1})
 \oplus(\overline{\bf4},{\bf1},{\bf2}).
\]

Thus the abstract extensions abandon the SC268--SC269 Cartan chiral module,
its colour-conjugate block, its real structure and its internally derived
Clifford algebra action. Selecting one of them would be new representation
input, not a consequence of the existing metric bundle.

This strengthens the gate:

\[
 \boxed{
 \text{actual }S_9\text{ can be extended abstractly, but not as the
 derived Pati--Salam Cartan-spin module}.
 }
\]

## 6. What does exist

The result does not say that abstract Cartan-adapted
\(K_{\rm PS}\)-principal bundles do not exist. The DeWitt Cartan flag supplies
such a reduction at the level of ten-dimensional frames.

What fails is the simultaneous identification

\[
 \boxed{
 \text{Cartan }K_{\rm PS}\text{ spin carrier}
 +\text{ actual }S_9\text{ bundle}
 +\text{ SC226/SC279 vacuum trace}.
 }
\]

Choosing the Cartan chiral module changes the homogeneous isotropy type and
therefore requires a new Plancherel calculation. Choosing \(S_9\) preserves
the vacuum theory but supplies no \(K_{\rm PS}\) action extending its
\(\mathrm{Spin}(4)\) action.

## 7. Full vertical carrier alternative

One can avoid asking for a finite-module extension by retaining the full
principal \(K_{\rm PS}\) fibre and adding a vertical compact Dirac operator.
Then all 21 generators act genuinely and the vertical Casimir controls them.

This is not a completion of the present spectral theory. The principal
carrier has dimension

\[
 \dim F_0+\dim K_{\rm PS}=9+21=30.
\]

Its compact vertical heat factor has order 21. Tensoring it with the
minimal-principal radial order 9 gives fibre order

\[
 d_{\rm fibre}=9+21=30,
\]

and including the four-dimensional spacetime base gives

\[
 \boxed{d_{\rm total}=34,}
\]

not 13. Its heat coefficients require a new vertical metric scale and a new
trace. Projecting back to a finite \(K_{\rm PS}\) representation removes the
vertical control and returns to the incompatible branching gate.

## 8. Decision

The enlarged-carrier programme therefore divides into three possibilities.

1. **Preserve the physical vacuum carrier.** Then the genuine symmetry is the
   six-dimensional homogeneous isotropy action of SC280; the 15 colour
   generators do not extend.
2. **Use a different finite sixteen.** Abstract extensions exist, but every
   compatible one has a colour-singlet half and abandons the derived
   Cartan-spin/charge-conjugation module.
3. **Use the Cartan chiral sixteen.** Then \(K_{\rm PS}\) acts, but the vacuum
   \(K\)-type and its SC226--SC279 Plancherel theory must be replaced.
4. **Use the full principal \(K_{\rm PS}\) carrier.** Then all generators are
   controlled, but the resulting theory has total spectral order 34 and
   contains a new vertical scale and trace.

None is the required parameter-free enlargement that preserves what has
already been derived. The non-postulatory route is therefore blocked unless a
new geometric theorem produces a different 16-dimensional carrier together
with its own Plancherel measure and proves why it supersedes the actual
tangent-spin \(S_9\) bundle.

At the current boundary, the relative-vacuum EFT remains the only formulation
that preserves the established vacuum spectral data while allowing an
independent Pati--Salam connection. In that formulation the connection is
independent low-energy field data, not a derived fluctuation of the present
metric-fibre Dirac operator.

## Reproduction

Run:

    python scripts/282_kps_carrier_branching_gate.py
