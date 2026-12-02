# Internal compact-Clifford algebra classification (SC269)

## Outcome

The minimal gauge-active real algebra is internally forced by the SC268 signed
spectral module. It is not necessary to import the Pati--Salam algebra from an
almost-commutative model.

The result is

\[
 \boxed{\mathcal A_{K}^{\min}
 =M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R}
\]

and

\[
 \boxed{\operatorname{Der}_*(\mathcal A_K^{\min})
 =\mathfrak{su}(4)\oplus\mathfrak{su}(2)_L
  \oplus\mathfrak{su}(2)_R}.
\]

The proof uses only data already derived from the metric bundle:

- the DeWitt `6+4` Cartan split;
- the chiral spinor branching
  `(4,2,1)+(bar 4,1,2)`;
- the `8_L+8_R` signed spectral flag;
- complex versus quaternionic representation type;
- charge conjugation and the inherited Majorana real structure;
- minimal faithful action, meaning no algebra summand invisible to the
  Clifford-generated module.

## 1. Classification principle

Every finite-dimensional real C-star algebra is a direct sum of factors

\[
 M_n(\mathbb R),\qquad M_n(\mathbb C),\qquad M_n(\mathbb H).
\]

Their defining complex modules have, respectively, real, complex and
quaternionic Schur type. Conversely, the division algebra in the commutant of
an irreducible real representation determines which factor occurs.

For the three simple compact Lie factors already obtained in SC268, the
spectral spinor supplies their minimal defining modules:

| factor | module | Schur type | forced real algebra |
|---|---:|---|---|
| colour | `4` and `bar 4` | complex | `M4(C)` |
| weak left | `2_L` | quaternionic | `H_L` |
| weak right | `2_R` | quaternionic | `H_R` |

This is stronger than matching Lie-algebra dimensions. The accidental
isomorphisms

\[
 \mathfrak{so}(6)\cong\mathfrak{su}(4),\qquad
 \mathfrak{so}(3)\cong\mathfrak{su}(2)
\]

would otherwise allow factors such as `M6(R)`, `M3(R)` or `M2(C)`. They are
excluded because their defining modules have the wrong dimension or Schur
type.

## 2. Why the colour factor is `M4(C)`

The centre of `SU(4)` contains `i I_4`. It acts by `i` on the `4` and by
`-i` on the conjugate `bar 4`. Hence the two representations are not
complex-linearly equivalent: the colour module is genuinely complex type.

Among simple real matrix algebras with a four-dimensional irreducible complex
module:

- `M4(R)` is real type;
- `M2(H)` is quaternionic type;
- `M4(C)` is complex type.

Therefore the colour algebra is uniquely `M4(C)`.

Its star derivations are inner and traceless:

\[
 \operatorname{Der}_*(M_4(\mathbb C))\cong\mathfrak{su}(4),
 \qquad\dim=15.
\]

## 3. Why each weak factor is quaternionic

On a weak doublet, let

\[
 \epsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix},
 \qquad \mathcal Q=\epsilon\circ\text{complex conjugation}.
\]

Then `Q^2=-1`, and `Q` commutes with the defining `SU(2)` action. Thus the
weak doublet is quaternionic type. The unique minimal simple real algebra with
a two-complex-dimensional quaternionic defining module is `H`.

The Cartan flag distinguishes the two inequivalent weak chiral slots, so it
forces two ideals:

\[
 \mathbb H_L\oplus\mathbb H_R.
\]

Each has

\[
 \operatorname{Der}_*(\mathbb H)\cong\mathfrak{sp}(1)
 \cong\mathfrak{su}(2),\qquad\dim=3.
\]

Adding the factors gives `15+3+3=21` without selecting the answer by hand.

## 4. Explicit real bimodule

The particle space is

\[
 \mathcal H_P
 = (\mathbb C^2_L\otimes\mathbb C^4)
 \oplus(\mathbb C^2_R\otimes\overline{\mathbb C^4}),
 \qquad\dim_{\mathbb C}\mathcal H_P=16.
\]

Adjoin its charge-conjugate space `H_A`, giving a 32-dimensional complex
particle/antiparticle module. On particle blocks the two quaternionic factors
act on the weak tensor factor; on antiparticle blocks `M4(C)` acts on the
colour factor. Charge conjugation transports the latter into the opposite
action on particles.

For `a,b in A_K^min`, SC269 verifies

\[
 [\pi(a),J\pi(b)^*J^{-1}]=0.
\]

Because a base derivative `partial_mu pi(a)` retains the same tensor-factor
pattern,

\[
 [[D_X,\pi(a)],J\pi(b)^*J^{-1}]=0.
\]

The Cartan-oriented vertical operator `B_J` is scalar in Plancherel space
times the signed flag and commutes with `pi(A_K^min)`. Thus the vertical part
also satisfies the first-order condition.

This constructs the required real bimodule internally; it is not merely a
dimension count.

## 5. Why larger algebras are excluded

If one remembers only the `8+8` flag, its full associative envelope is

\[
 M_8(\mathbb C)\oplus M_8(\mathbb C),
\]

with derivation dimension `126`. Forgetting even the flag permits
`M16(C)`, with derivation dimension `255`.

Both fail the derived Clifford-factor condition: they mix the colour and weak
tensor factors and do not preserve their real Schur types. The full-spin
Clifford filtration therefore does real work; the rank-16 projector alone
would not select Pati--Salam.

## 6. The central `U(1)` issue

There are two possible differential calculi, and they must not be conflated.

An unrestricted **complex module** connection sees

\[
 \mathfrak u(4)\oplus\mathfrak{su}(2)_L
 \oplus\mathfrak{su}(2)_R,
\]

of dimension 22. Its extra direction is the central `i I_4`.

The inherited object, however, is a real Majorana--Weyl Spin module and an
algebra-automorphism/Clifford connection, not a freely enlarged Spin-c module.
The central generator obeys

\[
 C(iI)C^{-1}=-iI
\]

and is not a real infinitesimal spin transformation. Equivalently, central
phases normalize the complex matrix algebra but act trivially as inner
automorphisms; they are absent from its star-derivation algebra. Therefore the
real Spin/derivation calculus has exactly 21 directions.

Allowing the 22nd direction would be a new Spin-c enlargement of the original
metric-bundle ontology. It is not generated by the real Clifford spectral
module and is consequently excluded, rather than removed by an externally
chosen unimodularity condition.

## 7. Scope of uniqueness

The classification is unique in the physically relevant minimal sense.
Abstract commutative summands `R` or `C` with zero derivation algebra can always
be appended to a finite algebra. They would:

- act trivially or introduce gauge-neutral duplicated sectors;
- create no new inner derivations;
- not be generated by the compact Clifford action;
- be invisible to the signed spectral module used in the proof.

The minimal-generated-algebra condition removes these spectators. Apart from
left/right orientation exchange and finite central quotients, every
noncommutative factor is fixed.

## 8. Theorem status

The algebra-selection part of the SC268 bridge is now closed:

\[
 (6,4)+S^++\mathcal J+C+\text{minimal faithful action}
 \Longrightarrow
 M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R.
\]

The corresponding real derivation-valued connections are

\[
 \Omega^1\!\left(X,
 \mathfrak{su}(4)\oplus\mathfrak{su}(2)_L
 \oplus\mathfrak{su}(2)_R\right),
\]

so they supply 21 independent vector fields. Combined with the positive
spin-trace form proved in SC268 and compact BRST reduction, this gives 42
positive transverse polarizations.

What remains for the complete spectral theorem is analytic rather than
algebraic: promote the `A`-free oriented square-root family and all
derivation-valued fluctuations to one fixed-domain off-vacuum semifinite
family, and derive its Yang--Mills coefficient from the relative spectral
action.

## Reproduction

Run: `python scripts/269_internal_clifford_algebra_classification.py`
