# Global completion of quantum Gate 4 (SC258)

## Result

For the selected relative-vacuum Lorentzian EFT on the spin, globally
hyperbolic backgrounds fixed by SC255, the global fermion anomaly vanishes for
the complete retained fermion representation.  The relative determinant line
has a flat unitary trivialization on each admissible background component, and
no compensating Chern-Simons term is required.

This closes the global residual left by SC257.  It does **not** modify the
monolith and it does not turn changes between distinct ADE/Wilson sectors into
continuous field-space loops.

## 1. Global gauge form seen by the retained fields

Write the simply connected product as

\[
\widetilde K=SU(4)\times SU(2)_L\times SU(2)_R .
\]

A central element is

\[
z(a,b,c)=(i^a\mathbf1_4,(-1)^b\mathbf1_2,(-1)^c\mathbf1_2),
\quad a\in\mathbb Z_4,\quad b,c\in\mathbb Z_2.
\]

On one matter generation

\[
R_{16}=(\mathbf4,\mathbf2,\mathbf1)
\oplus(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

trivial action requires

\[
a+2b=0\pmod4,
\qquad -a+2c=0\pmod4.
\]

The only solutions are the identity and

\[
\gamma=(-\mathbf1_4,-\mathbf1_2,-\mathbf1_2).
\]

The scalar \(\nu\in\mathbf{16}\), the adjoint fields, and the
\((\mathbf6,\mathbf2,\mathbf2)\) coset field are also invariant under
\(\gamma\).  Hence the faithful local-field image is

\[
K_{\rm f}=\frac{SU(4)\times SU(2)_L\times SU(2)_R}
{\langle\gamma\rangle}.
\]

Local fields alone do not decide whether the ultraviolet theory instead keeps
the covering group together with a diagonal \(\mathbb Z_2\) one-form symmetry;
that distinction is encoded by the spectrum of genuine line operators.  The
anomaly conclusion below is valid for both possibilities.  The quotient is the
faithful local-field image, not a selected physical global form; using the
cover only pulls the same anomaly character back once more.

## 2. The quotient embeds in Spin(10)

The standard maximal subgroup is

\[
K_{\rm f}\hookrightarrow \mathrm{Spin}(10),
\]

and the relevant branchings are

\[
\mathbf{16}\downarrow K_{\rm f}
=(\mathbf4,\mathbf2,\mathbf1)
\oplus(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

\[
\mathbf{45}\downarrow K_{\rm f}
=(\mathbf{15},\mathbf1,\mathbf1)
\oplus(\mathbf1,\mathbf3,\mathbf1)
\oplus(\mathbf1,\mathbf1,\mathbf3)
\oplus(\mathbf6,\mathbf2,\mathbf2).
\]

Thus every principal \(K_{\rm f}\)-bundle \(P\to Y\), including one that does
not lift to \(\widetilde K\), extends its structure group to a principal
\(\mathrm{Spin}(10)\)-bundle

\[
P_{10}=P\times_{K_{\rm f}}\mathrm{Spin}(10).
\]

The coupled Dirac operator in the Pati-Salam \(\mathbf{16}\) is precisely the
restriction of the Dirac operator in the chiral spinor \(\mathbf{16}\) of
\(\mathrm{Spin}(10)\).

## 3. Dai-Freed character

After the local anomaly polynomial vanishes, the global anomaly of a chiral
representation \(R\) on honest spin spacetimes is the Dai-Freed homomorphism

\[
\alpha_R:\Omega^{\mathrm{Spin}}_5(BK_{\rm f})\longrightarrow U(1),
\qquad [Y,P]\longmapsto \exp(2\pi i\,\eta_R(Y,P)).
\]

Wan and Wang compute

\[
\Omega^{\mathrm{Spin}}_5(B\mathrm{Spin}(n))=0,
\qquad n\ge 7,
\]

in particular for \(n=10\).  See their Table 21 in
[arXiv:1910.14668](https://arxiv.org/abs/1910.14668).  The local anomaly of the
four-dimensional chiral \(\mathbf{16}\) of \(\mathrm{Spin}(10)\) also
vanishes.  Consequently its exponentiated eta invariant is the trivial
character.

Let \(j:K_{\rm f}\hookrightarrow\mathrm{Spin}(10)\).  Naturality gives

\[
\alpha_{16}^{K_{\rm f}}
=(Bj)_*^{\,*}\alpha_{16}^{\mathrm{Spin}(10)}=1.
\]

This is the key global step.  It proves triviality on every mapping torus for
the actual representation without needing the full abstract group
\(\Omega^{\mathrm{Spin}}_5(BK_{\rm f})\): even if that bordism group contains
classes associated with non-liftable quotient bundles, the fermion anomaly
character kills all of them because it factors through the zero
\(\mathrm{Spin}(10)\) bordism group.

For comparison, the covering Pati-Salam group has
\(\Omega^{\mathrm{Spin}}_5\cong\mathbb Z_2\oplus\mathbb Z_2\), the two factors
being the ordinary Witten anomalies of \(SU(2)_L\) and \(SU(2)_R\).  This is
the result of Davighi, Gripaios and Lohitsiri,
[arXiv:1910.11277, section 6.2](https://arxiv.org/abs/1910.11277).  One
\(\mathbf{16}\) contains four doublets of each factor, so both characters are
already trivial.  The Spin(10) argument additionally controls the quotient
bundles that this covering-group calculation does not see.

The retained fermion content is three chiral \(\mathbf{16}\)s plus two Weyl
\(\mathbf{45}\)s paired into one vectorlike Dirac \(\mathbf{45}\).  Therefore

\[
\alpha_{\rm total}
=(\alpha_{16})^3\,
\alpha_{45,L}\alpha_{45,R}^{-1}=1.
\]

Pure gravitational mapping tori are included: the underlying spin bordism
group in degree five is also trivial, and there is no four-dimensional local
pure-gravitational anomaly.

## 4. Determinant-line trivialization

SC257 established zero curvature of the determinant-line connection by
cancellation of the local anomaly polynomial.  The preceding bordism argument
establishes unit holonomy around every closed gauge/gravity loop.  A Hermitian
line with flat connection and trivial holonomy admits a unit-norm parallel
section on each connected component.  Choose its value at the SC247 reference
vacuum; parallel transport then gives a path-independent relative determinant.

The vectorlike \(\mathbf{45}\) pairing is compatible with the ordinary
physical involution.  For the chiral sector the unitary Dai-Freed phase is one,
so the reference normalization can be chosen compatibly on involution-related
components.  No anomalous phase or non-real counterterm is introduced.

Because the anomaly character is already trivial, no five-dimensional
Chern-Simons compensator is needed.  There is therefore no residual
large-gauge level-quantization condition to prove for Gate 4.

## 5. Wilson and ADE data

SC255 fixed the primitive ADE cap and the Wilson data as matching/background
labels, not dynamical timelike-boundary data.  Gate 4 must therefore distinguish
two statements.

1. A genuine closed loop of admissible gauge/gravity backgrounds within the
   fixed Wilson/ADE sector defines a \(K_{\rm f}\) mapping torus.  Extending its
   structure group to \(\mathrm{Spin}(10)\) proves eta holonomy one.
2. Replacing the ADE cap or Wilson representation by a different discrete
   label is not a loop in the selected EFT background space.  Comparing or
   summing over such sectors would define a larger theory and needs a separate
   gluing/superselection analysis.

The older \(T^*\) eta scripts remain useful boundary spectral checks, but they
do not replace the mapping-torus theorem.  In particular, SC189's proposed
shift \(W\mapsto\omega W\) is explicitly conditional on identifying the deck
\(\mathbb Z_3\) with a gauge redundancy.  That identification is not valid as
a full Pati-Salam centre operation: for \(\omega^3=1\),

\[
\det(\omega\mathbf1_4)=\omega^4=\omega\ne1,
\]

so \(\omega\mathbf1_4\notin SU(4)\).  The colour \(\mathbb Z_3\) is the centre
of the unbroken \(SU(3)_C\) subgroup, not of \(SU(4)\).  Unless an independent
geometric theorem proves that two Wilson backgrounds are gauge equivalent,
the shift connects distinct background sectors and cannot impose a fermion
measure constraint.  The conditional mod-three generation selector is
therefore not used in closing Gate 4.

## Verdict

**Gate 4 is closed for the selected relative-vacuum EFT.**  Local BRST anomaly
coefficients vanish (SC257), and the complete global Dai-Freed character is
trivial (SC258).  The physical statement is representation-specific: it proves
that the retained \(3\times\mathbf{16}\) plus Dirac-\(\mathbf{45}\) determinant
exists globally over the admissible fixed-sector background space.  It does
not claim that every hypothetical representation of \(K_{\rm f}\) is
anomaly-free, nor does it silently sum over different ADE/Wilson sectors.

### Gate 593 successor postscript

Gate 593 sharpens this scope.  If the deck \(\mathbb Z_3\) is promoted to a
four-dimensional gauged internal symmetry, assigning one \(\mathbf{16}\) a
uniform nonzero deck charge is anomalous and is conditionally excluded.  The
regular assignment \((0,1,2)\), and every amplification by any number of such
regular triples, cancels the tested anomaly characters; anomaly freedom
therefore does not select exactly one triple.  It also does not choose the
product cover over its diagonal-\(\mathbb Z_2\) quotient, or fix the genuine
Wilson/'t Hooft line lattice and discrete theta datum.  Finally, the bare
\(L\!\leftrightarrow\!R\) swap sends the chiral \(\mathbf{16}\) to its complex
conjugate and is not by itself a symmetry of that chiral matter theory.

Primary references:

- [Wan--Wang, *Beyond Standard Models and Grand Unifications: Anomalies,
  Topological Terms, and Dynamical Constraints via Cobordisms*](https://arxiv.org/abs/1910.14668)
- [Davighi--Gripaios--Lohitsiri, *Global anomalies in the Standard Model(s)
  and Beyond*](https://arxiv.org/abs/1910.11277)
- [Witten--Yonekura, *Anomaly Inflow and the Eta-Invariant*](https://arxiv.org/abs/1909.08775)

## Reproduction

```powershell
python scripts/258_global_quantum_anomaly_completion.py
```
