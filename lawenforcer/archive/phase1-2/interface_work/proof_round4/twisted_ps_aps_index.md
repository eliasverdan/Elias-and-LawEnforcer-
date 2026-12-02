# Genuinely Pati--Salam-twisted relative APS index

## Verdict

The compatibility warning can be resolved exactly once the bulk lift of
\(L_2\) is fixed.

For the selected coefficient/root lift,

\[
\boxed{
\left(
\operatorname{Ind}^{\rm PS}_{W,0},
\operatorname{Ind}^{\rm PS}_{W,1},
\operatorname{Ind}^{\rm PS}_{W,2}
\right)
=(-50,-42,-36).}
\]

The last two entries are exchanged if the generator of \(\mathbb Z_3\) is
inverted.

Thus the induced Pati--Salam bundle cannot be silently inserted into the
old spectator product.  Even the regular sum is

\[
-50-42-36=-128,
\]

not the spectator value

\[
16+16+16=48.
\]

The calculation also identifies the exact datum left open for a
non-minimal bulk extension: the relative self-intersection

\[
Q_W(x,x),\qquad x=c_1(L_2).
\]

---

## 1. Geometry and convention

The boundary is

\[
M=S^3/T^*,
\]

not the lens space \(L(3,1)\).  It is oriented as

\[
\partial P_{E_6}=M,\qquad \partial W=-M.
\]

Let \(u_a\) be the coefficient-line class of the \(a\)-th spin\(^{c}\)
sector, so that its determinant class is \(2u_a\).  Let

\[
x=c_1(L_2),\qquad L_2|_M=\ell_2.
\]

Choose a unitary connection that is flat on the fixed product collar and
write \(x=F_{L_2}/(2\pi i)\).  The relative square is

\[
Q_W(x,x)
=
\int_W
\left(\frac{F_{L_2}}{2\pi i}\right)^2.
\]

Thus \(Q_W\) is a relative differential/connection pairing with the collar
trivialization held fixed; it is not an unqualified absolute cup square on
a manifold with boundary.

The selected minimal mixed-root lift has

\[
x_{K3}^2=-2,\qquad x_P^2=-\frac43,
\]

and therefore

\[
\boxed{Q_W(x,x)=-2-\left(-\frac43\right)=-\frac23.}
\]

---

## 2. The induced \(V_{16}\)-bundle

For

\[
V_{16}
=
(\mathbf4,\mathbf2,\mathbf1)
\oplus
(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

the cocharacter weights are

\[
(-1)^6,\qquad
3^2,\qquad
(-3)^3,\qquad
5^3,\qquad
(-7)^1,\qquad
1^1.
\]

Hence

\[
\sum_iq_i=0,\qquad
\sum_iq_i^2=176.
\]

The associated bundle satisfies

\[
\operatorname{ch}(E_{16}^W)
=
\sum_i e^{q_ix}
=
16+88x^2
\]

through degree four.  The mixed term with \(u_a\) vanishes:

\[
\sum_i u_aq_ix
=
u_ax\sum_iq_i
=0.
\]

Thus the degree-four local index density is

\[
\left[
\widehat A\,e^{u_a}\operatorname{ch}(E_{16}^W)
\right]_4
=
16\widehat A_4+8u_a^2+88x^2.
\]

---

## 3. Exact boundary character decomposition

Because \(L_2|_M=\ell_2\), a cocharacter weight \(q\) contributes
\(\chi_{2q}\).  Reducing the weights modulo three gives

\[
\boxed{
E_{16}^W|_M
\cong
5\chi_0\oplus10\chi_1\oplus\chi_2.}
\]

More explicitly,

\[
(\mathbf4,\mathbf2,\mathbf1)
\longmapsto
2\chi_0\oplus6\chi_1,
\]

and

\[
(\bar{\mathbf4},\mathbf1,\mathbf2)
\longmapsto
3\chi_0\oplus4\chi_1\oplus\chi_2.
\]

After tensoring by the base sector \(\chi_a\), the three boundary
multiplicity vectors are

\[
\begin{array}{c|ccc}
a&\chi_0&\chi_1&\chi_2\\
\hline
0&5&10&1\\
1&1&5&10\\
2&10&1&5
\end{array}
\]

with the transposition \(\chi_1\leftrightarrow\chi_2\) under generator
inversion.

---

## 4. Boundary eta and rho terms

The exact eta ledger on \(M\) is

\[
\eta_0=\frac{167}{144},
\qquad
\eta_1=\eta_2=-\frac{25}{144},
\qquad
h_a=0.
\]

Therefore the eta invariants of the honestly twisted particle block are

\[
\begin{aligned}
\eta^{\rm PS}_0
&=5\eta_0+10\eta_1+\eta_2
=\frac{35}{9},\\
\eta^{\rm PS}_1
&=\eta_0+5\eta_1+10\eta_2
=-\frac{13}{9},\\
\eta^{\rm PS}_2
&=10\eta_0+\eta_1+5\eta_2
=\frac{95}{9}.
\end{aligned}
\]

Subtract the rank-sixteen spectator boundary term:

\[
\rho_a^{\rm PS/spect}
:=
\eta_a^{\rm PS}-16\eta_a.
\]

This gives

\[
\boxed{
\left(
\rho_0^{\rm PS/spect},
\rho_1^{\rm PS/spect},
\rho_2^{\rm PS/spect}
\right)
=
\left(
-\frac{44}{3},
\frac43,
\frac{40}{3}
\right).}
\]

Their regular sum vanishes:

\[
\sum_{a=0}^2\rho_a^{\rm PS/spect}=0.
\]

---

## 5. Relative APS formula

The spectator product has relative index

\[
16\,\operatorname{Ind}_{W,a}=16.
\]

Subtracting this spectator formula from the honestly twisted one removes all
base spin\(^{c}\) terms.  Because \(\partial W=-M\), the boundary difference
enters with \(+\rho/2\).  Hence

\[
\boxed{
\operatorname{Ind}^{\rm PS}_{W,a}
=
16+88Q_W(x,x)
+\frac12\rho_a^{\rm PS/spect}.}
\]

This is the exact answer for any common lift \(L_2\) with the specified
boundary character.

For the selected root lift \(Q_W(x,x)=-2/3\):

\[
\begin{aligned}
\operatorname{Ind}^{\rm PS}_{W,0}
&=
16-\frac{176}{3}-\frac{22}{3}
=-50,\\
\operatorname{Ind}^{\rm PS}_{W,1}
&=
16-\frac{176}{3}+\frac{2}{3}
=-42,\\
\operatorname{Ind}^{\rm PS}_{W,2}
&=
16-\frac{176}{3}+\frac{20}{3}
=-36.
\end{aligned}
\]

---

## 6. Independent cap-gluing check

Choose the minimal cap representatives

\[
u_{0,P}=0,\qquad
u_{1,P}=v,\qquad
u_{2,P}=-v,\qquad
x_P=-v,\qquad
v^2=-\frac43.
\]

For a coefficient line \(mv\), the cap APS index relative to the spin block
is

\[
I_P(m)
=
-\frac23m^2
+
\begin{cases}
0,&m\equiv0\pmod3,\\[2mm]
\frac23,&m\not\equiv0\pmod3.
\end{cases}
\]

This follows from

\[
\frac{(2mv)^2}{8}=-\frac23m^2
\]

and the exact rho correction

\[
-\frac12\rho(\chi_m,\chi_0)
=
\begin{cases}
0,&m\equiv0\pmod3,\\[2mm]
\frac23,&m\not\equiv0\pmod3.
\end{cases}
\]

Summing \(I_P\) over the sixteen cocharacter weights gives:

| \(a\) | \(\eta_a^{\rm PS}\) | cap index | closed K3 index | \(W\) index |
|---|---:|---:|---:|---:|
| \(0\) | \(35/9\) | \(-110\) | \(-160\) | \(-50\) |
| \(1\) | \(-13/9\) | \(-118\) | \(-160\) | \(-42\) |
| \(2\) | \(95/9\) | \(-124\) | \(-160\) | \(-36\) |

In every sector,

\[
I_{K3}=I_W+I_P=-160.
\]

The closed value also follows directly:

\[
\operatorname{Ind}_{K3}
\bigl(D_{u_a}\otimes E_{16}\bigr)
=
32+8u_a^2+88x^2
=
32-16-176
=-160.
\]

---

## 7. Determinant-line convention

If \(L_2\) in the cocharacter is instead the spin\(^{c}\) determinant line,
then its class is twice the coefficient class:

\[
x_{K3}^2=-8,\qquad
x_P^2=-\frac{16}{3},\qquad
Q_W(x,x)=-\frac83.
\]

Keeping the original coefficient-sector labels \(a=0,1,2\) fixed, the
boundary inversion swaps the two primitive rho terms.  The relative
indices are therefore

\[
\boxed{(-226,-212,-218)_{\rm fixed\ labels}.}
\]

The corresponding closed indices are \(-688\), and the cap indices are

\[
(-462,-476,-470)_{\rm fixed\ labels}.
\]

If one simultaneously renames the inverted boundary generator so that the
new primitive line is again called \(\ell_2\), the last two entries are
swapped and the same data read

\[
(-226,-218,-212),\qquad
(-462,-470,-476).
\]

The distinction is not merely a boundary relabelling.  On boundary
\(\mathbb Z_3\), multiplication by two only inverts the primitive character,
but in the bulk it replaces \(x\) by \(2x\) and quadruples the \(88x^2\)
contribution.  Relabelling explains only the interchange of the primitive
entries, not their change in magnitude.  The coefficient convention is
recovered only by applying the cocharacter to a chosen square root of the
determinant line.

---

## 8. No-restoration theorem

Return here to the coefficient-line convention and the fixed generator of
Sections 1--6.  For every common coefficient-line lift \(L_2\),

\[
\operatorname{Ind}^{\rm PS}_{W,1}
-\operatorname{Ind}^{\rm PS}_{W,0}=8,
\]

and

\[
\operatorname{Ind}^{\rm PS}_{W,2}
-\operatorname{Ind}^{\rm PS}_{W,1}=6.
\]

These differences are independent of \(Q_W(x,x)\).  In the
determinant-line convention the two primitive offsets are transposed, so
the displayed adjacent differences change, but the three rho offsets
remain unequal.  Therefore in either convention no choice of one common
bulk self-intersection can make all three indices equal to the spectator
value \(16\).

Summing the sectors gives

\[
\sum_a\operatorname{Ind}^{\rm PS}_{W,a}
=
48+264Q_W(x,x).
\]

The boundary rho terms cancel, but the bulk term does not.  On the selected
root branch this is

\[
48+264\left(-\frac23\right)=-128.
\]

Finally, the CPT-balanced selfadjoint completion has net Fredholm index zero.
That particle/antiparticle cancellation does not restore the spectator
particle-block index.

Thus:

\[
\boxed{
\text{the honestly twisted auxiliary family is not the spectator
three-family product}.}
\]

---

## 9. Consequence for the architecture

The two expressions

\[
[\mathcal V_{16}^X]\,
\operatorname{Ind}_{\rm APS}(D^+_{W,a})
\]

and

\[
\operatorname{Ind}_{\rm APS}
\bigl(D^+_{W,a}\otimes E_{16}^W\bigr)
\]

are inequivalent.

The first computes the scalar auxiliary multiplicity and then attaches the
physical Clifford atom on \(X\).  The second couples the auxiliary filling to
a bundle with genuine \(W\)-direction topology.  The projection formula
cannot identify them because

\[
\operatorname{ch}(E_{16}^W)=16+88x^2
\]

is not pulled back from a point.

Accordingly, a standalone paper must choose explicitly:

1. **two-geometry stable realization:** keep the APS problem scalar on
   \(W\), push its index to a point, and attach \(V_{16}\) on physical
   spacetime;
2. **twisted-filling theory:** couple \(E_{16}^W\) to the auxiliary Dirac
   operator and accept the recomputed indices above, followed by a new
   physical interpretation.

The old spectator value cannot be retained in option 2.

---

## 10. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 3671--3688:
  geometry and boundary orientation.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 6240--6304:
  exact eta ledger.
- Same source, lines 6133--6198: the \(v^2=-4/3\) cap normalization, rho
  correction and cap-index integrality.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 6389--6426:
  cap localization and APS gluing.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 6562--6614:
  selected mixed-root coefficient classes.
- `interface_work/proof_round2/inverse_character_extension_field.md`,
  Sections 2.2--2.4: noncanonical bulk line extension.
- `interface_work/proof_round3/delta_cocharacter_lift.md`, Sections 2, 3
  and 6: cocharacter, weights and preliminary Chern-character calculation.
