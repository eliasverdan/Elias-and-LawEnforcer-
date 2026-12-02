# One-added oriented-tensor flavour-fit gate (v94)

**Gate 346 — 2026-07-20**

## Result

The smallest independently normalized extension of the Gate-343 boundary
surface has now been tested.  Keep the winning first residue assignment

\[
q=(q_u,q_d,q_\nu,q_e)=(1,-1,0,1)
\]

and add one common complex coefficient \(\eta\) multiplying one canonical
unit-Frobenius Hermitian tensor outside
\(V_4=\operatorname{span}_{\mathbb C}\{I,C,S,X\}\):

\[
Y_f=a_fI+b_fC+c_fS+q_f\xi X+r_f\eta Z.
\]

The three minimal oriented candidates were

\[
Z\in\{i[X,C],\ i[X,S],\ i[C,S]\}.
\]

The winning bounded fit is

\[
\boxed{Z=i[X,C],\qquad r=(r_u,r_d,r_\nu,r_e)=(0,1,1,0)}
\]

with

\[
\boxed{\chi^2_{\rm bench}=2298.18,\qquad
       {\rm RMS}_{\rm standardized}=10.7196,\qquad
       \Delta_{\rm mass}^{\max}=1.10377\ {\rm dex}.}
\]

This is a genuine improvement over Gate 343:

\[
{3538.18\over2298.18}=1.53956,
\]

so the added tensor lowers \(\chi^2\) by about \(35.0\%\).  It nevertheless
fails the declared benchmark by a wide margin.  The result rules out this
minimal one-common-tensor repair within the bounded search; it is not a
global theorem over every possible tensor, residue assignment and optimizer
start.

## 1. Exact parameter cost

The original surface has twelve real coefficients and one common complex
\(\xi\), hence fourteen continuous real parameters.  The extension adds only
the modulus and phase of one common \(\eta\):

\[
12+2+2=16.
\]

The four entries of \(r_f\in\{0,\pm1\}\) are discrete residue data, not
continuous fitted coefficients.  Simultaneous sign reversal
\((r,\eta)\mapsto(-r,-\eta)\) reduces the 81 raw assignments to 41 exact
sign classes.  No species-dependent magnitude was introduced.

Each candidate \(Z\) was checked to be Hermitian, traceless, unit normalized,
and linearly independent of \(V_4\).  Thus the calculation tests a genuine
fifth boundary direction rather than a reparametrization of Gate 343.

## 2. Bounded search

The anti-hang search was deliberately finite and checkpointed:

1. scan all \(3\times41=123\) tensor/residue combinations algebraically;
2. send the best two residue classes in each tensor family through a six-step
   full-matrix RGE screen;
3. refine the best screened class from each family with twenty RK4 steps;
4. give three bounded local starts to the leading family and one to each of
   the other two;
5. evaluate the winner independently with 40 and 80 RK4 steps.

All four complex \(3\times3\) Yukawa matrices are evolved without projection.
The final 40-to-80-step difference is

\[
1.27\times10^{-6}
\]

in standardized-residual units, far below the phenomenological misses.  The
winning Jacobian has rank \(16/16\), with condition number
\(1.74\times10^6\).

The algebraic scan is exhaustive over the three declared tensors and their
41 residue classes.  The RGE refinement is a bounded screen of the leading
classes, not an exhaustive global likelihood optimization.

## 3. Winning point

The two common complex amplitudes are

\[
|\xi|=4.66741\times10^{-5},\qquad \arg\xi=3.14001,
\]

\[
|\eta|=6.02253\times10^{-14},\qquad \arg\eta=-0.04822.
\]

The small absolute value of \(\eta\) is not by itself decoupling: the winning
residue acts in the neutrino sector, whose Dirac Yukawa scale is tiny.  The
same common coefficient also carries \(r_d=1\), but is consequently
negligible in the down sector.  The optimization has therefore used the fifth
tensor primarily as a neutrino-scale correction, rather than as a common
quark–lepton hierarchy repair.

The fitted-to-target singular-value ratios are

| species | generation 1 | generation 2 | generation 3 |
|---|---:|---:|---:|
| \(u\) | 0.9843 | 12.6989 | 0.5202 |
| \(d\) | 1.0147 | 0.7951 | 1.2934 |
| \(\nu\) | 1.0413 | 1.4178 | 0.6776 |
| \(e\) | 0.9997 | 1.0639 | 0.7739 |

The largest mass error is the charm-like singular value, high by a factor
\(12.70\), or \(1.10377\) dex, against the declared \(0.03\)-dex tolerance.

The mixing comparison is

| observable | target | fit |
|---|---:|---:|
| \(s_{12}^{\rm CKM}\) | 0.2250 | 0.2352 |
| \(s_{23}^{\rm CKM}\) | 0.04182 | 0.02542 |
| \(s_{13}^{\rm CKM}\) | 0.003732 | 0.003587 |
| \(\delta_{\rm CKM}\) | 1.196 | 3.14194 |
| \(s_{12}^{\rm PMNS}\) | 0.5514 | 0.5624 |
| \(s_{23}^{\rm PMNS}\) | 0.7570 | 0.9540 |
| \(s_{13}^{\rm PMNS}\) | 0.1490 | 0.1400 |
| \(\delta_{\rm PMNS}\) | 3.4383 | 2.8411 |

The CKM magnitudes improve substantially, but the CKM phase is driven close
to the CP-conserving value \(\pi\), while the up hierarchy remains badly
wrong.

## 4. What the failure means

Gate 346 separates two claims that should not be conflated.

First, a fifth oriented direction is phenomenologically useful.  The
\(35\%\) reduction in \(\chi^2\) is too large to dismiss as numerical noise,
and the full-rank Jacobian shows that the two added real inputs are locally
active.

Second, one common normalization is still too restrictive.  In the winning
assignment the neutrino scale forces \(|\eta|\) to be tiny, making the same
tensor ineffective in the down sector; assignments that use the new tensor
more directly in quarks rank worse in the declared bounded search.  The
remaining charm hierarchy and CKM-phase errors therefore cannot be repaired
by this single shared coefficient.

The conclusion is

\[
\boxed{\text{one extra common oriented tensor is useful but insufficient}.}
\]

Adding further abstract tensors one at a time would now amount to introducing
unmatched flavour data without a physical origin.  The higher-leverage next
gate is the renormalizable Pati–Salam completion containing the
\(H_{15}\)/second-bidoublet sector: declare its scalar potential, light/heavy
rotation and heavy Yukawa matrices; integrate out the heavy doublet in a
fixed scheme; count the surviving independent parameters; and only then run
the enlarged full-matrix boundary-value fit.  The Majorana/seesaw branch
should remain a separate later test because it cannot repair the observed
quark failure.

## 5. Reproducibility

Run:

```text
scripts/346_one_added_tensor_falsification_fit.py
```

The executable audit closes with

```text
Summary : 29 PASS, 0 FAIL
```

and reports the explicit verdict that the sixteen-parameter surface fails
the declared benchmark.
