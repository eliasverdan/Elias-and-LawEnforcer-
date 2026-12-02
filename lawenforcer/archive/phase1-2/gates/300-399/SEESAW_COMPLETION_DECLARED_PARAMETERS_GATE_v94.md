> # PARTLY STALE — §5 item 3 RETRACTED 2026-07-27 by gate 355
> **Withdrawn:** the inference that the obstruction is the two-spurion
> Pati–Salam span, which rested on an under-converged RMS 9.67 control.
> **Stands:** the declaration discipline, the §2 degeneracy no-go, the seesaw
> verification, the rank audit, and the RMS 16.40 failure of the graded
> predictive variant. **Successor:** `MATCHED_EFFORT_CONTROL_GATE_v94.md`.
> Detail in the retraction notice below.

# Seesaw completion with parameters declared up front (v94)

> **RETRACTION NOTICE (2026-07-27, Gate 355).** Section 5 item 3 of this gate
> argued that the obstruction is the two-spurion Pati-Salam span, on the ground
> that the rank-saturated control "still cannot get below RMS 9.67". That number
> was under-converged: the control received 10 optimiser starts. At 40 starts it
> reaches **RMS 4.5956**, and the inference does not survive. See
> `MATCHED_EFFORT_CONTROL_GATE_v94.md`.
>
> **What still stands:** the declaration discipline, the degeneracy no-go of
> section 2, the seesaw verification, the rank audit, and the headline result
> that the graded (predictive) variant fails at RMS 16.40.
> **What is retracted:** any claim that the failure has been localised to the
> two-spurion span rather than to parameter count.

**Gate 353 — 2026-07-27**
**Certificate:** `scripts/353_seesaw_completion_declared_parameters.py`
**Benchmark:** byte-identical to Gate 343 — same targets, same tolerances
(0.03 dex / 0.03 log-sine / 0.10 rad), same 20 residuals, same RGE machinery,
same scales. Nothing was retuned; comparability is the point.

---

## 0. Why this gate exists

Gate 347 closed the predictive two-spurion Pati–Salam branch negatively *under a
tiny Dirac neutrino Yukawa*: the exact sum rules then force \(Y_d\) and \(Y_e\)
almost parallel to \(Y_u\) (RMS 321.93, CKM sines \(\sim10^{-12}\)). Its own
recommendation, and the stocktake's, was to keep \(Y_\nu\) at the up-sector
scale and take the light neutrino masses from a **declared** Majorana sector —
with the explicit warning that *"a free arbitrary complex symmetric matrix would
merely move the 72-parameter problem into the Majorana sector."*

This gate executes that under that discipline. Everything in §1 is fixed before
a single residual is evaluated and is printed at run time.

---

## 1. The declaration

**(D1) Yukawa sector** — Gate 347's predictive branch, unchanged:

\[
Y_u=H_0+F,\quad Y_\nu=H_0-3F,\quad
Y_d=r_hH_0+r_fF,\quad Y_e=r_hH_0-3r_fF,
\]

\(H_0=H_0^\dagger\), \(F=F^\dagger\); the \(-3\) is the exact \(T_{15}\)
colour-singlet Clebsch. All four Yukawas therefore lie in the **two-dimensional
complex span** \(\langle H_0,F\rangle\).

**(D2) \(Y_\nu\) is not suppressed.** It sits at the up-sector scale by
construction. This is the *only* change from the branch that failed, and it
costs zero new parameters.

**(D3) Majorana source** — the boundary condensate \(\sigma\) of `thm:weld`
(SC335), whose \(\nu_R\) bilinear carries the \(\mathbb Z_3\) selection rule.
Its deck charge is \(s_M=0\), **forced by reality**
(`thm:two-form-forcing`, 2026-07-26: \(J\) sends a charge-\(s\) form to
charge \(-s\), so \(2s_M\equiv0\), and 2 is invertible mod 3). With generation
charges \((0,1,2)\) the rule \(q_i+q_j\equiv s_M\) admits exactly the \((0,0)\)
slot and the \((1,2)/(2,1)\) pair:

\[
M_R=M_0\begin{pmatrix}1&0&0\\0&0&b\\0&b&0\end{pmatrix}.
\]

That is the committed \(2{+}1\) texture, **not** a free complex symmetric
matrix: 12 raw real entries reduced to 3.

**(D4) Scale** — `thm:weld` gives \(M_R\in[0.43,3.95]\,M_{\rm KK}\), and the
committed \(M_{\rm KK}^{(R_3)}=5.61\times10^9\) GeV coincides with the matching
scale \(M_3\) of Gates 343/346/347. \(M_0\) is **bounded**, not free.

**(D5) Dirac spurion grading.** \(\Phi\in(1,2,2)\) and \(H\in(15,2,2)\) are
different fields and carry independent deck charges, so \(H_0\) is graded at
\(s_1\) and \(F\) at \(s_2\). A graded Hermitian \(3\times3\) has **3** real
parameters, not 9.

\(s_1\neq s_2\) is *forced, not chosen* — see §2.

**(D6) Raw counts, fixed before fitting.**

| variant | inputs | against 20 observables |
|---|---:|---|
| **A** (graded, the claim) | \(3+3+4+3=13\) | over-determined |
| **B** (ungraded, control) | \(9+9+4+3=25\) | under-determined |

Variant B is **not a claim**. It exists only to localise blame: if A fails and
B succeeds, the grading is at fault; if both fail, the sum rules are.

---

## 2. A structural no-go that fixes the grading

Every \(\mathbb Z_3\)-graded Hermitian \(3\times3\) has support = **one diagonal
slot plus one off-diagonal pair**, hence eigenvalues \(\{|x|,|x|,|y|\}\): a
**doubly degenerate spectrum**. Measured degeneracy gaps: \(0\) exactly, in all
three charges.

So a *common* grading for both spurions would give two equal masses in every
charged sector. \(s_1\neq s_2\) follows from the observed hierarchy alone.

This was confirmed the hard way: an earlier run of this gate with a single
common grading returns

\[
{\rm RMS}=330.06,\qquad
\Delta^{\max}_{\rm mass}=3.42\ {\rm dex},\qquad
{\rm CKM\ sines}=(1,\,1,\,10^{-15}),
\]

which is exactly what a degenerate spectrum forces. The three inequivalent
pairs \(\{0,1\},\{0,2\},\{1,2\}\) are all scanned; at least one member differs
from \(s_M=0\), which is what `thm:two-form-forcing` requires of the Dirac form.

Union supports (the common support of all four Yukawas):

\[
(0,1):\begin{pmatrix}1&1&0\\1&0&1\\0&1&1\end{pmatrix}\quad
(0,2):\begin{pmatrix}1&0&1\\0&1&1\\1&1&0\end{pmatrix}\quad
(1,2):\begin{pmatrix}0&1&1\\1&1&0\\1&0&1\end{pmatrix}
\]

Each admits spectrum ratios up to \(10^4\)–\(10^5\) in random sampling, so no
*individual* sector is obstructed by the texture. The constraint is that all
four matrices share one two-dimensional span.

---

## 3. Verification of the machinery

- **Seesaw matching** (J4): \(m_\nu=-(v/\sqrt2)\,Y_\nu M_R^{-1}Y_\nu^T\) in
  Yukawa units; reproduces the one-generation limit to \(1.2\times10^{-16}\)
  relative and decouples exactly as \(M_R\to10^6M_R\).
- **The Gate-347 obstruction is real and is removed** (J3): with \(Y_\nu\)
  suppressed the mean sine of the angle between \(Y_u\) and \(Y_{d,e}\) is
  \(4.2\times10^{-9}\) — near-exact proportionality, precisely the Gate-347
  failure. With \(Y_\nu\) unsuppressed it is \(0.63\). The seesaw does what it
  was supposed to do.
- **Effective parameter rank, measured not assumed** (J2): numerical rank of
  the \(20\times N\) Jacobian.

| variant | raw inputs | effective rank | slack against 20 observables |
|---|---:|---:|---:|
| A (graded) | 13 | **12** | over-determined by 8 |
| B (ungraded) | 25 | **20** | saturated — can fit anything |

Variant A is therefore a genuine prediction. Variant B's rank saturating at 20
confirms, quantitatively, that it cannot be one — which is exactly the trap the
stocktake warned about, now measured rather than asserted.

---

## 4. Results

Certificate: **8/8**.

| gate | inputs | eff. rank | standardized RMS |
|---|---:|---:|---:|
| 343 (common spurion, Dirac) | 14 | — | 13.3007 |
| 346 (+ one oriented tensor) | 16 | — | 10.7196 |
| 347 (H15, tiny Dirac) | 14 | — | **321.93** |
| **353 A** (graded seesaw, the claim) | **13** | **12** | **16.3968** |
| 353 B (ungraded control) | 25 | 20 | 9.6710 |

**Variant A**, best grading pair \((s_1,s_2)=(1,2)\):

\[
\chi^2=5377.13,\qquad \mathrm{RMS}=16.3968,\qquad
\Delta^{\max}_{\mathrm{mass}}=0.9440\ \mathrm{dex}.
\]

| | \(s_{12}\) | \(s_{23}\) | \(s_{13}\) |
|---|---:|---:|---:|
| CKM fit | 0.17768 | 0.02826 | 0.007821 |
| CKM target | 0.22500 | 0.04182 | 0.003732 |
| PMNS fit | 0.39021 | 0.35248 | 0.11945 |
| PMNS target | 0.55136 | 0.75697 | 0.14896 |

**Variant B** (control): \(\chi^2=1870.55\), RMS \(=9.6710\),
\(\Delta^{\max}_{\mathrm{mass}}=0.7956\) dex, CKM \((0.1771,0.03136,0.004501)\),
PMNS \((0.5470,0.7951,0.1586)\).

---

## 5. Verdict

**The seesaw works as diagnosed, and the branch still fails.**

1. **Gate 347's prescription is vindicated as a diagnosis.** Unsuppressing
   \(Y_\nu\) removes the proportionality catastrophe exactly as predicted:
   RMS \(321.93\to16.40\), and the CKM angles go from \(\sim10^{-12}\) to the
   right order of magnitude (\(s_{12}=0.178\) against \(0.225\)). The physics of
   the fix is correct.

2. **The benchmark is still failed decisively.** RMS 16.40 against a pass at
   RMS \(<1\); the largest mass miss is 0.944 dex against a declared 0.03 dex
   band — a factor of nine in a mass. And it does **not** improve on the
   simpler Gates 343/346 (13.30, 10.72) on the identical benchmark. The
   physically motivated route is not the numerically better one.

3. **The A/B gap localises the blame, and it is not the \(\mathbb Z_3\)
   grading.** Relaxing the grading buys \(16.40\to9.67\) — real but not
   decisive. The important number is that variant B is **rank-saturated**: 20
   effective parameters against 20 observables, locally surjective, and it
   still cannot get below RMS 9.67 or below 0.80 dex in mass. A structure whose
   Jacobian has full rank should be able to reach any nearby target; this one
   does not. The obstruction is therefore in the **two-spurion Pati–Salam
   structure itself** — all four Yukawas confined to the two-dimensional span
   \(\langle H_0,F\rangle\) — and not in the flavour grading laid on top of it.

4. **The residual failure is in the mass spectrum, not the mixing.** Variant B
   reproduces PMNS almost exactly, \((0.547,0.795,0.159)\) against
   \((0.551,0.757,0.149)\), and gets \(s_{12}^{\mathrm{CKM}}\) to 21%, while
   missing masses by 0.8 dex. Confinement to a two-dimensional span correlates
   the four singular-value patterns too rigidly to carry the observed
   hierarchies.

**Status of the route.** The predictive \(H_{15}\) branch with a declared
seesaw is **closed negative** at benchmark level. This is strong numerical
evidence from a bounded multistart search (10 starts per variant, staged RGE,
capped evaluations), not a dataset-independent no-go theorem — the same
standing as Gates 343 and 346, and stated in the same words deliberately.

**Consequence for the programme.** Every declared, parameter-counted flavour
route now available has been run and has failed: common spurion (343), plus one
oriented tensor (346), renormalizable \(H_{15}\) with tiny Dirac neutrinos
(347), and \(H_{15}\) with the declared seesaw (353). The honest reading is
that the metric bundle does not currently determine the flavour sector, and the
flavour matrices should be declared as input with the forward-flavour claims
withdrawn. What survives is structural rather than numerical: the
\(\mathbb Z_3\) selection rules, the \(2{+}1\) Majorana texture, the
reality-forced \(s_M=0\), and the degeneracy no-go of §2.

**What would reopen it.** A third spurion — that is, abandoning the
two-dimensional span, which is exactly what the 72-parameter general branch
does at the cost of all predictivity. Any intermediate structure would need a
*derived* reason for the third direction, and that is the same missing
boundary-to-bulk functor that blocks Gate 6-P. Flavour and predictive matching
fail for one shared reason, which is worth stating plainly: the programme's
single outstanding structural gap now accounts for both of its largest
phenomenological failures.
