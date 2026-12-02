# Test L3F: the gauge-kinetic lock at three families (14 November 2026)

*On 14 Nov the author asked: "referee and record the closures. then test the three family lock."*

- *Files (this folder):*
  - *`BRIEF.txt`, frozen 18:14 UTC before any agent ran; `FREEZE_WITNESS.txt` (sha256 of the frozen prefix
    cefe84f5b50ce55ee169b8d3d4ebe7d0b0c46b2511f35075228fe7deb1a8fa32);*
  - *`working/REPORT_A.txt` (Agent A; scripts and outputs in `working/A/`);*
  - *`working/REFEREE.txt` (the referee, with its own code in `working/REF/`);*
  - *`DISPOSITIONS.txt`, which takes precedence.*
- *Refereed: MUST 2, both record lines for BIG; SHOULD 3. All accepted. The record lines are proposed and not applied
  (§3).*
- *Tags: [R] record; [C] computed here; [A] argument here; [I] inference.*

## 0. Short answer

- **Verdict: LOCK3-HOLDS** (agent and referee agree).
- **What the test found.** At three families no ghost-free admissible cutoff makes the Majorana vacuum D5 the minimum
  of the spectral action. The lock theorem excludes D5 at three families exactly as it does at one family. Input (i)
  stays declared.
- **The proof** [A, refereed as correct and complete]. BIG's Abel argument extends from a rank-one top to any
  configuration that the top tail-dominates. With three families:
  - Every configuration with D5's heavy-neutrino masses M_Ni, each spread within its family, is tail-dominated by D5.
    So preferring D5 over any such configuration needs a gauge ghost below 2 max M_Ni.
  - For D5 to be a minimum, even a local one, needs a ghost below 2 min M_Ni, unless the cutoff vanishes on [0, M_1].
    In that case it is a tie.
  - Scope: zero bidoublet field, flat Euclidean space, constant fields, quadratic order in the gauge background, one
    Dirac-type sector, admissible cutoffs.
- **What "the weak sense does not carry over" meant.** BIG's remark says the weak sense of "prefers" does not carry over
  to three families. It fails only against configurations that change the heavy-neutrino masses: merges, more
  hierarchical or more democratic family distributions.
  - Those comparisons are about the family matrix F, which (i) already declares.
  - Against every configuration with the same heavy masses, the weak sense does carry over.
  - Agent A's two counterpoints (R3, R108) are both of this F-changing kind. In particular, V(R3) equals V(zz^T ⊗ F′)
    for a more democratic F′. R108's minimum has a ghost on its own window.
- **Numbers** [C, agent; confirmed by the referee's own code]:
  - A3a: 656 of 2,856 cases have D5 below the family-factorised spread, none of them ghost-free (referee: 95 of 444,
    none ghost-free).
  - A3c: the ghost-free minimum is never rank one in any family and never D5 (agent 0 of 1,623; referee 0 of 183).
  - A3b: 18,869 weak-form failures over 2,043 ghost-free cases, none with D5's heavy masses.
  - A certified linear-programming search over 118 cutoff atoms stayed positive in 12 of 12 cases; its 4 controls found
    preferences.
- **With the bidoublet on, at the physical hierarchy:** the correction is cε² with |c| ≤ 15.2. At ε = 10⁻¹² that is
  about 2 × 10⁻²⁵ relative, negligible. The sign of c depends on the configuration.
- **For the ledger.** No change in count. An item BIG lists as open ("with three families, in the weak sense of
  preference") is closed: it is irrelevant to (i). The audit's item 17, which was "closed for (i) by inference", is now
  closed by proof and computation.

## 1. Design

- **The frozen rule** (BRIEF §5):
  - LOCK3-HOLDS: the corollary is proved, and confirmed numerically by A3a and A3c, and the weak-form failures all change
    the per-family distribution.
  - LOCK3-FAILS: a ghost-free cutoff prefers D5, or a state rank-one within every family, over all states with the same
    per-family norms.
  - LOCK3-UNCLEAR: anything else.
  - Priors: HOLDS 93 %, FAILS 3 %, UNCLEAR 4 %.
- **What was varied:**
  - Majorana family matrices: seesaw diag(0.01, 0.1, 1), random complex symmetric (seed 777), quasi-degenerate
    diag(0.8, 0.9, 1), and non-diagonal F, checked for family-rotation invariance.
  - Cutoffs: completely monotone ones; sums of exponentials of either sign; damped oscillations; a C² cutoff of compact
    support; sign-changing cutoffs that are ghost-free on the relevant window, such as e^{−u} cos 2u and a difference of
    two bump functions.
  - Norms from 10⁻⁴ to 1.

## 2. Referee

See `working/REFEREE.txt` and `DISPOSITIONS.txt`.
- **Independent checks:**
  - the kernel identity to 2.7 × 10⁻¹⁵;
  - the audit's S4 control reproduced exactly;
  - the step-2 inequality verified on 24-vectors;
  - threshold scans with no preference flipping before a ghost;
  - a multistart search agreeing on A3c.
- **Corrections:** R108's ghost onset is 2.19 Λ, not 2.39 Λ. The sign of c in A4 depends on the configuration.

## 3. Record lines (proposed by the referee; applied 14 Nov at the author's instruction, "apply them")

**Applied** (by hand; builds clean, page counts unchanged; not re-refereed):
- BIG: Rem. `rem:lockscope` (item 1 below, in BIG's notation with m_R,i) and §`sup:sub:open` (item 2). Logged in
  `big_paper/README.md`; 115 pp.
- S3 (`standalone_papers/S3_lock/S3.tex`): the three-family item of the scope remark, rewritten to the same content,
  keeping its item-A4 pointer. Logged in its README; 18 pp.
- The requirements audit, `working/REPORT_C.txt` item 17: dated note (item 4).
- **Not edited:** the crux (`crux_paper/crux.tex`). It is frozen at d1bffc9 as the base of BIG and retired as a separate
  paper (PAPER_PLAN, 13 Nov), and the 14 Nov audit fixes left it unedited too. It still carries the old sentences.

The proposals as written:

1. **BIG, Rem. `rem:lockscope`.** Replace "with three families the identity holds family by family, but the weak sense
   of ``prefers'' does not carry over" with:

   > with three families the identity holds family by family, and the weak sense of "prefers" carries over against
   > every configuration with the same heavy-neutrino masses M_{N_i}, each spread within its family: a ghost below
   > 2 max M_{N_i}; a minimum, even a local one, needs a ghost below 2 min M_{N_i} unless f = 0 there. It fails only
   > against configurations that change the heavy masses, which the declared F fixes.

2. **BIG, §`sup:sub:open`.** Delete ", and, with three families, in the weak sense of preference
   (Remark~\ref{rem:lockscope})" from the list of locks beyond their settings.
3. **The same two edits in `crux.tex` and `S3.tex`**, wherever they carry the sentence.
4. **The requirements audit, `working/REPORT_C.txt` item 17:** a dated note saying it is closed by Test L3F, with
   proof and computation, not only by inference.
