# Proposed edits to the vacuum-selection note (8 Nov 2026)

**Status, 25 Nov 2026: APPLIED, in updated form.** On the author's go-ahead ("Yes, edit the note", 25 Nov) the note
was revised by the audit session of `N/vacuum_selection_audit_2026-11-24/` (its `REPORT.md` §5). E1, E3, E4 and E5
went in as written below, with small additions. E2 and E6 went in updated to the refereed text of the big paper
(the remark on gauge loops from a shape-neutral start, and the non-thermal subsection): E2 now also names the parity
partners, the benchmark at 124.8–125.0 GeV with its 11–13 added items, the deeper doublet point and the inflation
caveat; E6 adds "thermal" and the sentence on the declared non-thermal history (Test GL-NT). The revised note was
read against its sources by a separate instance (`working/referee5_note.txt` there, MINOR REVISION, all findings
applied), and the PDF and the zip were rebuilt, as the last line of this file asks. The text from here on is the
proposal as it stood, kept for the record.

**Status before 25 Nov: PROPOSED, not applied.** The note `spectral_route_2026-09/notes/vacuum_selection_note_2026-11-07/`
(`vacuum_selection.tex`, with its PDF, zip and referee report) belongs to another session. This session does not edit
another session's files, so these edits wait for the author's go-ahead. The note was written on 7 Nov at 09:42 UTC,
before Tests GL-HE, GL-SQ, GL-T, GL-EB and GL-NR and the one-loop correction found in GL-EB's referee read. *14 Nov (record update): still not applied. `vacuum_selection.tex` (committed ffc152a, untouched since) is stale at l.27 (abstract, "no self-consistent stable light electroweak doublet"), l.131 ("no self-consistent light Higgs was found") and l.138 (the M_3 ≥ 8.9e13 GeV floor, withdrawn by GL-NR); E1, E2 and E6 below are the corrections (GL-HE, GL-EB: `NOTE.md` §6.6, §7.3; GL-NR: §7.6).*

Sources: `NOTE.md` §6–§7 of this folder (in particular §7.3), the reports and referee reads named there, and
`working/main_checks/check_dk1_other_session_output.txt` (GL-HE's point at 125.1 GeV with the correction).

## E1. Abstract, last sentence

OLD: "It does not fix the breaking scale without strong coupling near $\Lambda$, it gives no self-consistent stable
light electroweak doublet, and it is generic to this class of models."

NEW: "It does not fix the breaking scale without strong coupling near $\Lambda$, it gives a self-consistent light
electroweak doublet only with added couplings that fit the Higgs mass rather than predict it, and it is generic to this
class of models."

## E2. Section "What the result does not do", item 3 (The light Higgs), last sentence

OLD: "With the $(15,2,2)$, a stable light doublet occurs only in one Yukawa fit, and it is not the doublet that fit
assumes; no self-consistent light Higgs was found."

NEW: "With the $(15,2,2)$, self-consistent light doublets exist in the strong-coupling limit, but while the
Peccei--Quinn-breaking up--down mixing is kept at first order none has a long-lived electroweak vacuum. A 125\,GeV
Higgs can be accommodated with added couplings: separate norms and portals for the three multiplets plus
Peccei--Quinn-breaking couplings at $\Lambda$ (125.1\,GeV, with the portals tuned to about 2\,\%), or, keeping the
direction-blind start, Peccei--Quinn-breaking couplings near $\tan\beta=1$, which reach only the lower edge of the
experimental range. Both include the one-loop correction to the scalon's coupling to the doublet, which is of the order
of the tree couplings because the scalon's stiffness is one loop. In each case the Higgs mass is fitted, not
predicted."

## E3. Same section, item 4 (Other signs), last sentence

OLD: "The coloured $(15,2,2)$ components come out lighter than the light doublet, except in one Yukawa fit, which is not
a self-consistent light-Higgs solution."

NEW: "The coloured $(15,2,2)$ components come out lighter than the light doublet, except in one Yukawa fit, which is not
a self-consistent light-Higgs solution. Where the Higgs mass is accommodated with Peccei--Quinn breaking (item 3), the
ordering comes out right."

## E4. Summary, last sentence

OLD: "The breaking scale, the light Higgs and the doublet signs are not obtained."

NEW: "The breaking scale and the doublet signs are not obtained, and the light Higgs only with added couplings."

## E5. Data paragraph

OLD: "(\texttt{spectral\_route\_2026-09/notes/gauge\_loop\_so77\_2026-11-05/} and \texttt{gl\_mechanisms\_2026-11-06/})."

NEW: "(\texttt{spectral\_route\_2026-09/notes/gauge\_loop\_so77\_2026-11-05/} and
\texttt{gl\_mechanisms\_2026-11-06/}, whose \texttt{NOTE.md} §§6--7 summarise the light-Higgs and neutrino tests)."

## E6. Section "What the result does not do", item 5 (Neutrinos), last two sentences (added 8 Nov, evening)

Source: Test GL-NR (`glnr/GLNR_REPORT.txt`, `working/GLNR_PROTOCOL.txt` with corrections X1-X7, refereed in
`working/referee_glnr.txt`; both MUST-FIX items re-checked in `working/main_checks/check_glnr_mustfix_output.txt`;
`NOTE.md` §7.6). The note's floor of 8.9e13 GeV was a limit of the record's searches, not of its fits.

OLD: "At the best-fit oscillation angles this lies below every leptogenesis solution the
fits allow (all have $M_3\ge8.9\times10^{13}$\,GeV); with the CP phase and $\theta_{23}$ free, the largest couplings
reach some solutions."

NEW: "Rerun at these $M_{W_R}$, the leptogenesis fits reach this range, at the best-fit oscillation angles too, only if
the left-handed triplet is light, $M_\Delta\approx(0.2$--$0.3)\,M_{W_R}$, and the parity-odd couplings that induce its
vacuum value vanish near the Planck scale. With the triplet at the breaking scale, or with those couplings vanishing
at $\Lambda$, where the direction-blind start puts them, no solution lies in the range: the lightest needs $M_3$
6--22\,\% above it in the first case and 24--30\,\% in the second."

After applying: rebuild the PDF and the zip, and give the changed passages an independent read, as the note's own
referee report did for the first version.
