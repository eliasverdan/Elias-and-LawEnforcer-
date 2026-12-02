# S2b: The canonical contour with the cone angle free — finite truncations of the black hole in a cavity

*Draft split from S2 (`../S2_lms_contour/`) on 13 November 2026, on the author's decision. NOT refereed as a
standalone note. Its content was read once as Section 7 of the S2 draft (`../S2_lms_contour/REFEREE_S2_2026-11-13.txt`,
items M2, M5, M6, S1, S2, S7, S8, S12), and all those items were applied before the split. Nothing committed.* *14 Nov (record update): committed since, in b117ba9 and 3694105 (13 Nov).*

## Files

| file | contents |
|---|---|
| `S2b.tex`, `S2b.pdf` | the note (9 pp, pdflatex ×3: no errors, no undefined references or citations, no overfull boxes) |
| `ancillary/cone_repair.py`, `cone_iso.py`, `cone_alpha.py` | moved from S2's ancillary folder (only this material uses them) |
| `ancillary/engine/` | copy of the nodal engine (also used by S2) |
| `ancillary/record_logs/`, `ancillary/rerun_logs/` | the record's logs and the reruns made for S2 |

The symbolic check of the sign of the log dressing is `s2_thermo.py` T4 in `../S2_lms_contour/ancillary/`.

## Structure

1. Introduction (prior art: Whiting–York 1988, Bañados–Teitelboim–Zanelli 1994, Carlip–Teitelboim 1995, Marolf 2022,
   Kolanowski–Marolf 2026; status). 2. Setting (recap; the S2 theorem is cited, not reproved; the Gaussian identity).
3. The section itself, as corrected: cone-inclusive action (exact), Proposition `prop:Vtrunc` (exactly constrained
   truncation; admissibility step now proved), the V_iso family (numerical), Proposition `prop:degenerate` (α = −1;
   log-dressing sign corrected to +θ ln x/(4(1+λ))). 4. Discussion and open questions. Appendices: scripts, review record.

## What rests on unrefereed rewrites

Per `REC/referee/DISPOSITIONS_CONE_2026-11-12.txt` and `DISPOSITIONS_ALPHA_2026-11-12.txt` (which take precedence over
the CONE.md / ALPHA.md headers):

- **CONE.md §3** (rewritten after its review, not re-refereed): the V_iso rebuild with `cone_iso.py` and the text of
  §3.3 (both-contour numerics). The family itself and most numbers are the record referee's.
- **ALPHA.md** (rewritten, not re-refereed): the wording of Proposition `prop:degenerate` and the bullets after it.
  The local algebra was re-derived by the S2 referee, who found the sign error in the log dressing (corrected here and,
  with a dated note, in ALPHA.md).
- Open: the LMS plane when the truncated spectrum has complex pairs (only the count criterion is used).

Exact and refereed in the record: the cone-inclusive action and its second-order form; Proposition `prop:Vtrunc`
(i)–(iii) (the admissibility proof was written out in the S2 round and has not itself been refereed).

## Before submission

A standalone referee read; a decision on whether the numerics of §3.3–3.4 stay or are cut to one paragraph (S2 referee
S12); the continuum question.
