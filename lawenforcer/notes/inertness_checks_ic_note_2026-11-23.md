# Check IC: frozen inertness checks (23 Nov 2026)

**Status:** computed, refereed once (MINOR); DISPOSITIONS_IC.txt takes precedence. Protocol frozen (sha256
fadbeabb...cb73; FREEZE_WITNESS_IC.txt).

**Result.** All 11 variants of the GL-JN4 K1 benchmark pass F, N1, N2_hess, N3, N4, parity_ok and ORDER:
the opposite partner sign, eight rule settings, b85 = 0 and b93 = 0. M_h with dK1 lies between 124.04 and 124.92 GeV.
D5 stays the lowest end, about 4.6e-3 below the next one.

**Labels.** D2, D3 (over the tested band), b85 and b93 are all INERT. Q1-Q6 are TRUE; Q7 is uninformative (it could
not fail).

**Consequence for Audit AA.** T_hard goes from 9 to 7. b85 and b93 are set to zero: they are negligible by size.

**Scope.** These are the tested values only, at K1's f_in, with a, y, s re-fitted at each variant.

Files: PROTOCOL_IC, FREEZE_WITNESS_IC, working/ic_run.py, ic_score.py, run logs, out/IC_*.json, SCORE_IC.json,
working/referee_ic/REFEREE_IC.txt, DISPOSITIONS_IC.


## Rider, 25 Nov 2026 (audit AA-R; appended, the lines above are unchanged)

`../added_items_reaudit_aar_2026-11-24/` (refereed once; `DISPOSITIONS_`../added_items_reaudit_aar_2026-11-24/`.txt` there takes precedence over the lines below it corrects):
- **The count 7 stands. Two of its grounds change.**
  - D3 (the rule's setting) is not class R. Its eight settings are eight values of the mixing E_ud(m_R) (−3.39 % to
    +0.46 %), and M_h follows the mixing to 10⁻⁵ GeV [referee, from this check's files]. It is the PQ lever's value, no
    item of its own. "D3 INERT" stays as the label of the seven flags only.
  - D2 (the partner sign) is class R with the rule re-applied, which holds the mixing target. O1's b84/b86 is 50.4 %
    below K1's. With K1's direction held the opposite sign has no benchmark [referee].
- **The seven flags alone no longer make an item inert.** Class R also needs K1's standing at every variant, with a
  0.5 GeV size test where a row decides by less than 0.3 GeV. Of this check's variants O1 and T1b have the standing;
  T2c does not (122.08 GeV at 0.5 m_R).
- b85 and b93 stay negligible by size.
