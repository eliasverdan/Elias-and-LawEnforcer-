"""Append the spectral-action audit's dated errata to frozen RESULTS files and dated 22 Sep records.

    python apply_results_errata.py [--check]

Each file gets one section at its end, "## Erratum (30 October 2026, spectral-action audit; ...)". Nothing above it
changes: the script checks that the old bytes are a prefix of the new, that every frozen-prefix marker string occurs
as often as before, and that the file's line endings are kept. Where a script hashes the file's prefix up to its
marker line (pt_engine.protocol_hash's rule), the erratum states that hash, and the script checks it after the
append. Sources: ../../NOTE.md sec. 3 and sec. 4.

Revised 31 Oct after the record referee (../referee_record.txt): R2 (the docstring that supports the read-out is
invert_pole's, l.87), R16 (the lines corrected; Reading A), R21 (headers, hash checks, wrapping), the DIP copies
(R1), and "nonzero" in the F-1 statements (the paper referee's R8).

RESULTS_2026-09-27_physical_hierarchy_hessian.md takes no append: Test S pins its full sha256
(scripts/tss_common.py l.155, K0), so its F-2 erratum is in ../../NOTE.md sec. 7.2 instead.
"""
import hashlib
import sys
from pathlib import Path

SR = Path(__file__).resolve().parents[4]
HEAD_RUN = '## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)'
HEAD_REC = '## Erratum (30 October 2026, spectral-action audit; not part of the original record)'
SRC = ('Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 ({f}), {v}.\n'
       'No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.')
RESULT_MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
MARKERS = [b'marker', b'Results follow below', b'MARKER']
HASHED = {  # files whose prefix up to RESULT_MARKER is hashed by their scripts: name -> expected sha256
    'RESULTS_2026-09-24_predictive_tests.md': '6d106cca5e7200e1b4d12f935cba4a6e525da9da4d2ee31b926265f08836413f',
    'RESULTS_2026-09-28_declared_input_predictions.md':
        '0dcfbbcf9d1f52ce94903341338ac9c3414f5bcfddb13b24fd2ea6fff7741c72',
}

ERRATA = {
'RESULTS_2026-09-24_predictive_tests.md': (HEAD_RUN, 'findings P-1 and Ua-1', 'each confirmed by a verifier', """
- **The top-mass read-out (P-1).** The A-T and C1-T values of the verdict table (l.354, l.357) and of the combined
  conclusion come from `scripts/pt_engine.py` l.613–619, which reads the couplings at the fixed scale
  μ = 172.57 GeV and then inverts the NNLO pole-mass fit of Buttazzo et al. That fit is defined at μ = M_t: the
  inversion the engine calls, `invert_pole` (l.87), takes "(lambda, y_t) at mu = M_t"; `results/pt_AC_report.txt`
  l.102–103 flags the read-out. Read at μ = M_t, with n* refitted to M_h = 125.20 GeV, the values are the runs'
  own non-verdict self-consistent lines (`results/pt_A_run_run2_output.txt` l.86–87;
  `results/pt_C_run_run2_output.txt` l.72):
  - A-T: n* = 1.97100 and M_t = 181.33 GeV, not 1.9785 and 181.74; the miss is 8.76 GeV against 1.14 GeV. FAIL,
    and A DEAD, stand.
  - C1-T: M_t = 176.70 GeV, not 176.85; the miss is 4.13 GeV against 1.34 GeV. FAIL, and C1 DEAD, stand.
  - A-N on the same reading: m_ν3^min = 0.0704 eV. PASS stands.
  - The combined conclusion's misses become 8.8 GeV (A) and 4.1 GeV (C.1).
  - The restatement and its submission copy printed 181.7 and 176.9 GeV (176.9 also a double rounding of
    176.848); both were corrected on 30 Oct. Reading A prints no Test A or C digit.
- **The heavy-neutrino scale in A's neutrino output (Ua-1).** A's V3 variant and its neutrino-mass output used
  M_N = 4 M_WR, which pairs the doublet W_R convention with the triplet Majorana normalisation. The spectral
  single-carrier value is M_N = √8 M_WR (the 28 Sep declared-input file's erratum of the same day).
  - Rerun that way, M_t is unchanged (181.740 GeV), and V3's shift goes from −0.220 to −0.187 GeV.
  - M_N = 1.05 × 10¹⁴ GeV (2.75 m_R), and m_ν3^min = 0.101 eV. A-N's PASS (≤ 0.20 eV) stands.
"""),
'RESULTS_2026-09-27_finite_higgs_hybrid.md': (HEAD_RUN, 'finding P-1', 'confirmed by a verifier', """
- **The top-mass read-out (P-1).** The best M_t of l.136–137 and of the outcome table (l.235) comes from
  `scripts/pt_engine.py`, which reads the couplings at the fixed scale 172.57 GeV; the NNLO pole-mass fit it
  inverts is defined at μ = M_t. Read at μ = M_t, the best point gives M_t ≈ 185.6 GeV, not 186.20: 185.51 GeV at
  the run's n*, and about 185.62 GeV with n* refitted to M_h.
  - The refit is a linear estimate from the run's own n-scan; the same estimate reproduces Test A's and C1's exact
    refits to 0.004 GeV (`notes/spectral_action_audit_2026-10-30/working/V1/V1_report.txt`, item 1).
  - The miss is about 13.0 GeV against 1.09 GeV, not 13.6. H-T FAIL and DEAD stand.
  - The restatement, its submission copy and the record split printed 186.2 GeV; all were corrected on 30 Oct.
    Reading A keeps 186.20 (appA_numerics.tex l.912–913, sec8_status.tex l.208); its erratum is §7.1 of the audit
    note.
"""),
'RESULTS_2026-09-24_adjoint_parity_tests.md': (HEAD_RUN, 'finding P-1', 'confirmed by a verifier', """
- **The top-mass read-out (P-1).** These runs used `scripts/pt_engine.py`, which reads the couplings at the fixed
  scale 172.57 GeV; the NNLO pole-mass fit it inverts is defined at μ = M_t. Read at μ = M_t, with n* refitted, each
  M_t moves down by about 0.4 GeV. The values below are linear estimates from the runs' own n-scans
  (`notes/spectral_action_audit_2026-10-30/working/V1/V1_report.txt`, item 1):
  - J central (l.719): ≈181.7 GeV, not 182.120. J.4's secondary A-T reading (l.726) misses by ≈9.1 GeV, not 9.55:
    FAIL stands. The J variants (l.720–722) move by the same amount.
  - LR (l.765): ≈181.8 GeV, not 182.190. LR0 (l.766): ≈181.45 GeV, not 181.861.
  - No verdict changes; none of these digits is printed in a paper.
"""),
'RESULTS_2026-09-22_independent_audit.md': (HEAD_REC, 'finding F-1', 'confirmed by a verifier', """
- **"Strictly decreasing" (F-1).** A3's "strictly decreasing when D_F != 0 and f > 0 near zero" (l.24–25) and the
  expected reading's "no nonzero stationary point for any seed or field content" (l.35–36) need two qualifiers:
  f ≥ 0, and some nonzero eigenvalue of t²D_F²/Λ² below the upper end of f's support. Since F′(s) = −∫_s^∞ f, a
  compactly supported cutoff (the sharp one included) leaves the density constant once every nonzero eigenvalue is
  past its support, with degenerate stationary points there; and for a sign-changing f, stationary points below
  the cutoff are possible.
  - Every use in the record is for f ≥ 0. The restatement (`prop:notree`), the lock paper and the record split state
    it correctly; Reading A's statement is corrected in the audit note's §7.1.
"""),
'AUDIT_2026-09-22_independent.md': (HEAD_REC, 'finding F-1', 'confirmed by a verifier', """
- **"Strictly decreasing" (F-1).** Item 3's "the exact density ... is strictly decreasing along every ray" (l.22)
  holds for f ≥ 0 while some nonzero eigenvalue of t²D_F²/Λ² lies below the upper end of f's support. A compactly
  supported cutoff leaves the density constant beyond that, and a sign-changing f allows stationary points below the
  cutoff. Every use in the record is for f ≥ 0; the corrected statement is the restatement's `prop:notree`.
"""),
'MANUSCRIPT_UPDATE_2026-09-22.md': (HEAD_REC, 'finding F-1', 'confirmed by a verifier', """
- **"Strictly decreasing" (F-1).** The proposition added on 22 Sep, "The exact homogeneous action has no stationary
  point" (l.27), holds for a positive cutoff, below the cutoff: its density is strictly decreasing while some nonzero
  eigenvalue of t²D_F²/Λ² lies below the upper end of f's support. Reading A keeps the unqualified wording (the audit
  note's §7.1 gives its erratum); the restatement's `prop:notree` and the lock paper's Prop. 3.3 carry the
  qualifiers.
"""),
'RESULTS_2026-09-26_lorentzian_lock_rerun.md': (HEAD_RUN, 'a DRIFT item', 'confirmed by a verifier', """
- **The class's condition.** The one-sided class f(x) = ∫₀^∞ φ(t)e^{−itx}dt of l.205–206 needs φ smooth,
  exponentially decaying and vanishing to second order at t = 0 (φ(0) = φ′(0) = 0), so that the real cutoffs g_θ
  satisfy the hypothesis of `thm:lock`. Outside that condition the constant-mass density diverges. The conclusions
  at l.138–139 and l.205–206 are statements about the class with the condition, as the lock paper's
  `rem:lorentzian-lock` states it; the restatement's `rem:lockscope` (iii) now states it too.
"""),
'RESULTS_2026-09-28_declared_input_predictions.md': (HEAD_RUN, 'finding Ua-1', 'confirmed by a verifier', """
- **The spectral heavy-neutrino relation (Ua-1).** l.582–586 and row A8 (l.685–687) state Σ_i (M_Ni/M_WR)² = 16 at
  Λ. The arithmetic is right in the conventions stated there, but they pair the doublet W_R convention
  (M_WR = g_R w/2) with the triplet Majorana normalisation; the spectral single-carrier value is 8.
  - The relation is OUTSIDE-BRIEF and unscored, so no score changes. Test S corrected it on 30 Sep, without a pointer
    back.
  - The copies in `notes/declared_predictions_2026-09-28/inventory.txt` and `design.txt`, and in
    `notes/outside_dynamics_2026-09-30/S2_topological_vacuum.txt`, carry dated notes. `protocol_v2.txt` and
    `protocol_v3.txt` are left unchanged: v3 is a byte copy of this file's frozen prefix, made from v2 by
    `orch_make_v3.py` (rule 9). This erratum covers their copies, v2 l.565 and l.667, v3 l.584 and l.686.
  - With √8 in place of 4, Test A's M_t is unchanged (that file's erratum of the same day).
"""),
'RESULTS_2026-09-27_sigma2_gauss_lead.md': (HEAD_RUN,
    'its DRIFT list of note lines', 'confirmed by a verifier', """
- **Scope of the Schur-convexity sentence (l.30–31).** "Every single-trace functional is a separable sum over the
  spectrum of D_F, and Schur-convexity follows" holds for a positive cutoff in flat space with constant fields
  (`prop:schur`); on curved or compact backgrounds it is proved for completely monotone cutoffs. A separable sum
  Σ g(λ) is Schur-convex only when g is convex, and a positive non-monotone cutoff on a circle at LΛ = 2–4 breaks
  it. The motivation for testing a Gauss block, a non-separable term, is unaffected.
"""),
'RESULTS_2026-09-22_cone_sigma_model.md': (HEAD_RUN, 'finding F-3, a convention', 'confirmed by a verifier', """
- **Family counting (F-3).** The boundary values y² = g₀²/2 and y_M² = 8g₀² (l.13) are three-family values with one
  dominant family; one-family traces give exactly a third. Stage D uses them the same way, so nothing here changes.
"""),
'RESULTS_2026-09-26_reading_A_lorentzian_repair.md': (HEAD_RUN, 'K-1 and K-2, conventions',
    'each confirmed by a verifier', """
- **Two items of "What is gained" (K-1, K-2).**
  - l.440: the Majorana–Weyl restriction is not needed to avoid the doubling. The Pfaffian of the same J-bilinear
    already removes it (Connes 2006; Chamseddine–Connes–Marcolli, eq. (1.4)). The restriction is the prescription
    adopted here, not the only cure; the finite-geometry paper now says so (§4 and §6).
  - l.444: the repaired operator squares to minus the Euclidean one, D_F² = −D_E². R-A4 compares only Tr D⁴, which
    equals Tr D_E⁴, so "the Euclidean sign of the a₄ cross term" is a statement about Tr D_F⁴, not about Tr f(D_F²),
    which nothing here evaluates. Every later spectral-action computation uses D_E.
"""),
}


def prefix_sha(data):
    i = data.index(RESULT_MARKER)
    return hashlib.sha256(data[:i + len(RESULT_MARKER)]).hexdigest()


def main():
    check = '--check' in sys.argv
    for name, (head, findings, verified, body) in ERRATA.items():
        p = SR / name
        old = p.read_bytes()
        crlf = b'\r\n' in old
        nl = '\r\n' if crlf else '\n'
        assert b'## Erratum (30 October 2026, spectral-action audit' not in old, f'{name}: already has this erratum'
        text = '\n' + head + '\n\n' + SRC.format(f=findings, v=verified) + '\n' + body
        if name in HASHED:
            h = prefix_sha(old)
            assert h == HASHED[name], (name, h)
            text += f'- **Hash check.** The frozen prefix\'s sha256 is unchanged by this append:\n  {h}.\n'
        lines = text.split('\n')
        assert max(len(l) for l in lines) <= 120, (name, max(lines, key=len))
        text = text.replace('\n', nl)
        sep = b'' if old.endswith(nl.encode()) else nl.encode()
        new = old + sep + text.encode('utf-8')
        assert new.startswith(old)
        for m in MARKERS:
            assert old.count(m) == new.count(m), (name, m)
        if name in HASHED:
            assert prefix_sha(new) == HASHED[name], name
        print(f'{name:58s} {"CRLF" if crlf else "LF  "} +{len(new) - len(old)} bytes '
              f'old sha {hashlib.sha256(old).hexdigest()[:12]}')
        if not check:
            p.write_bytes(new)
    print('checked' if check else 'appended', len(ERRATA), 'errata')


if __name__ == '__main__':
    main()
