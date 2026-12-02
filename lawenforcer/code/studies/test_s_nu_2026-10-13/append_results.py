"""Append the results of run 1 below the freeze record of the frozen protocol (prefix checked before and after)."""
import hashlib
import json
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
P = SR / 'RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = 'f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1'
data = P.read_bytes()
assert data.count(MARKER) == 1
assert hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
assert b'## Results' not in data
rec = json.loads((SR / 'results' / 'tsn_run_run1.json').read_text(encoding='ascii'))
line = rec['verdict_line']
assert line.startswith('Test S-nu: OVERLAP')
ck = rec['checkpoint_sha256']

text = """
## Results (run 1, 13 October 2026)

**Verdict (frozen rules):**

%s

### Run

- tsn_controls run 1 (real): ALL PASS, prefix check PASS. tsn_run run 1 (real): started 16:15:31, ended 20:28; stage R0
  1939 s, grid stage 12,641 s (80 jobs: 8 R0, 56 grid, 16 variant; none failed, every worker restored), decisive stage
  8 s, fixed-point search 323 s. Record SR/results/tsn_run_run1.json; log tsn_run_run1_output.txt; checkpoint
  tsn_run_run1_checkpoint.jsonl (sha256 %s).
- **R0 PASS:** the eight cone jobs at m_R through the rebinding reproduce Test BAU-L run 1 exactly (1301 exact points,
  every recorded number at relative deviation 0).

### The decisive set (cells and fixed points)

- 116 L1-consistent strict entries: 39 cell-consistent passes (k0 8, k1 8, k2 6, k3 7, k4 3, k5 1, k6 2, k7 4) and 77
  converged strict fixed points; sigma min 0.117, median 0.998, max 87.3; 13 rows single-scale capped (fixed points
  above the MS-bar corner, sigma <= 0.41), none excluded.
- At or above sigma_hi: 17 cell entries (k3: 7, sigma 2.14-2.62; k4: 3, 4.65-5.80; k5: 1, 14.3; k6: 2, 27.5 and 29.9;
  k7: 4, 61.2-87.3) and 25 strict fixed points (M* = 1.03e13-2.36e13 GeV, sigma 2.24-52.7). Every cell entry lies inside
  the band of fact (v) at its grid point; every strict fixed point at or above sigma_hi lies at M* <= 2.36e13 GeV
  (< M_A = 2.407e13) and every one below it at M* >= 2.45e13 GeV, as sec. 1.6 requires.
- Carriers of sigma >= sigma_hi: card L-II-U (the untuned sub-scan of Test BAU-L's co-decisive card L-II; X-parity P),
  in history H1 (15 of the 17 cell entries, 23 of the 25 fixed points) and H2 (2 and 2); and one cell entry of L-II+
  (X-parity P o Z2^L, H1, k3, sigma 2.148). Their spectra: the producing state at the tail boundary (3 T_g in H1,
  3 T_RH in H2, so moving with M_WR), M_3 = 2.4e13-6.9e13 GeV; y_t^PS 0.51-0.56; Delta up to 10 (L-II-U's untuned
  edge).
- Per grid point (cells): k0 FAIL, k1 FAIL, k2 MARGINAL, k3 OVERLAP, k4-k7 FULL.

### The fixed-point search

- 238 chart points searched (every strict pass had a start: 197 at the map point, 41 at the mirror point; no repeated
  chart points), 1024 evaluations (map 197, mirror 41, secant 304, bracket 104, map fallback 56, downward sweep 322; 195
  evaluations above the cap used as known points). Statuses: converged 165 (77 strict), left the range 68 (all at the
  bottom), not converged 5 (k0 2, k3 2, k7 1; none below the grid), lost 0, error 0.
- Grid short: no. The 5 strict passes below the grid are all resolved. Of the 68 bottom exits, 44 have the line root at
  or below 1e8 GeV and 24 above their lowest evaluated W_R mass (U-shaped g with r > 1 near its minimum and r of order
  1e2-1e3 at the bottom of the range: no root below); none is unresolved.

### Labels

- Decisive: OVERLAP. Cells alone: OVERLAP (n 39). Fixed points alone: OVERLAP (77, sigma max 52.7). X-parity P: OVERLAP
  (n 77). X-parity P o Z2^L: OVERLAP (n 39). Branch-admissible: OVERLAP (n 139). Variants (sigma at own L1, tree
  matching, one-loop running, t_K scalar towers): all OVERLAP. H2-FIXED (cells, k1-4): OVERLAP (n 9; sigma max 6.52 at
  k4). Flags: none. P_U: SUPERSELECTED.

### Reading (sec. 6)

- **OVERLAP.** Spectra of the minimal doublet content make the baryon asymmetry with their leptogenesis computed at
  their own link W_R mass (M_WR = 1.0e13-2.4e13 GeV) and have sigma >= sigma_hi, by up to a factor 26 at an exact fixed
  point and 43 in a cell. D5 is kinematically stabilisable in the W_B sector for these spectra: a metastable choice of
  sector, kinematics not dynamics. The input count does not fall (minus the D5 bit, the leptoquark sign and the hard
  constraint; plus the sector, K, its stabilisation, brane families and a bulk finite triple for X), and Test M's 4D
  Pati-Salam running is lost. Test S's MARGINAL becomes OVERLAP under the link; P_U SUPERSELECTED.
- The margin is far beyond Test S's precision items (one-loop corrections to the twisted masses 3-10 %%, the chain about
  10 %%), and the OVERLAP holds in all four variants and in H2-FIXED. The caveats of sec. 6 remain: brane-localised X
  terms (the radiative stability of the W_B setting), the moduli of K and the tunnelling out of the W_B sector (Test S
  R7), T0 imposed at the W_R mass rather than at mu_* (sec. 1.3: up to about -4 %% in m_D at k7), and Test BAU-L's scope
  (minimal doublet content, c_M = 0, real vt, the two histories, the tail rule).

### Observations (recorded; the verdict stands)

1. **X-parity P o Z2^L.** Its OVERLAP rests on one cell entry (k3, L-II+|H1, sigma 2.148, 5 %% above sigma_hi). Followed
   to its exact fixed point (M* = 2.442e13 GeV), that chart point is not a strict pass and has sigma 1.95; every strict
   fixed point under P o Z2^L has sigma <= 1.39 (M* >= 2.77e13 GeV). Within this parity it is the situation that
   FIXED-POINT-FRAGILE describes; the frozen flags are defined on the overall labels, so none fires. P_U SUPERSELECTED
   is robust under X-parity P; under P o Z2^L it rests on the cells' tolerance.
2. **The tail boundary.** The passes at or above sigma_hi have their producing state at z = 3, where Test BAU-L's search
   polishes (Test BAU-L caveat 1); their margin at that edge is inherited, not tested here.
3. **The W_R masses.** The OVERLAP is carried at M_WR = 1.0e13-2.4e13 GeV, a factor 2-4.4 below the record's
   m_R = 4.52e13 GeV; there H1's gauge decoupling T_g = M_WR/13 is 0.8e12-1.8e12 GeV.
4. **The refinement of sec. 3.2.** Draft v2's rule (every bottom exit with a line root above 1e8 GeV unresolved) would
   have counted the 24 exits of the Grid-short bullet above as unresolved; with a decisive OVERLAP the grid-short rule
   changes nothing either way.

### Deviations

- None from the frozen rules. Below the marker, before the run: the freeze record's time was corrected (16:40 -> 16:10).
  Outside the test: the orchestrator's keep-awake helper had no effect at its first launch (a PowerShell constant); it
  was relaunched at 16:16 and held until the run ended; the run was not interrupted (its stage times add up to its wall
  time).
""" % (line, ck)
text.encode('ascii')
P.write_bytes(data + text.encode('ascii'))
d2 = P.read_bytes()
assert hashlib.sha256(d2[:d2.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
print('appended %d bytes; prefix intact' % len(text))
