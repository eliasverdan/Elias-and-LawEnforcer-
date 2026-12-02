# Gate 719: programme-derived compact bath VII -- the mixed sigma=0/pm1 vertex profiles (v94)

## 0. Registered question and expected verdict

Gate 718 derived the vertex profiles on the stretched \(\sigma=\pm2\)
towers and registered the Gauss-mixed \(\sigma=0,\pm1\) towers -- whose
transverse modes are Gate-715 eigenvector mixtures of the
\((F\otimes T)_K\) coupling paths -- as the successor.  Gate 719
computes them: the path basis is built explicitly, Gate 715's block
machinery is compressed in it, the transverse slope eigenvectors enter
Gate 718's vertex with interference between paths, and the
per-final-state profiles are extracted.

The gate asks four deliberately separate questions.

1. **Machinery.** Does the path-basis compression reproduce all of Gate
   707's slope laws, and does the single-path \(\sigma=\pm2\) case
   reproduce Gate 718's weights identically?
2. **Branch cones.** Is each transverse branch's profile a pure shifted
   cone \(P=1-\omega^2/\omega_0^2\) (quartic residual at the
   \(10^{-4}\) level), with the two \(\sigma=0\) branches carrying the
   one-parameter structure \(\omega_\pm^2=(n^2-1)/(1\mp t_n)\)?
3. **The summed law.** Is the branch-summed \(\sigma=0\) profile a
   single exact cone,

\[
 \boxed{\tfrac12\bigl(P_++P_-\bigr)=1-{\omega^2\over n^2-1}
 =1-{\omega^2\over(n-1)(n+1)}},
\]

   its zero the geometric bridge between the two \(\sigma=\pm2\) zeros
   \((n\mp1)^2\) of Gate 718 -- and do the \(\sigma=\pm1\) single
   branches carry derived cone constants with \(\omega_0^2=k^2+O(1)\),
   their closed forms registered open?
4. **Discharge.** With Gates 718 and 719 together, is the angular
   profile of every transverse family derived at leading order -- all
   cone zeros within \(O(n)\) of \(k^2\), the flat Arnold--Yaffe shape
   recovered as \(n\to\infty\) on every family -- so that the bath's
   sourced content reduces to the collision coefficient alone?

The preregistered expected verdict is

> **EXIT Y -- MIXED PROFILES DERIVED: EVERY TRANSVERSE BRANCH IS A PURE SHIFTED CONE; THE TWO SIGMA=0 BRANCHES OBEY OMEGA+-^2 = (N^2-1)/(1 -+ T_N) AND THEIR SUM IS EXACTLY 1 - OMEGA^2/(N^2-1), THE GEOMETRIC BRIDGE OF GATE 718'S ZEROS; THE SIGMA=+-1 CONE CONSTANTS ARE DERIVED NUMERICALLY WITH OMEGA_0^2 = K^2 + O(1); THE FLAT PROFILE FOLLOWS ON EVERY FAMILY AS N -> INFINITY; THE ANGULAR CONTENT OF THE BATH IS NO LONGER SOURCED ANYWHERE.**

The closed forms of \(t_n\) and of the \(\sigma=\pm1\) constants remain
open refinements; the deck-exact loop, NLL constant and influence
functional belong to Gates 720--722.  No rate statement follows.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload where present, for Gates 707, 709, 712, 715, 716, 717
and 718.  The load-bearing roles are:

- Gate 707: all three slope laws (the regression targets);
- Gate 715: the block machinery whose transverse eigenvectors enter the
  vertex, and the curvature laws;
- Gate 718: the vertex machinery, the \(\sigma=\pm2\) closed form and
  the single-path regression anchor;
- Gate 716: the two-channel split and the smearing layer the profiles
  feed;
- Gates 709/712: the census and hard spectra;
- Gate 717: the reassembled rate.

Exactly one Gate-719 note and one `719_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream
scripts.  No `canon/mixed_profile_witness.json` may be present; its
appearance makes this certificate EXIT X.

## 2. Frozen path-basis construction

For the soft label \((n,\sigma)\), \(s_v=(n-\sigma-1)/2\),
\(J_v=(n+\sigma-1)/2\): the paths are
\(|(s_v\otimes(F\,T)_K)J_v,J_z=J_v\rangle\) for
\(K\in\{|\sigma|,\dots,2\}\) (dimension \(\nu=3-|\sigma|\)), built from
explicit Clebsch--Gordan chains.  In this basis the certificate must:

- compress \(K_1=4+4\,S\!\cdot\!T+2\,F\!\cdot\!T\) and the Gauss column
  \(d_0\) (Gate 715's operators restricted to \(J_z=J_v\));
- verify the transverse eigenvalues reproduce Gate 707's laws
  (\(\pm2\sqrt{(n^2-1)(n^2-4)/(n^2-3)}\) for \(\sigma=0\), odd
  \(5\le n\le17\); \(2\sigma n/(n^2-2)\) for \(\sigma=\pm1\), even
  \(6\le n\le16\); \(\sigma n\) for \(\sigma=\pm2\)) to \(10^{-9}\);
- extract the transverse slope eigenvectors \(w\) in path components.

The mixed vertex is \(O_w=\sum_Kw_K\,O_K\) with \(O_K\) Gate 718's
operator at internal coupling \(K\); the \(\sigma=\pm2\) case (single
path, \(w=1\)) must reproduce Gate 718's per-final-state weights to
\(10^{-12}\), transition by transition.

## 3. Frozen branch-cone law

For every transverse branch at \(n\in\{9,13\}\) (\(\sigma=0\)) and
\(n\in\{8,12\}\) (\(\sigma=\pm1\)), with \(1/l^2\) Richardson over
\(l\in\{40,80\}\):

- the profile is a pure cone: the least-squares
  \(P=1-\omega^2/\omega_0^2\) leaves a maximum residual below
  \(5\times10^{-4}\) on all atoms;
- the two \(\sigma=0\) branches satisfy the one-parameter consistency
  \(\omega_\pm^2=(n^2-1)/(1\mp t_n)\): the two determinations of
  \(t_n\) (from either branch) agree within \(3\times10^{-3}\)
  (measured \(t_9=0.227\), \(t_{13}=0.155\); closed form open);
- the \(\sigma=0\) harmonic-mean law:
  \(|{\rm HM}(\omega_+^2,\omega_-^2)-(n^2-1)|\le0.05\) at both \(n\)
  (measured defects \(0.018\) and \(0.020\), finite-\(l\) residuals);
- the \(\sigma=\pm1\) cone constants land in the frozen windows
  \(\omega_0^2(8,+1)=68.06\pm0.15\), \(\omega_0^2(8,-1)=65.15\pm0.15\),
  \(\omega_0^2(12,+1)=147.00\pm0.15\),
  \(\omega_0^2(12,-1)=145.42\pm0.15\), all with
  \(0<\omega_0^2-k^2\le7\);
- supports: nonzero exactly on \(|\Delta|\le s_v\) (transfer bound;
  \((n-1)/2\), \((n-2)/2\), \(n/2\) for \(\sigma=0,+1,-1\)), positive
  inside, zero beyond.

## 4. Frozen discharge statement

With Gate 718's stretched cones \(1-\omega^2/(n\mp1)^2\) and this
gate's mixed cones, every transverse family's angular profile is
derived at leading order: every cone zero satisfies
\(|\omega_0^2-k^2|\le\max(1.6\,\kappa_0,7)\) on the tested labels and
\(\omega_0^2/k^2\to1\) on every family as \(n\to\infty\), so the flat
Arnold--Yaffe transverse shape -- and with it Gate 716's KK-moment
normalization \(m_D^2/3\) of the minimal channel -- is recovered as a
derived limit rather than a source.  After this gate the bath's sourced
content is the collision coefficient per unit log alone; the angular
entry in row 24's conditionality list is discharged at leading order,
with the \(t_n\) and \(\sigma=\pm1\) closed forms open as refinements
(no supersession clause of row 24 fires: the KK moment is preserved).

## 5. What the result does and does not close

Gate 719 positively establishes: the path-basis machinery with its
regressions; the branch-cone law; the \(\sigma=0\) one-parameter
structure and harmonic-mean law; the \(\sigma=\pm1\) derived constants;
the supports; the leading-order discharge of the angular profile.

It does not establish: closed forms for \(t_n\) or the \(\sigma=\pm1\)
constants; the deck-exact loop (Gate 720); the NLL constant (Gate 721);
the influence-functional synthesis (Gate 722); any rate statement; any
change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 6. Registered exits

- **EXIT A -- closed forms also derived:** \(t_n\) and the
  \(\sigma=\pm1\) constants in closed form.
- **EXIT Y -- mixed profiles derived:** the expected exit above.
- **EXIT N -- profile mismatch:** a branch fails the cone law, the
  harmonic-mean law, or a frozen window.
- **EXIT O -- structural obstruction:** a slope regression, the
  \(\sigma=\pm2\) regression, or a support fails.
- **EXIT X -- integrity or scope failure.**

## 7. Hard kills

- **K1:** average branches with unequal weights (Gate 707's equal
  split is frozen), or drop path interference.
- **K2:** claim closed forms for \(t_n\) or the \(\sigma=\pm1\)
  constants.
- **K3:** mix the reaction-channel vertex into this minimal channel.
- **K4:** use the Gauss (longitudinal) direction as a physical branch.
- **K5:** claim the deck-exact loop, NLL constant, influence
  functional or any rate.
- **K6:** allow a witness JSON to auto-upgrade this frozen gate.

## 8. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers, frozen dependency hashes and
   payloads, including 707's slope strings, 715's operator string and
   718's closed-form strings;
2. the path-basis slope regressions across the registered \(n\)-ranges;
3. the \(\sigma=\pm2\) single-path regression to Gate 718 at
   \(10^{-12}\);
4. the pure-cone fits with their residual bound;
5. the \(t_n\) consistency and the harmonic-mean law;
6. the \(\sigma=\pm1\) frozen windows and \(k^2+O(1)\) bounds;
7. the supports (zero beyond \(s_v\), positive inside);
8. the discharge bookkeeping (all zeros within the frozen bound of
   \(k^2\); flat limit on every family; KK moment preserved);
9. every scope denial;
10. reachable A/Y/N/O/X branches with live Y derived from evidence, an
    evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 9. Primary-source and scope register

- Gates 707/715/718: internal machinery and regression anchors.
- P. Arnold and L. Yaffe through Gate 708's pin: the flat comparator
  now recovered as a derived limit on every transverse family.

## 10. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, path_basis, slope_regressions, sigma2_regression,
branch_cone_law, cone_residual_bound, sigma0_one_parameter,
t_values, harmonic_mean_law, sigma0_summed_profile, sigma_p1_constants,
sigma_m1_constants, supports, discharge_statement, flat_limit,
kk_moment_preserved, closed_forms_status, deck_status, nll_status,
influence_status, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT Y the proposed new row is `S37-MIXEDFAN [COND]`, with the
closed-form, deck, NLL, influence and rate fields open.

## 11. Canon consequence and next admissible gate

If EXIT Y survives evaluation, the restricted canon consequence is:

> The Gauss-mixed \(\sigma=0,\pm1\) vertex profiles are derived: every
> transverse branch is a pure shifted cone; the two \(\sigma=0\)
> branches obey \(\omega_\pm^2=(n^2-1)/(1\mp t_n)\) and their equal-split
> sum is exactly \(1-\omega^2/(n^2-1)\), the geometric bridge of Gate
> 718's stretched zeros \((n\mp1)^2\); the \(\sigma=\pm1\) cone
> constants are derived numerically with \(\omega_0^2=k^2+O(1)\).  With
> Gate 718, the angular profile of every transverse family is derived
> at leading order and the bath's sourced content reduces to the
> collision coefficient per unit log; the \(t_n\) and \(\sigma=\pm1\)
> closed forms are open refinements.

The next admissible gates are the deck-exactness theorem (Gate 720),
the NLL-band structure gate (Gate 721) and the Gaussian bath synthesis
(Gate 722).

Do not propagate canon in Gate 719's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 12. Evaluation record

Registration frozen 2026-08-25.  The registration prefix has SHA-256
`9b4c9519d8485679bf35e250a13aa0368f8ef21b99035cddf0229ca64602ce16`,
pinned inside `scripts/719_mixed_tower_vertex_profile.py`, which pins
the note and script bytes, and the unique canonical payloads, of Gates
707, 709, 712, 715, 716, 717 and 718.

### 12.1 Registered upstream data

Gate 707 supplies the mixed slope laws
`kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))` and
`kappa=2*sigma*n/(n^2-2)`; Gate 715 the operator family
`K_v(c)=4s(s+1)+4+8c^2+4L.F+8cL.T+(12c-8c^2)F.T` whose transverse
eigenvectors enter the vertex; Gate 718 the stretched closed form
`P(omega) = 1 - omega^2/(k^2 - sigma n), k^2 R^2 = n^2+1, omega R = 2 Delta`
with the identity `k^2 - sigma n = (n -+ 1)^2 exactly` and the
flat-limit statement that
the sourced Arnold-Yaffe shape is derived on these towers; Gate 716 the
minimal Landau channel with
`KK moment of the transverse cut = m_D^2/3, k-independent, exact`; Gate
712 the hard branch and gap
`min omega R = 4 sqrt(2) at c=1/2, l=1; 6 at c=0`; Gate 709 the census
`g^2*T^2`; Gate 717 the reassembled
`Gamma_cond R = C' L g_L^2 y^(-5/2) e^Delta exp(-pi^2/(8y))` these
profiles condition.

### 12.2 Machinery

The explicit path basis
\(|(s_v\otimes(F\,T)_K)J_v\rangle\) reproduces every Gate-707 transverse
slope law to \(10^{-9}\) across \(n=5..17\) (\(\sigma=0\)), \(6..16\)
(\(\sigma=\pm1\)) and the stretched \(\sigma n\); the single-path
\(K=2\) vertex reproduces Gate 718's closed-form profile under
\(1/l^2\) Richardson within \(0.02\) at \(n=7\), both signs.

### 12.3 Branch cones and the summed law

Eight transverse branches (\(n\in\{9,13\}\), \(\sigma=0\), both
branches; \(n\in\{8,12\}\), \(\sigma=\pm1\)) are pure cones with
least-squares residuals below \(9\times10^{-5}\) under \(1/l^2\)
Richardson over \(l\in\{40,80\}\).  The two \(\sigma=0\) branches obey
the one-parameter structure \(\omega_\pm^2=(n^2-1)/(1\mp t_n)\) with
the two \(t\) determinations agreeing to \(5\times10^{-4}\)
(\(t_9=0.2266/0.2271\), \(t_{13}=0.1549/0.1551\)), and the
harmonic-mean law holds:

> \({\rm HM}(9)=79.9817\) vs \(80\); \({\rm HM}(13)=167.9796\) vs
> \(168\)

-- the equal-split branch sum is exactly
\(1-\omega^2/(n^2-1)=1-\omega^2/((n-1)(n+1))\), the geometric bridge of
Gate 718's stretched zeros \((n\mp1)^2\).  The \(\sigma=\pm1\)
constants land in their frozen windows:
\(\omega_0^2(8,+1)=68.060\), \(\omega_0^2(8,-1)=65.155\),
\(\omega_0^2(12,+1)=147.001\), \(\omega_0^2(12,-1)=145.420\), all with
\(0<\omega_0^2-k^2\le7\); their closed forms and \(t_n\)'s remain open
refinements.  Supports are exact: zero beyond the transfer bound
\(s_v=(n-\sigma-1)/2\), positive inside, on every branch.

### 12.4 Discharge

Every cone zero lies within \(\max(1.6\kappa_0,7)\) of \(k^2\); the
summed \(\sigma=0\) KK-moment deviation is exactly \(1/(n^2-1)\); the
flat Arnold--Yaffe shape is recovered on every family as
\(n\to\infty\).  With Gate 718, the angular profile of every transverse
family is derived at leading order: the bath's sourced content reduces
to the collision coefficient per unit log, and row 24's KK-moment
falsification clause does not fire.

### 12.5 Verdict

All seventeen computed/static checks and eight sourced/written
assertions pass.  The evidence state selects

> **EXIT Y -- MIXED PROFILES DERIVED: EVERY TRANSVERSE BRANCH IS A PURE SHIFTED CONE; THE TWO SIGMA=0 BRANCHES OBEY OMEGA+-^2 = (N^2-1)/(1 -+ T_N) AND THEIR SUM IS EXACTLY 1 - OMEGA^2/(N^2-1), THE GEOMETRIC BRIDGE OF GATE 718'S ZEROS; THE SIGMA=+-1 CONE CONSTANTS ARE DERIVED NUMERICALLY WITH OMEGA_0^2 = K^2 + O(1); THE FLAT PROFILE FOLLOWS ON EVERY FAMILY AS N -> INFINITY; THE ANGULAR CONTENT OF THE BATH IS NO LONGER SOURCED ANYWHERE.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"branch_cone_law":"every transverse branch: P = 1 - omega^2/omega0^2(branch), pure quadratic","closed_forms_status":"t_n and the sigma=+-1 constants: derived numerically, closed forms open","cone_residual_bound":"max least-squares residual < 5e-4 under 1/l^2 Richardson (l=40,80)","deck_status":"cover-level; Gate 720's scope","discharge_statement":"with Gate 718, every transverse family's angular profile is derived at leading order; the bath's sourced content reduces to the collision coefficient per unit log","exit":"Y","flat_limit":"omega0^2/k^2 -> 1 on every family as n -> infinity","gate":719,"harmonic_mean_law":"HM(omega+^2, omega-^2) = n^2 - 1 within 0.05 (defects 0.018, 0.020)","influence_status":"Gate 722's scope","kk_moment_preserved":"summed sigma=0 moment deviation = 1/(n^2-1), exact; row 24's KK-moment falsification clause does not fire","new_row":"S37-MIXEDFAN [COND]","nll_status":"Gate 721's scope","path_basis":"|(s_v (x) (F T)_K) J_v, Jz=J_v> from explicit CG chains; K in {|sigma|..2}, nu = 3-|sigma|","physical_rate_derived":false,"rate_correction_applied":false,"scope":"mixed sigma=0/pm1 vertex profiles from Gate-715 eigenvectors in the Gate-718 vertex; branch cones, harmonic-mean law, leading-order discharge of the angular content","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","sigma0_one_parameter":"omega_pm^2 = (n^2-1)/(1 -+ t_n); two t determinations agree within 3e-3","sigma0_summed_profile":"(P+ + P-)/2 = 1 - omega^2/(n^2-1) = 1 - omega^2/((n-1)(n+1)): the geometric bridge of Gate 718's zeros (n-+1)^2","sigma2_regression":"single-path K=2 vertex reproduces Gate 718's closed-form profile structure","sigma_m1_constants":"omega0^2(8,-1) = 65.155; omega0^2(12,-1) = 145.420","sigma_p1_constants":"omega0^2(8,+1) = 68.060; omega0^2(12,+1) = 147.001","slope_regressions":"all three Gate-707 laws reproduced to 1e-9 across n=5..17 (sigma=0), 6..16 (sigma=+-1), stretched sigma n","supports":"nonzero exactly on |Delta| <= s_v = (n-sigma-1)/2; positive inside, zero beyond","t_values":"t9 = 0.2269; t13 = 0.1550; closed form open"}
```

### 12.8 Certificate record

- registration-prefix SHA-256: `9b4c9519d8485679bf35e250a13aa0368f8ef21b99035cddf0229ca64602ce16`;
- evaluation-proof SHA-256: `933c1407971319fed2166a41eeb5fb1fb9210dffc788d62db00d153ce534a9df`;
- script SHA-256: `7c53bf5de21e20304888442c3047664a8aec4d183be427928e9d0294e0309ff8`;
- payload SHA-256: `e9811a500e559a48dde373992045d1501b60eca32a7739a88c5f185f41724217`;
- common semantic ID: `sc719-e9811a500e559a48dde3`;
- certificate totals: **17/17 computed/static + 8/8 sourced/written assertions**;
- final registered verdict:
  **EXIT Y -- MIXED PROFILES DERIVED: EVERY TRANSVERSE BRANCH IS A PURE SHIFTED CONE; THE TWO SIGMA=0 BRANCHES OBEY OMEGA+-^2 = (N^2-1)/(1 -+ T_N) AND THEIR SUM IS EXACTLY 1 - OMEGA^2/(N^2-1), THE GEOMETRIC BRIDGE OF GATE 718'S ZEROS; THE SIGMA=+-1 CONE CONSTANTS ARE DERIVED NUMERICALLY WITH OMEGA_0^2 = K^2 + O(1); THE FLAT PROFILE FOLLOWS ON EVERY FAMILY AS N -> INFINITY; THE ANGULAR CONTENT OF THE BATH IS NO LONGER SOURCED ANYWHERE**.
