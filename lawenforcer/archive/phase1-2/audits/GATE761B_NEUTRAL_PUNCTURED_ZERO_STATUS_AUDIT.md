# Gate 761B neutral punctured-zero status audit

Date: 2026-09-01  
Status: **the complete `q=0` ledger and the full punctured low-`q` strip are
proved; the positive-`q` compact and finite-UV complements remain partial**  
Canonical/frozen files changed: none  
Decision code:
`761B-Q0-UNIQUE-ORIGIN-ZERO-PROVED__LOW-Q-STRIP-CLOSED__COMPACT-UV-COMPLEMENTS-REMAIN`

## 1. Decisive infrared result

Closed-domain nonsingularity is false, but the zero is now classified rather
than hidden by the old `q=0.03` scan floor.

At `(q,theta)=(0,0)`, order the corrected exact `24 x 24` bipartite block as

\[
 L=\{0,1,2,12,13,14\},\qquad
 H=\{3,\ldots,11,15,\ldots,23\}.
\]

The outward q-zero transfer construction treats the removable
`sinh(kappa L)/kappa` limit analytically.  The `18 x 18` heavy block is
certified invertible with Rump radius

\[
 \rho_H=1.840020400006823\times10^{-12},
\]

while the six-dimensional light Schur complement is exactly zero at the
origin.  Therefore the corrected bipartite block has rank 18 and nullity 6.
The exact spin-bipartite doubling gives rank 36 and nullity 12 for the full
`48 x 48` antisymmetric Nambu matrix.

The persisted mixed flavour order is
`(nu_L,h[0:3], N_h^c[3:6], L_R^0,l[6:9], N_l[9:12])` in every spin/Nambu
copy.  Under the exact bipartite extraction, the six light indices
`{0,1,2,12,13,14}` are precisely the `nu_L,h` slot in the two row/column
copies.  Reconstructing the null vectors through the heavy solve adds only
`L_R^0,l[6:9]` components; it adds no `N_h^c[3:6]` or `N_l[9:12]` source
component.  The nullity is therefore algebraically in the electroweak-doublet
sector rather than a pure sterile boundary direction.  Calling it a physical
active-neutrino pole still requires the Minkowski residue/normalizability
analysis and remains open.

## 2. The small-angle factor is now a theorem

Let `S(theta)` be the `6 x 6` light Schur complement on `q=0`.  Wilson
reflection makes it even, and the origin theorem gives `S(0)=S'(0)=0`.
Thus, for nonzero theta,

\[
 {S(\theta)\over\theta^2}
 =\int_0^1(1-t)S''(t\theta)\,dt.
\]

Second-order automatic differentiation through the exact transfer,
polarization, chart-free block and heavy solve gives an outward enclosure of
this integral on `0 <= theta <= 0.01`.  It passes with

\[
 \rho_{S/\theta^2}=2.0867655986057474\times10^{-4},\qquad
 \rho_{H}=6.204210505989759\times10^{-4}.
\]

Consequently `S(theta)` is nonsingular for every `0 < theta <= 0.01`.
The earlier q-zero line atlas certifies the complement through `theta=pi`;
all of its unresolved boxes lay below `theta=0.0071125030517578125` and are
therefore covered by the factored theorem.  The endpoint `theta=pi` also has
an independent point interval certificate with rho
`1.5792303813671207e-12`.

The exact q-zero conclusion is therefore:

| q-zero Wilson stratum | neutral verdict |
|---|---|
| `theta=0` | unique proved zero; `X24` nullity 6 |
| `0<theta<=pi` | proved nonsingular |
| `theta=pi` gauge-enhancement endpoint | neutral block nonsingular |

Because `det X24 = det(H) det(S)` and the factored `6 x 6` matrix is
nonsingular at the origin, `det X24` has exact order `theta^12` on `q=0`.
Equivalently, the corrected full-48 Pfaffian magnitude has order `theta^12`,
while the full `48 x 48` determinant has order `theta^24`.

Along `theta=0`, the successor two-variable certificate now proves
`det X24 = q^6 F(q)` with `F(q)` nonzero throughout `0<=q<=0.03`.  The six
light singular directions therefore lift linearly as an interval theorem,
not merely as the earlier native diagnostic.  The full-48 Pfaffian magnitude
has order `q^6` and its determinant has order `q^12`.

## 3. Compact punctured-domain ledger

The stored two-chart Taylor chain followed by the exact D/N-response Schur
continuation first proved the compact-area fraction

\[
 0.9933422803878783.
\]

A bounded one-pass test of every one of its 33,766 residual cells in the
pole-free native third chart then certified 3,520 cells, adding the exact
area fraction `0.0006676912307739013`.  The combined certified fraction is

\[
 0.9940099716186522=99.40099716186522\%.
\]

It leaves the exact normalized area `0.005990028381347573`, or
`0.5990028381347573%`, in 30,246 unresolved cells.  Their q-projection still
has nine connected components:

```text
[0.12339843750000001, 0.131181640625]
[0.15453125,          0.15842285156250002]
[0.1662060546875,     0.17398925781250002]
[4.6026318359375,     4.614306640625]
[4.8439111328125,     4.8594775390625]
[5.2486376953125005,  5.268095703125001]
[6.240996093750001,   6.2448876953125]
[6.902568359375,      6.9064599609375]
[7.0232080078125,     7.027099609375]
```

Their theta-projection is the full Wilson interval, but this is a projection:
it does not say that every theta is unresolved at every q.  Independent
sweep-line reconstruction finds no positive-area overlaps and no escaped
cell.  Failed Rump tests remain unknown; they are not evidence of a zero.
The third chart removes the former lower part of strip 4 but no entire
component.  Its first six strips are mainly limited by interval dependency,
whereas strips 7--9 expose genuine native-coordinate ill-conditioning.  That
diagnosis argues against brute native refinement; it does not diagnose a
physical zero.

The subsequent projective BFV/Forman pilot is deliberately not included in
this coverage figure.  It tested only preregistered selected cells and changed
neither the stored atlas nor the certified area.

## 4. Finite UV bridge and uniform tail

The compactified theorem for every `q>=11` and every Wilson angle is complete.
Its maximum accepted full-block Rump radius is `0.9528593618191901` and it has
no unresolved box.

For the finite bridge `8<=q<=11`, the continuation certifies all 37,874
formerly unresolved rectangles.  Combined certified compactified area is one
up to the recorded `1.0880185641326534e-13` floating accumulation residual;
there is no remaining bridge cell.

## 5. Honest merged status

| domain | result |
|---|---|
| `q=0, theta=0` | unique classified zero, nullity proved |
| `q=0, 0<theta<=pi` | zero-free theorem complete |
| `0<q<=0.03, 0<=theta<=pi` | zero-free theorem complete away from the origin; `q^6` axis order proved |
| `0.03<=q<=8` | 99.40099716186522% certified; 30,246-cell complement of area fraction `0.005990028381347573` in nine narrow q-components remains |
| `8<=q<=11` | zero-free theorem complete |
| `q>=11` | uniform zero-free theorem complete |

There is no global `q>0` zero-exclusion theorem yet because the nine compact-
band components remain.  Gate 761 re-entry also still requires the
Pfaffian/eta orientation and Minkowski-residue work; none of the magnitude
results licenses those steps.

## 6. Best next analytic target

The proposed two-variable factorization has now succeeded.  It closes
`0<q<=0.03` for every Wilson angle by combining the exact
`S=qA+theta^2 B` cone theorem through `theta=0.4` with 448 certified
block-Schur rectangles through `theta=pi`.

The bridge is finished.  The pole-free native third chart is also valid, and
its bounded exhaustive pass certified 3,520 additional cells without changing
any Card coefficient or proof threshold.  It is not an efficient global
closure chart: the last three strips are poorly conditioned in the native
homogeneous coordinates, while much of the first six remains dominated by
interval dependency.

That projective construction has now passed at its exact algebraic scope.  It
gives a bounded homogeneous `48 x 48` matrix `Khat`, forms no response inverse
or response denominator, removes the positive transfer grading before the
quadratic cap, and obeys

\[
 \det\widehat K=\det(E)^{-4}\det X_{\rm native}.
\]

The multiplier is everywhere positive, so the two matrices have the same
zero set.  In a reviewed bounded pilot, 18 selected whole cells were tested;
one passed without subdivision.  Bounded q-subdivision certified the one
selected closest-to-ceiling parent in each of strips 1--5, but not those in
strips 6--9.  This is not a theorem for all cells in any strip and made no
atlas or coverage change.

The proposed ordinary `u=sin^2(theta/2)` matrix descent of deterministic
`46+2` and `44+4` Schur reductions has also been tested and rejected.  On the
selected strip-6 chart, reflection and the `2*pi` shift act by nontrivial
signed row/column transitions, while the pivot chart is not certified regular
at `u=0`.  Thus those residual matrices are transition-covariant objects, not
single-valued ordinary matrices of `u`.  Their determinant transition
multipliers are nevertheless `+1`; this obstruction is not zero evidence and
does not obstruct scalar-invariant, projective or bundle-valued descent.

The next honest target is therefore the exact scalar `det(Khat)`: make its
reflection and `2*pi` symmetry proof explicit, express the resulting even
trigonometric polynomial as a polynomial in `cos(theta)`, and certify it in
direct `(q,theta)` coordinates using overlapping regular Schur charts away
from their poles.  A transition-covariant twisted two-mode treatment remains
a valid alternative.  Brute refinement of the present native chart, or an
ordinary matrix-valued `u` pilot, is not the recommended route.

## 7. Reproducibility ledger

- Origin/nullity script:
  `GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py`, SHA-256
  `F507FDEEF5677283E775E549504E37EB60E7ED912B1C39C5FB495F4623C443D8`.
- Origin/nullity result:
  `GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_RESULT.json`, SHA-256
  `6FF55D98225571765D25171015ADF3F135E47BC31EDA262C4436908AEF6463D5`.
- Factored small-angle script:
  `GATE761B_NEUTRAL_IR_FACTORED_SCHUR_CERTIFICATE.py`, SHA-256
  `A4C555D80FAB978859B3C329CFAA36976B5DBCE9A09C2B9CABDA3E05E4A15E71`.
- Factored small-angle result:
  `GATE761B_NEUTRAL_IR_FACTORED_SCHUR_RESULT.json`, SHA-256
  `4A98262B485F5CF42DF72D4ADB63BB8A2631380D45E2CD2A37C44292B1FAFBE2`.
- Full low-`q` two-variable certificate:
  `GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py`, SHA-256
  `C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF`.
- Full low-`q` two-variable result:
  `GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_RESULT.json`, SHA-256
  `552B6C7EBD1911E103C0852665A5E9C71384CAE93837F045B481F1E61EB9CB24`.
- Latest compact two-chart result:
  `GATE761A_NEUTRAL_TWO_CHART_N_PILOT_RESULT.json`, SHA-256
  `9EA69BF9535D7C0A6AE337ED70E9131EDA35F6DA1C22D9484561065FD7458154`.
- Finite bridge union result:
  `GATE761A_NEUTRAL_UV_BRIDGE_UNION_RESULT.json`, SHA-256
  `0D45C55CC3EE28DBAB4D336B66E81E01FB24A8DD565166652347E1FD1B003A2F`.
- Compact/bridge Schur-continuation certificate:
  `GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_CERTIFICATE.py`,
  SHA-256
  `0E27CC031886190069C7B17E59827C81AFECCBCD8CC6885978787278F439280A`.
- Compact/bridge Schur-continuation result:
  `GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json`,
  SHA-256
  `2779B4455DC6FE491BB7913855FE5D11A32646D702215443FA588B5803B011D9`.
- Compact/bridge Schur-continuation audit:
  `GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_AUDIT.md`,
  SHA-256
  `72D2519E1148D89A8DE3240ED130A58914B74D136C1987F5962079468D902B1D`.
- Native third-chart certificate:
  `GATE761B_NEUTRAL_NATIVE_THIRD_CHART_CERTIFICATE.py`, SHA-256
  `919F147D7FF1CD9E5EE066E4A80F88CD03F10E0C1B3D272700E465E0ABFB935A`.
- Native third-chart result:
  `GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json`, SHA-256
  `26AFB708AD67E9C5B7FDBD735ADDEF59547CC83F69141487BECE098C8722D30E`.
- Native third-chart audit:
  `GATE761B_NEUTRAL_NATIVE_THIRD_CHART_AUDIT.md`, SHA-256
  `625565903A464BC7AEBEFC421647B4D3A189125731A0F102F74992B4C6793434`.
- Projective BFV/Forman pilot certificate:
  `GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_CERTIFICATE.py`, SHA-256
  `D6ABBC8E93935502C299A7CB06CB74E5E8D4DF5A7098E6A6E2CA9168B7F0AF38`.
- Projective BFV/Forman pilot result:
  `GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json`, SHA-256
  `BC84192576AB8DA4341C24766424884F6F4A2BE2CF417B9B79F8512C09E28DDF`.
- Projective BFV/Forman pilot audit:
  `GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_AUDIT.md`, SHA-256
  `B430400A7E73D11A1164B278644654D880156E07276D95231A3AE86216C22019`.
- Projective Schur ordinary-`u` obstruction certificate:
  `GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_CERTIFICATE.py`,
  SHA-256
  `A1707C9F4A07580F0D111370C9302D6E3D4AE1D0308EF917771AE06D6782BE30`.
- Projective Schur ordinary-`u` obstruction result:
  `GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_RESULT.json`,
  SHA-256
  `CC1E2025E8A6F47B4B9F2765B808792D3B932D7B57540B9BFBB7B8858927BBD8`.
- Projective Schur ordinary-`u` obstruction audit:
  `GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_AUDIT.md`,
  SHA-256
  `571CD12CD9A332ECDB73299E1B158122BDE07F00D063B91773037681A6778166`.
- Uniform q>=11 result:
  `GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json`, SHA-256
  `7A5C6E9716C406007A168D1E95A70AFF97A55824849A847ECEA55EA3E76997BB`.

All scripts rerun against the frozen synthetic Card and corrected native
Majorana sign with zero Card changes, zero threshold changes and zero
canonical edits.
