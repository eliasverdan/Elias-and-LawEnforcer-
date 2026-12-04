# What an origin of the gauge fields must do: a one-page test (16 November 2026)

*Author, 16 Nov: "so perhaps we stick to working the gauge fields problem then?", then "yes" to drafting this page.
A working page, not a result. It collects requirements that the record already has and four that follow from
today's work. Unrefereed. Nothing outside this folder was edited. Tags: [R] record, [C] computed here by hand at one
loop, [I] inference. BIG = big_paper/big.tex; S5 = standalone_papers/S5_naturality/S5.tex; N = this notes folder's
parent.*

**Use.** A candidate origin for the Pati–Salam gauge fields is put against §1–§4 in order. It passes only if every
line of §1 and §2 holds or is declared and counted, it names its door in §3, and it meets one line of §4.

## 1. What it must output

| | Requirement | Source |
|---|---|---|
| O1 | Gauge fields for su(4) ⊕ su(2)_L ⊕ su(2)_R, of compact type, each factor with propagating gauge bosons | [R] K1; BIG door H5 |
| O2 | Exact left–right parity, g_L = g_R, with spacetime parity acting as it does on the fibre | [R] K1; BIG `prop:parity` |
| O3 | The strict global form on every state the origin itself brings: no fermion with c = +1, no boson with c = −1, at any mass | [R] K2; a premise beyond the construction's fields |
| O4 | The fibre's (6,4) form in no kinetic term; no Pati–Salam charge on the graviton | [R] rule R1; S5 Lemmas G and F; BIG doors H2, H6, H9 |
| O5 | The couplings at the origin's scale. At the reduced Planck mass, for the record's four contents: 1/α₄ = 37–47, 1/α_R = 28–37, with α_R/α₄ = 1.25–1.35. The two are equal only near 10¹⁵ GeV | [C], from 1/α₄ = 38.94 and 1/α_R = 42.97 at m_R; no thresholds |
| O6 | No charged matter between m_R and the origin's scale beyond the declared content, or the running of O5 is replaced by the origin's own | [I] |

## 2. What today's work adds

1. **The gauge fields are elementary up to the Planck scale** [C, one loop]. With the declared content the couplings'
   poles are near 10²⁷ GeV for SU(2) and far beyond for SU(4). Inducing them at 10¹⁵–10¹⁶ GeV needs 23–26 extra
   vectorlike families (`N/gauge_origin_rescreen_2026-11-16/working/UNCOVERED.txt`, unrefereed). So the origin's
   scale is the Planck scale or above.
2. **Unification at the origin's scale is not what the data ask for** [C]. An origin that gives equal couplings at
   the Planck scale is off by 25–35 % in α_R/α₄, before thresholds. An origin that gives them equal near 10¹⁵ GeV is
   not at the Planck scale.
3. **The origin does not supply the gauge-loop premises** [R]. Those are conditions on the scalars at 1.5–2.5 × 10¹⁵
   GeV, and a featureless start at the Planck scale gives no vacuum at the right scale (W1, 1296 of 1296 grid
   points). No origin on the record delivers any of them (Re-screen GOR, unrefereed).
4. **The scalar boundary is a separate question** [R]. The 11 Nov boundary-sector scoping (refereed) finds no known
   kind of sector that makes the scalars featureless and massless there.

## 3. The door it must name

The naturality theorem (S5) says a connection built locally and equivariantly from a Lorentzian metric, with a
compact structure algebra, is trivial on maximally symmetric spacetimes and carries no gauge waves at linear order.
An origin drops one of its hypotheses. The record's grades (BIG, Table `door:tab`):

| Door | Hypothesis dropped | Grade |
|---|---|---|
| H0a | health: ghosts, Lee–Wick or purely virtual partners | CLOSED (tested) |
| H0b | Lorentz invariance of the dynamics or the vacuum | CLOSED (data) |
| H1 | a Lorentzian base | CLOSED (theorem) |
| H2 | a compact gauge algebra | CLOSED (theorem) |
| H3 | the connection is built from the metric alone: extra structure, composites of matter | CLOSED (tested) |
| H3 | the same: a connection independent of the metric, from boundary data or holography | OPEN-GENERIC |
| H3, H4 | locality or regularity of the rule | CLOSED (data), given the kinematics |
| H5 | every factor has gauge waves | CLOSED (data) |
| H6, H7a | Pati–Salam commutes with Lorentz on the fibre; the spin-two theorems | CLOSED (theorem) |
| H7b | no Pati–Salam-charged spin-two fields | MODEL-BUILDING |
| H8 | finitely many fields: towers of fermions | OPEN-GENERIC |
| H8 | the same: a majorant sigma model or soldering field | MODEL-BUILDING |
| H9 | no redundancy removes negative norms | CLOSED (theorem) |
| H11† | isometries of an internal space | MODEL-BUILDING |
| H12† | the composite connection of the majorant sigma model; a holographic dual | OPEN-GENERIC |
| 0 | a framework that uses none of these routes | OPEN-GENERIC |

Dropping one hypothesis passes one obstruction, not a whole route.

## 4. What would count

At least one, by the origin's own structure and not by declaration:
- the Pati–Salam type with its parity comes out of the origin, with the couplings of O5 or their ratio;
- the strict global form holds as a consequence, for all its states;
- the separated reading, input (vii), is removed: the gauge bundle is no longer a declared second object;
- something is predicted that a generic left–right Pati–Salam model with the same fields does not predict.

An origin that only supplies some compact gauge group, or supplies Pati–Salam as an input, is the record's
OPEN-GENERIC: it works and derives nothing from the bundle.

## 5. Already screened

About seventy mechanisms, row by row, in `N/gauge_origin_rescreen_2026-11-16/working/SCREEN.txt`; the surveys of 13
and 14 Oct; the 8–9 Nov outside brief and search; the 11 Nov boundary-sector scoping. Check a new idea against those
before testing it.
