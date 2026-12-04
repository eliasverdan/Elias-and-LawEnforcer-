# Comparison WMC: S4's real-mass-shell classification and the worldline mass computation of 18 Nov

**REFEREED 18 Nov (`working/REFEREE_WMC.txt`, MINOR; the claimed novelty withdrawn). `DISPOSITIONS_WMC.txt` takes
precedence over this note. The body below is as refereed and not corrected.**

**Status.** Exploratory. Not registered, unrefereed, one instance. No existing file was edited. Statements are about
modules, forms and operators under stated premises; nothing here is a claim about nature.

Files: `working/wmc_check.py` (run with `py -3.11 wmc_check.py > wmc_check_output.txt`), `working/wmc_check_output.txt`
(64 checks, 0 failed).

Tags: **[C]** computed in `wmc_check.py` (section letter given); **[H]** by hand, argument given; **[R]** record, file
given; **[I]** inference.

Compared:
- RESULT 1 [R]: `standalone_papers/S4_lorentzian_real_structure/S4.tex` (Thm 6.1, Prop 4.4, Thm 7.1; dispositions
  `DISPOSITIONS_S4_2026-11-13.txt` read, no change to the mathematics); the same in `big_paper/big.tex`
  Prop. `prop:lorentzian` and reported in `S8.tex` Section `fg:sub:finite`.
- RESULT 2 [R]: `../worldline_fermions_2026-11-18/working/REFEREE_WL.txt` item (c) last bullet and verdict (iii),
  `referee_wl/ref3_mass.py`, `ref3_mass_output.txt`, and `DISPOSITIONS_WL.txt` "A POINTER, NOT A RESULT".

---

## 0. Answer

1. **Block by block, the referee's finding is S4, read in the composition with `beta_F = gamma_F`.** The worldline
   supercharge with a mass term is literally S4's composed operator, `sqrt(2) Q = pslash (x) 1 + chi_M (x) D_F` with
   `D_F = c Gamma(phi)`, and "(Dirac form) x (positive internal form)" is S4's composed Krein form for
   `beta_F = gamma_F`. All eight lines of `ref3_mass_output.txt` (four cases, two conventions) are reproduced and equal
   S4's verdict under this dictionary [C: C, D]. This part is a corollary of S4 (Prop 4.4(a), Lemma 5.4, Thm 6.1(i)),
   restricted to the ten operators `Gamma_a`.
2. **With both blocks at once it is a different datum from each of S4's eight, and it is unitarily equivalent to S4's
   selected one.** The operator `i Gamma(v_+) + Gamma(v_-)` lies in none of the eight menus. Its real structure has
   finite factor `chi_- J_+` (= `P_- J_+` = `chi_+ J_-`), which is not Clifford-compatible in S4's sense (sign `+` on
   `V_+` generators, `-` on `V_-` generators) and so is outside S4's list `{J_+, J_-}`. But
   `chi_- J_+ = W' J_+ W'^{-1}` with `W'` the phase `1` on left-handed (`chi_- = +1`) and `-i` on right-handed
   (`chi_- = -1`) states, and `1 (x) W'` carries S4's composition `(J_-, gamma_F)` (composed `-J_M (x) J_+`,
   `beta_M (x) 1`) onto the worldline datum, with `D_F = gamma_F D_E`,
   `D_E = i gamma_F Gamma(v_+) - D_dir(v_-)` [C: F].
3. **So the relation is: a special case after a change of frame, not the same statement and not a rederivation of
   S4's uniqueness.** The worldline does not single out `(J_-, gamma_F)` among the eight as they are written (none of
   the eight passes, section 3). It gives nothing S4 lacks about mass shells. What it adds is a description of S4's
   selected datum: it is the datum in which the vectors of `V` act by Clifford multiplication of the *compact* form of
   the Clifford algebra (section 4, N1), which S4 does not say.

---

## 1. The dictionary

Conventions are S4's throughout (`eta = (+,-,-,-)`, `v^2 = G(v,v)`, `beta_M = -gamma^0`, product rule S4 eq. (5.1)).

**D1. Module and generators [C: C].** The 128-dimensional worldline module is `C^4 (x) S`. In the ungraded form A,

    theta^mu = (gamma^mu (x) 1)/sqrt2,      psi_A = (chi_M (x) Gamma_A)/sqrt2.

These fourteen operators satisfy the relations of Cl(7,7) and are Hermitian exactly when they square to `+1`; a unitary
intertwiner `T` to the referee's Jordan-Wigner matrices is constructed and used for every comparison below. The other
ungraded form B (`gamma^mu (x) gamma_F`, `1 (x) Gamma_A`) is equivalent by `U = P_+(chi_M) (x) 1 + P_-(chi_M) (x) gamma_F`.

**D2. Supercharge [C: C].** `sqrt(2) Q(k) = pslash (x) 1 + chi_M (x) c Gamma(phi)`: S4's composed operator with
`D_F = c Gamma(phi)` (`phi^A = G^{AB} phi_B`; the index lowering only changes the sign of `v_-`). The total parity is
S4's `chi = chi_M (x) gamma_F`.

**D3. Inner product [C: C].** The referee's form (`B = g[0]`) is `gamma^0 (x) 1 = -(beta_M (x) 1)`, which is S4's
composed `beta = beta_M (x) beta_F gamma_F` for **`beta_F = gamma_F`** and for no other of the four. The warning in the
task is real: in form B the same form reads `gamma^0 (x) gamma_F`, so "positive internal form" is "finite factor 1"
only in form A, which is the form in which S4's product rule is written. S4's four Krein forms in worldline language
(finite factor `X = beta_F gamma_F`):

| `beta_F` | worldline internal form `X` | `psi_A` self-adjoint? (`V_+` / `V_-`) |
|---|---|---|
| `1` | `gamma_F`, the psi-parity | yes / anti |
| `gamma_F` | `1`, the positive form | anti / yes |
| `chi_+` | `chi_- = P_-`, product of the four negative psi | anti / anti |
| `chi_-` | `chi_+`, product of the six positive psi (times i) | yes / yes |

The last line: the form for which all fourteen odd coordinates are self-adjoint, i.e. the `so(1,3)+so(6,4)`-invariant
form of the graded product, is S4's fibre's own Krein form `beta_F = chi_-` [C: C]. The referee's positive form is
therefore *not* the fibre's own form; it is the form S4 selects.

**D4. Sign convention of eta [C: C].** With `eta = (-,+,+,+)` the base generators are `i gamma^mu (x) 1` on the same
module and `Q_(-)(k; c) = i Q_(+)(k; -ic)`. The convention change is the relabelling `c -> -ic`; the referee's form is
`beta_M (x) 1` again. Nothing else depends on it. This is why the referee's two tables are each other's mirror.

**D5. The mass terms as S4 operators [C: E].** With `c` in S4's convention:

| operator | Hermiticity | type (S4 Rem. 3.3) | shells | admissible in |
|---|---|---|---|---|
| `Gamma(v_+)` | Hermitian | Majorana-type | imaginary | `(J_+,1)`, `(J_+,chi_-)` |
| `i Gamma(v_+)` | anti-Hermitian | Majorana-type | real | `(J_-,gamma_F)`, `(J_-,chi_+)` |
| `Gamma(v_-)` | anti-Hermitian | Dirac-type | real | `(J_+,gamma_F)`, `(J_+,chi_-)` |
| `i Gamma(v_-)` | Hermitian | Dirac-type | imaginary | `(J_-,1)`, `(J_-,chi_+)` |

- The sextet `V_+ = (6,1,1)` is a **Majorana-type** direction (it anticommutes with `chi_+`); the bidoublet
  `V_- = (1,2,2)` is **Dirac-type**. This agrees with big.tex Rem. after the family menu ("Majorana channels
  (10,1,3) and (6,1,1)", "Dirac channels (1,2,2), (15,2,2)") [R: big.tex l. 4450-4453].
- `i Gamma(v_+) = gamma_F D_E` with `D_E = i gamma_F Gamma(v_+)` in the Euclidean menu `M_E`. In the normal form it
  has `a = 0` and a symmetric `b = diag(b_L, b_R)` with **both** `b_L` and `b_R` nonzero. It is in the full menu
  (272 dimensions) but **not** in the Chamseddine-Connes subspace `D_E(phi,H)`, whose Majorana block is
  `diag(0,H)`. It is not the right-handed-neutrino direction.
- `Gamma(v_-)` is Clifford multiplication, admissible for `(J_+, gamma_F)` and for the fibre's own `(J_+, chi_-)`,
  **not** for `(J_-, gamma_F)` (S4 Prop 4.4(c) says `Gamma(v)` is never in that menu). In `(J_-, gamma_F)` the
  bidoublet appears as `chi_+ Gamma(v_-)` (S4 Prop 4.4(c)) or as `i chi_- Gamma(v_-) = gamma_F D_dir(v_-)`, with
  `D_dir = i chi_+ Gamma(y)` the Chamseddine-Connes Dirac block of S4 Prop 4.4(b). The Dirac-type part has two real
  copies of (1,2,2); these are the two.
- **The tachyons.** The referee's wrong-phase sextet term is `Gamma(v_+)`: this *is* S4's Clifford multiplication in
  the fibre's own Krein form, a Majorana-type direction, and its tachyon is S4 Thm 6.1(ii) for that operator
  (`Gamma(v_+)^2 = G(v,v) > 0`). The two descriptions differ only in the form used: S4 says "self-adjoint for the
  fibre's own form, and tachyonic"; the referee says "not self-adjoint for the positive form, and tachyonic". The
  referee's wrong-phase bidoublet term `i Gamma(v_-)` is Hermitian and Dirac-type; it is not admissible for
  `(J_+, chi_-)`, and its tachyon is an instance of S4 Thm 6.1(i) (`beta_F = 1` or `chi_+`), not of the tachyon
  statement (ii). In the fibre's own form the bidoublet `Gamma(v_-)` has real shells (S4 Thm 6.1(ii), Dirac-type part).

**D6. The real structure [C: F].** Composed reality of `chi_M (x) D_F` under `J = J_M (x) C_fin` is
`C_fin D_F C_fin^{-1} = -D_F`.

| finite factor `C_fin` | square | sign on `Gamma_a` (`V_+`, `V_-`) | commutes with bivectors (21 compact / 24 non-compact) | S4 label |
|---|---|---|---|---|
| `J_+` | +1 | +, + | 21 / 24 | composed `-J_M (x) J_+`, data `(J_-, .)` |
| `J_-` | -1 | -, - | 21 / 24 | composed `-J_M (x) J_-`, data `(J_+, .)` |
| `chi_- J_+ = chi_+ J_-` | +1 | +, - | 21 / 0 | none of the eight |
| `chi_+ J_+ = chi_- J_-` | -1 | -, + | 21 / 0 | none of the eight |

- The referee's `P_- J` is `J_M (x) chi_- J_+` up to a phase and a factor of the total parity `chi`, in both
  conventions: all six real structures printed in part B of `ref3_mass_output.txt` were transported with `T` and
  identified [C: F]. Since `chi_- = Gamma_6 Gamma_7 Gamma_8 Gamma_9 = P_-`, the referee's name is exact.
- `chi_- J_+` has the same KO signs as `J_+` (square `+1`, anticommutes with `gamma_F`: KO-dimension six) and the
  same commutation with all three gradings. It is not a phase multiple of `J_+` or `J_-`. It commutes with the
  Hermitian generators `Gamma_a (a<=5)`, `i Gamma_b (b>=6)` of Cl(10,0): it is the real structure of the compact
  form, as the referee said.
- The composed worldline `J_M (x) chi_- J_+` equals neither `-J_M (x) J_+` nor `-J_M (x) J_-`: it is **none of
  S4's eight composed real structures**.
- `chi_- J_+ = W' J_+ W'^{-1}` exactly, `W' = P(chi_-=+1) - i P(chi_-=-1)` (`= e^{-i pi/4} exp(i pi chi_-/4)`).
  `W'` commutes with `chi_+`, `chi_-`, `gamma_F` and the 21 compact bivectors (hence with the even Clifford
  algebras of the two blocks, which is all that S4 uses of the Pati-Salam algebra), and with none of the 24
  non-compact bivectors. It does not fix the generators: `W'^{-1} Gamma_b W' = -i chi_- Gamma_b` for `b >= 6`.

---

## 2. The four cases

S4 convention `eta = (+,-,-,-)`; for `eta = (-,+,+,+)` replace `c` by `-ic` (rows permute; all eight referee lines
checked) [C: D].

| case | referee: self-adj. (pos. form) / m^2 / J^2=+1 / J^2=-1 | S4: `D_F` | S4 verdict | agree |
|---|---|---|---|---|
| `V_+`, c = 1 | no / tachyon / no / yes | `Gamma(v_+)`, Hermitian, Majorana-type | not admissible for `beta_F = gamma_F`; admissible for `(J_+,1)`, `(J_+,chi_-)`; imaginary shells (Thm 6.1(i),(ii)) | yes |
| `V_+`, c = i | yes / real / yes / no | `i Gamma(v_+)`, anti-Hermitian, Majorana-type | admissible for `(J_-,gamma_F)` (composed `J^2 = +1`), also `(J_-,chi_+)`; real shells | yes |
| `V_-`, c = 1 | yes / real / no / yes | `Gamma(v_-)`, anti-Hermitian, Dirac-type | admissible for `(J_+,gamma_F)` (composed `J^2 = -1`), also `(J_+,chi_-)`; real shells | yes |
| `V_-`, c = i | no / tachyon / yes / no | `i Gamma(v_-)`, Hermitian, Dirac-type | not admissible for `beta_F = gamma_F`; admissible for `(J_-,1)`, `(J_-,chi_+)`; imaginary shells (Thm 6.1(i)) | yes |

Reading [C: D; H]: "self-adjoint for the positive form" = `gamma_F`-Krein-self-adjoint = anti-Hermitian (an odd
operator anticommutes with `gamma_F`); "real mass" = S4 Lemma 5.4; the referee's "J with J^2 = +1" in his part A (his
candidates there are uniform on the ten fibre generators) = `D_F` is `J_-`-real; "J^2 = -1 only" = `D_F` is
`J_+`-real. The referee's sentence "for phi in V_- the self-adjoint real-mass term is compatible only with a J of
square -1" is true within those candidates; with the non-uniform `chi_- J_+` it has `J^2 = +1`, which is his part B.

---

## 3. The table of eight on the worldline

Test: mass terms **linear in psi_A**, `D_F = c Gamma(v)`. For each datum the inner product is (Dirac form) (x)
`X = beta_F gamma_F` and the reality condition is S4's composed `J`. In each block exactly one phase `c` in `{1, i}`
makes the term Krein-self-adjoint; the table gives that phase, its shell, and whether it is `J`-real [C: G].

| datum | `X` | composed `J`, `J^2` | `V_+` (sextet) | `V_-` (bidoublet) | both, with `J^2 = +1` |
|---|---|---|---|---|---|
| `(J_+,1)` | `gamma_F` | `-J_M (x) J_-`, -1 | c=1: tachyon, real: yes | c=i: tachyon, real: no | no |
| `(J_+,gamma_F)` | `1` | -1 | c=i: real mass, real: no | c=1: real mass, real: yes | no |
| `(J_+,chi_+)` | `chi_-` | -1 | c=i: real mass, real: no | c=i: tachyon, real: no | no |
| `(J_+,chi_-)` | `chi_+` | -1 | c=1: tachyon, real: yes | c=1: real mass, real: yes | no |
| `(J_-,1)` | `gamma_F` | `-J_M (x) J_+`, +1 | c=1: tachyon, real: no | c=i: tachyon, real: yes | no |
| `(J_-,gamma_F)` | `1` | +1 | c=i: real mass, real: yes | c=1: real mass, real: **no** | no |
| `(J_-,chi_+)` | `chi_-` | +1 | c=i: real mass, real: yes | c=i: tachyon, real: yes | no |
| `(J_-,chi_-)` | `chi_+` | +1 | c=1: tachyon, real: no | c=1: real mass, real: no | no |

("real" = `J`-real.) **None of S4's eight data passes.** `(J_-, gamma_F)` passes for the sextet alone, as does
`(J_-, chi_+)`; `(J_+, gamma_F)` and `(J_+, chi_-)` pass for the bidoublet alone, with `J^2 = -1`.

With the reality condition left free [C: G]: for each of the four forms the antiunitary compatible with the
self-adjoint terms of both blocks is unique up to a phase (Schur; and up to the factor `chi`, which acts as `+-1` on
each parity half) and is

| `beta_F` | self-adjoint phases (`V_+`,`V_-`) | real mass (`V_+`,`V_-`) | `C_fin` | composed `J^2` | verdict |
|---|---|---|---|---|---|
| `1` | 1, i | no, no | `chi_+ J_+` | -1 | fail |
| `gamma_F` | i, 1 | yes, yes | `chi_- J_+` | +1 | **pass** |
| `chi_+` | i, i | yes, no | `J_+` | +1 | fail |
| `chi_-` | 1, 1 | no, yes | `J_-` | -1 | fail |

So, over the four Krein forms and all antiunitaries: self-adjoint real-mass terms linear in psi from both blocks
exist only for the positive internal form, their real structure is then forced to be `chi_- J_+`, and its square is
`+1`. (Over the 16 pairs of a form with `C_fin` in `{J_+, J_-, chi_- J_+, chi_+ J_+}`, exactly one passes.) Two
remarks keep this in proportion:
- "Real masses in both blocks force `beta_F = gamma_F`" is S4 Thm 6.1(i) restricted from the 272-dimensional menu to
  the ten vectors; the restriction still separates the four forms. It is a corollary of S4's proof, not a new route to
  it [H].
- The requirement `J^2 = +1` selects nothing further once the form is positive: the real structure is unique and
  its square happens to be `+1` [C]. And it is not needed to exclude the other three forms; the mass shells do that.

**Which of the four options of the task.** (i) for the single-block statements and for the positive form; (ii) only
for the wrong-phase sextet; not (iii), in the sense that the worldline does not rederive S4's selection among the
eight: it rederives `beta_F = gamma_F` only if one adds "real masses in both blocks" to the referee's premises (he took
the positive form as given), and for the real structure it lands *outside* the eight. (iv) for the both-blocks
statement as written: it is a statement about a ninth datum, equivalent to S4's selected one by `W'`.

**Inputs.** What the worldline statement does not use, compared with S4 [R: S4 Sec. 4-6; I]: the restriction of `J_F`
to Clifford-compatible real structures (it must drop it); the full menu, in particular the right-handed-neutrino
direction and property (P2); the Grassmann action (P4); the kinetic-metric criterion (P3). (S4's classification does
not use the order conditions either; it uses only that the algebra commutes with the gradings.) What it uses that S4
does not: that the mass term is *linear in the odd coordinates* `psi_A`, i.e. that the ten operators `Gamma_A`
themselves are part of the structure; mass terms from *both* blocks; and, as in the referee's note, the choice of
polarisation that defines the positive form, the parity projection, and a reality condition
[R: `DISPOSITIONS_WL.txt` W1, W2]. S4's menu contains the bidoublet in the frame where the real structure is `J_+`
at the price of a term of degree seven in psi (`chi_+ Gamma(v_-)`, or `i chi_- Gamma(v_-)` of degree three); the
worldline keeps the term linear at the price of a real structure that is not uniform on the generators. These are
the same datum in two frames (D6).

---

## 4. What is new, and what is not

**N1 (new as a stated identification; small) [C: F].** S4's selected datum `(J_-, gamma_F)` is, in the frame rotated by
`W'`, the datum of the compact form of the Clifford algebra with its own structures. Precisely: the ten operators

    t_a = i Gamma_a (a <= 5),     t_b = -i chi_- Gamma_b (b >= 6)

all lie in `M(J_-, gamma_F)`, anticommute, square to `-1` (they are `W'^{-1} h_a W'` with `h = (i Gamma_+, Gamma_-)`
the anti-Hermitian generators of Cl(0,10)), and `gamma_F t(v) = D_E` with `D_E = i gamma_F Gamma(v_+) - D_dir(v_-)`,
`D_E^2 = |G(v_+,v_+)| + |G(v_-,v_-)|`. Their 45 products are anti-Hermitian, commute with `J_+` and `J_-`, and consist
of the 21 compact bivectors and `chi_-` times the 24 non-compact ones: a compact `so(10)` preserving the datum. This
sharpens two sentences of S4, which remain true as written:
- S4 Sec. 9 "Clifford multiplication" and Rem. 7.4: "in the composition the fibre vectors act on `D_F` as
  `chi_+ Gamma(v)`, not as `Gamma(v)`". The operators `chi_+ Gamma_a` are in the menu but are not a Clifford
  representation of `V` (the two blocks commute; masses `| |v_+| +- |v_-| |`). The `t_a` are one, for the positive
  definite form.
- S4 after Cor. 4.3: "in the language of Spin(10) the menus are Sym^2(16) or Lambda^2(16); we do not use this." The
  `so(10)` in question is the one above, not the compact form of the `so(6,4)` generated by `i Gamma_a Gamma_b`,
  which does not commute with `J_+-`. (big.tex l. 4453 already says Spin(10) and Spin(6,4) are not symmetries of
  `D_F`.)
Not checked in the literature: whether this frame is in Bizi's thesis or Besnard-Brouder. It is elementary and is
probably implicit wherever the Lorentzian Standard Model is written with SO(10) labels. Do not present as a result
without that check. The datum `(J_-, gamma_F)` itself is Besnard-Brouder's and Bizi's, the composed structure
Barrett's [R: S4 "What is new"]; nothing here changes that.

**N2 (restatement, not new) [C: H; H].** "The working real structure is that of the compact form and commutes exactly
with the 21 Pati-Salam bivectors." True as computed, and it is the referee's sentence. But it is **not an independent
derivation of the compact subalgebra**: `chi_- J_+` is determined (up to phase) by the generators and the positive
form alone, as the antiunitary commuting with the Hermitian `Gamma_a` and anticommuting with the anti-Hermitian ones
[C: H]. It therefore commutes with a bivector exactly when the bivector is anti-Hermitian, and the 21 it commutes
with are, as a set, the 21 of S8 Prop. `prop:unitary`(ii) [C: H]. Both statements are consequences of the choice of
positive form; the reality condition adds no selection. Also, the property is frame-dependent: in S4's frame the
same real structure is `J_+`, which commutes with all 45 bivectors `Gamma_a Gamma_b`; what is invariant is that it
commutes with the 21 compact ones and that the other 24 generators of *its* `so(10)` are `chi_- Gamma_a Gamma_b`.

**N3 (restatement) [C: C, D].** "Different phases for the two blocks" is S4 Prop 4.4(a), proof: for `beta = gamma_F`
the generators of `V_+` are Krein-anti-self-adjoint and those of `V_-` Krein-self-adjoint.

**N4 (a characterisation; true as computed, weaker than it sounds) [C: G].** "Among S4's four Krein forms and all
antiunitary `J`, a supercharge with mass terms linear in psi from both blocks is self-adjoint with real masses only
for the positive form, and then admits exactly one reality condition, of square `+1`; this datum is unitarily
equivalent to `(J_-, gamma_F)`." The first half is S4 Thm 6.1(i) on a subspace; the second is N1. It is **not** "the
worldline singles out `(J_-, gamma_F)` among the eight": as the eight are written, none passes, because S4's `J_F`
are uniform on the generators and the worldline one is not.

**A correction to the pointer [I].** The referee's verdict (iii) says the signature enters "with the wrong real
structure for the bidoublet" and "lands on the record's real-mass-shell result". More exactly: the
`Spin(6,4)`-invariant real structures `J_+-` each accept one block (sextet with `J^2 = +1`, bidoublet with
`J^2 = -1`) when the mass term is linear in psi; S4's datum accepts both because its bidoublet term is not linear in
psi. No statement of `DISPOSITIONS_WL.txt` needs changing.

---

## 5. Limits

- **Computed:** everything tagged [C], in one explicit representation (Jordan-Wigner blocks; S4's graded product),
  with random vectors `v_+`, `v_-`, `k` (seed fixed), tolerance 1e-9. S4's stated properties of `J_+-`, the
  gradings, Prop 4.4(a), Lemma 5.3(a), Thm 7.1(a) and the normal form were re-verified first [C: A, B].
- **By hand:** uniqueness of each antiunitary up to phase (Schur's lemma on an irreducible Clifford module; the
  script finds one solution by projection and verifies it, it does not prove uniqueness); independence of
  representation; the reading of "Majorana condition" as commutation of `J_M (x) C_fin` with the composed operator.
- **Not checked:** the full 272-dimensional menus (S4's own script covers them; here only the ten vectors and a few
  named operators); curved base, connection, fluctuations; the Grassmann action for the worldline datum beyond the
  sign `kappa = -1`; three families; the literature for N1; the worldline path integral (only the operator
  statement).
- **Conventions on which the identification depends:** S4's product rule (the label `J_-` vs composed `J_+`, S4
  Rem. 7.3); the ungraded form A (in form B the positive form is `gamma^0 (x) gamma_F`); `beta_M = -gamma^0` (sign
  only); the polarisation `V = V_+ + V_-` (it defines `chi_+-`, the positive form and `W'`); the phase of each
  antiunitary. `W'` is a symmetry of the gradings and of the block even algebras, not of the generators `Gamma_A`:
  whether the two frames count as "the same datum" depends on whether the `Gamma_A` are part of the structure. In a
  spectral triple they are not; on the worldline they are.
- One instance, unrefereed. The block labels sextet / bidoublet are names of directions only.

---

## 6. Does anything belong in a paper?

Nothing needs to. If the author wants one sentence, the candidate is for S4, Section 9, bullet "Clifford
multiplication" (or Remark 7.4), after refereeing and after the literature check of N1:

> In the frame obtained from ours by the phase \(W'=\tfrac12(1+\chi_-)-\tfrac{i}{2}(1-\chi_-)\), which commutes with
> the three gradings and with the even Clifford algebras of the two blocks, the real structure \(J_+\) becomes
> \(\chi_-J_+\), the real structure of the positive definite form on \(V\), and the operators
> \(i\Gamma(v_+)+\Gamma(v_-)\) are admissible: the datum \((J_-,\gamma_F)\) contains Clifford multiplication for the
> compact form of the Clifford algebra, though not for \(\Cl(6,4)\) itself.

For S8 Remark 8.5 (the worldline form of (A2)) a possible clause, same conditions: "a mass term linear in the internal
odd coordinates is symmetric with real masses in both blocks only for the positive internal form, and its reality
condition is then that of the compact form; this is the Lorentzian datum of Section `fg:sub:finite` in another
frame." It adds a consequence of Proposition `prop:unitary`'s positive form, not an independent reason for the
compact algebra, and should not be worded as one.

Neither sentence was applied. No file outside this folder was touched.
