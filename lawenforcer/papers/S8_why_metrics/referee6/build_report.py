# Referee 6: assembles REFEREE6_S8_2026-11-18.txt and checks that every anchor occurs exactly once in
# tools/S8_src.tex (appendix anchors: in the part after \appendix).  py -3.11 build_report.py
import io, os, sys
here = os.path.dirname(os.path.abspath(__file__))
src = io.open(os.path.join(here, '..', 'tools', 'S8_src.tex'), encoding='utf-8', newline='').read()
assert '\r' not in src
main, app = src.split('\n\\appendix\n', 1)
a0 = src.index('\\begin{abstract}\n') + len('\\begin{abstract}\n'); a1 = src.index('\n\\end{abstract}')
ABSTRACT = src[a0:a1]

items = []          # (id, kind, where, problem, [(anchor, replacement, zone)], note)
def item(id_, where, problem, pairs, note=''):
    items.append((id_, where, problem, pairs, note))

# ------------------------------------------------------------------ MUST
item('M1', r'Proposition fib:prop:dual, last sentence of the statement ("In particular ... and the second for c>0")',
r'''FALSE FOR n = 3. The paragraph is stated for n >= 3. For n = 3 there are no graviton polarisations: N_k^perp/N_k = 0,
B^{-1} = c^{-1} G*_{-1} vanishes identically on every C_k (computed, exact), so "positive semidefinite on every C_k"
and "positive definite on N_k^perp/N_k" hold for BOTH signs of c. The appeal to Proposition prop:gaugestructure(iii)
gives the sign of c only when n(n-3)/2 > 0. Everything else in the paragraph is right for all n >= 3: Theorem
thm:gauge(a) is stated for indefinite g and n >= 3 and needs no symmetry; (ii) needs exactly "nondegenerate and
symmetric", which is what is assumed; c != 0 follows from nondegeneracy.''',
[(r'''the second for \(c>0\).''',
  r'''the second, when \(n\ge4\), for \(c>0\). For \(n=3\) there are no graviton polarisations, \(B^{-1}\) vanishes on
every \(C_k\), and the second condition holds for both signs of \(c\).''', 'main')])

item('M2', r'Theorem fib:thm:exchange, proof of (c): "The polynomial \Delta is irreducible, since ... So F=-c\,\Delta."',
r'''THE CONCLUSION IS RIGHT, THE ARGUMENT IS INCOMPLETE IN TWO PLACES.
(1) The reason given for irreducibility ("Delta(u,u)=0 and Delta(u,.) is a nonzero quadratic form for every u != 0")
excludes factors that depend on u alone or on v alone. It does not exclude a product of two factors of bidegree (1,1):
for g(u,u) != 0 the quadratic form Delta(u,.) on a three-dimensional space has rank two, so over C it IS a product of
two linear forms in v, for each fixed u. The missing step: Delta(u,u)=0 makes one (1,1) factor alternating, the
symmetry Delta(u,v)=Delta(v,u) then makes the other alternating, so Delta would be alpha(u^v) beta(u^v) with alpha,
beta linear on Lambda^2; but Delta(u,v) is the value at u^v of the form induced by g on Lambda^2 T_xX, which is
nondegenerate of rank three and so not a product of two linear forms. Irreducibility is needed over C, not over R.
(2) "F vanishes on an open set of regular points of Delta=0 and has the degree of Delta, so F = -c Delta" silently
uses: a real polynomial vanishing on a nonempty open set of REGULAR real points of the zero set of a polynomial that
is irreducible over C is divisible by it. That is true (the real points near a regular real point are Zariski dense in
the irreducible complex hypersurface) and should be said; without regularity or without irreducibility over C it is
false. The points are regular: at independent u, v the map (u,v) -> u^v is a submersion and the form on Lambda^2 has
nonzero differential at a nonzero null bivector.
Independent confirmation that does not use this argument: the conditions "Q = 0 on C_k x C_k" are linear in Q; for 28
rational null k the 36 x (28*9) system has rank >= 35 (rank mod a prime), and G*_{-1} is a solution, so the solution
space is exactly the line R G*_{-1} (ref6_source.py).''',
[(r'''hypersurface \(\Delta=0\). The polynomial \(\Delta\) is irreducible, since \(\Delta(u,u)=0\) and \(\Delta(u,\cdot)\) is
a nonzero quadratic form for every \(u\ne0\), and \(F\) has the same degree as \(\Delta\), two in \(u\) and two in
\(v\). So \(F=-c\,\Delta\).''',
  r'''hypersurface \(\Delta=0\). The polynomial \(\Delta\) is irreducible over \(\C\). A factor that depends on \(u\) alone, or on
\(v\) alone, would vanish at some complex \(u\ne0\) for every \(v\), or at some \(v\ne0\) for every \(u\), whereas
\(\Delta(u,\cdot)\) is a nonzero quadratic form for every \(u\ne0\), and \(\Delta\) is symmetric in \(u\) and \(v\). Of
two factors of bidegree \((1,1)\), one would be alternating because \(\Delta(u,u)=0\), and then so would the other,
because \(\Delta\) is symmetric. Then \(\Delta(u,v)\) would be a product of two linear forms in \(u\wedge v\), whereas it
is the value at \(u\wedge v\) of the form that \(g\) induces on \(\Lambda^2T_xX\), which has rank three. A polynomial
that vanishes on a nonempty open set of regular real points of the zero set of an irreducible polynomial is divisible
by it, and \(F\) has the bidegree of \(\Delta\), two in \(u\) and two in \(v\). So \(F=-c\,\Delta\) for a constant
\(c\).''', 'main')])

item('M3', r'Status table of the introduction ("Proved here in full" / "Proved here in outline" rows)',
r'''INCONSISTENT WITH THE SENTENCE BELOW IT AND INCOMPLETE. The table still lists "Theorem wn:thm:feynman, given
Proposition wn:prop:U" under proved in full and "Propositions wn:prop:U and type:time" under proved in outline, while
the paragraph below now says that Proposition wn:prop:U "is proved in full in Appendix app:comp" (it is: checked line
by line and by script). The two new numbered statements of Section 2, Proposition fib:prop:dual and Theorem
fib:thm:exchange, appear in no row. With M2 applied both are proved in full in the paper. Theorem wn:thm:six stays in
the outline row (its proof is the criterion plus tables that were computed), but the row should point at the
appendix.''',
[(r'''\ref{wn:lem:L}; Theorem~\ref{wn:thm:feynman}, given Proposition~\ref{wn:prop:U}; Theorem~\ref{mt:type} and the''',
  r'''\ref{wn:lem:L}; Proposition~\ref{wn:prop:U} (in Appendix~\ref{app:U}); Theorem~\ref{wn:thm:feynman};
Proposition~\ref{fib:prop:dual}; Theorem~\ref{fib:thm:exchange}; Theorem~\ref{mt:type} and the''', 'main'),
 (r'''Theorems~\ref{why:thm:natural}, \ref{why:thm:positivity} and~\ref{wn:thm:six}; Propositions~\ref{wn:prop:U}
and~\ref{type:time}\\''',
  r'''Theorems~\ref{why:thm:natural}, \ref{why:thm:positivity} and~\ref{wn:thm:six} (for the last, the tables are in
Appendix~\ref{app:six}); Proposition~\ref{type:time}\\''', 'main')])

item('M4', r'Definition wn:def:feynman: "The limit exists and does not depend on the direction of approach."  [item (g)(1)]',
r'''THE SENTENCE IS TRUE, FOR EVERY FEYNMAN STRUCTURE (indeed for every Lorentz-covariant polynomial of constant generic
rank), BUT THE PAPER GIVES NO REASON AND ITS OWN RECORD FILE SAYS THE OPPOSITE. Proof (mine, short): let r be the
generic rank. Lambda^r Pi(k') is a covariant polynomial with values in End(Lambda^r T), of rank one off the cone, with
image the Pluecker line of im Pi(k'). Divide by the highest power of <k',k'> dividing all its entries; the quotient
Omega is covariant and not identically zero on the cone (<k,k> is irreducible, so a polynomial vanishing on the real
cone is divisible by it). The zero set of Omega on the complex cone is closed, proper and invariant under the
complexified Lorentz group, which is transitive on nonzero complex null covectors; so it is empty away from 0. Hence
Omega(k) != 0 at every null k != 0; it is a limit of rank-one operators, so it has rank one, and its image is the
limit of the Pluecker lines from every direction, including directions tangent to the cone. Lorentz covariance is
essential; without it the statement is false (a rational map to a Grassmannian has indeterminacy in codimension two,
which a non-covariant family can place on the cone).
The record: rv_posthoc_output.txt prints "limit depends on direction" for 11 + 23 + 21 + 10 + 1 + 10 rank-dropping
solutions. That is an artefact of the test function limit_plane in rv_posthoc.py (eps = 1e-4, rank read off singular
values > 1e-7 s[0], three random directions): the singular values that vanish on shell are proportional to
<k',k'> = 2 eps <k,t> + eps^2 <t,t>, and fall below the threshold when <k,t> happens to be small, so one of the three
planes is read with rank 3 instead of 4 and the function returns "unstable". I reproduced this with the record's
function, copied verbatim, on EXACT structures on Lambda^2 + V_1 whose limit plane is known in closed form and is
the same for all directions: about 1 call in 900 is flagged (ref6_limit_record_test.py). The record calls the
function up to several hundred times per solution and accumulates the flags, which gives the observed fraction
(about 40 per cent). On Lambda^2 + V_1 and V_1 + V_1 + 2.1 all covariant structures are block sums, and their limit
planes can be written down: (cos th + sin th *)(k ^ V_1), k'^perp -> k^perp, R k; none depends on the direction. I did
not rerun the record's solver on its 60 solutions per module.
Use in the paper: Lemma wn:lem:L fixes one direction t and uses only that the limit along a line exists (stated
there: a rational one-parameter family of subspaces extends analytically); it uses the sentence only to speak of
"the" on-shell gauge plane. Theorem wn:thm:feynman does not use it at all: it assumes irreducibility, where the plane
is im Pi(k). Remark wn:rem:feynman uses it for the Maxwell + two-form example, where the limit is k ^ V_1 + R k by
inspection. So nothing depends on the unproved sentence, but it is a claim of the paper and should carry its proof.
The record line should be annotated as an artefact.''',
[(r'''The limit exists and does not depend on the direction of approach.''',
  r'''The limit exists and does not depend on the direction of approach. To see this, let \(r\) be the generic rank, and
divide the polynomial \(\Lambda^r\Pi(k')\), with values in \(\End(\Lambda^rT)\), by the highest power of
\(\langle k',k'\rangle\) that divides it. The quotient \(\Omega(k')\) is covariant and does not vanish identically on
the null cone. Its zeros on the complex null cone form a closed set invariant under the complexified Lorentz group,
which is transitive on the nonzero complex null covectors, so \(\Omega(k)\ne0\) for every null \(k\ne0\). Off the cone
\(\Omega(k')\) has rank one, and its image is the line \(\Lambda^r\operatorname{im}\Pi(k')\). So \(\Omega(k)\) has rank
one, and its image is the line of the limit plane.''', 'main')])

item('M5', r'Item (h): "lambda = -1/2" is a statement about the pair (form, gauge planes), not about (T,B). Three places.',
r'''By Remark app:rem:two (verified), a G_lambda for every lambda < -1/4 is the pull-back of a G_{-1/2} by the
Lorentz-equivariant automorphism E_beta of Sym^2 V_1, beta^2 = -1/(1+4 lambda). So:
 - As quadratic Lorentz modules, (Sym^2 V_1, a G_lambda), lambda < -1/4, a > 0, are ALL ISOMORPHIC. The first row of
   Theorem wn:thm:six ("a positive multiple of G_lambda, lambda < -1/4") is one isomorphism class, not a one-parameter
   family of different internal spaces. The row is correct as a condition on B for the fixed module Sym^2 V_1, and
   it is consistent with the remark; but the theorem never says that the parameter is removable.
 - With gauge planes of any origin, each such form has EXACTLY TWO admissible families, E_{+-beta}(k (.) V_1). Proof
   (mine): P is graded by H; dim P_0 = 1 by Lemma wn:lem:weights(ii); P_0 is a J-invariant null line of T_0, hence one
   of the two null lines of the helicity-zero plane (the helicity-two plane is definite and has no J-invariant
   line); P_{-a} is the annihilator of P_a; if P_{-2} = T_{-2} then N T_{-2} = T_{-1} is in P and N T_{-1}, which
   contains the helicity-two plane, would lie in the line P_0; so P_2 = T_2; if P_{-1} contained x = l (.) w != 0,
   then N_1 x and N_2 x, independent in T_0, would lie in P_0; so P_{-1} = 0 and P = T_{>0} + P_0. Hence on Y + 1 every
   admissible pair (B, {P_k}) is carried to (c G_{-1/2}, {k (.) V_1}) by an automorphism of the module.
 - Therefore "lambda = -1/2" has content only relative to an identification of T with Sym^2 V_1 that sends the gauge
   planes to k (.) V_1. Theorem A supplies it (phi_0; its statement says "pulled back by phi_0", correct, and the
   introduction's Theorem A says "under which", correct). Theorem wn:thm:feynman supplies it (E; the displayed
   formula is correct). NOT qualified: the introduction's Theorem B ("the internal space is the space of metric
   variations with B a positive multiple of G_{-1/2}"), the abstract ("with lambda=-1/2 and signature (6,4)") and
   the conclusion ("the DeWitt parameter is -1/2"). A careful reader can object that (T,B) alone does not know
   lambda. The helicity paragraph of Remark wn:rem:source ("it leaves every lambda < -1/4") reads as if a
   one-parameter freedom of the form survived; what survives is the choice of which automorphic image of the planes
   one calls k (.) V_1.
 Replacements: (a) a paragraph after Theorem wn:thm:six; (b) the introduction's Theorem B; (c) the helicity paragraph
 (this block also replaces its last sentence, see M10). The abstract is in M9 and the conclusion in S10.''',
[(r'''among them \(\Lambda^1\oplus\Lambda^2\), the de~Sitter and anti-de~Sitter module of Section~\ref{why:sub:where}.''',
  r'''among them \(\Lambda^1\oplus\Lambda^2\), the de~Sitter and anti-de~Sitter module of Section~\ref{why:sub:where}.

The first row of the table is one quadratic module, not a family. For \(\lambda<-1/4\) the form \(a\,G_\lambda\) is the
pull-back of \(a\,G_{-1/2}\) by an automorphism \(E_\beta\) of \(\Sym^2V_1\), which multiplies the trace part by a
number \(\beta\) with \(\beta^2=-1/(1+4\lambda)\) (Remark~\ref{app:rem:two}), and its admissible families of gauge planes
are the two families \(E_{\pm\beta}(k\odot V_1)\). So the value \(\lambda=-1/2\) is not a property of the pair \((T,B)\).
It is the parameter of \(B\) in the identification of \(T\) with \(\Sym^2V_1\) that takes the gauge planes to the planes
\(k\odot V_1\). Theorems~\ref{wn:thm:diffeo} and~\ref{wn:thm:feynman} supply that identification, as the orbit map
\(\varphi_0\) and as the isomorphism \(E\), and their statements of \(\lambda=-1/2\) are to be read with it.''', 'main'),
 (r'''space is the space of metric variations with \(B\) a positive multiple of \(G_{-1/2}\), of signature \((6,4)\), and''',
  r'''space is the space of metric variations: a Lorentz-equivariant isomorphism from \(\Sym^2T_x^*X\) onto \(T\), fixed by
the theory up to a factor, makes \(B\) a positive multiple of \(G_{-1/2}\), of signature \((6,4)\), and under it''', 'main'),
 (r'''module at once, for gauge planes of any origin. By Theorem~\ref{wn:thm:six} it leaves every \(\lambda<-1/4\), and it is
(N3a) for the planes \(k\odot V_1\) that fixes \(-1/2\). An equivalence principle for the internal field, read as
helicity two, is therefore again the graviton under another name.''',
  r'''module at once, for gauge planes of any origin. By Theorem~\ref{wn:thm:six} the form is then a positive multiple of
some \(G_\lambda\) with \(\lambda<-1/4\). These forms are one quadratic module up to the automorphisms \(E_\beta\)
(Remark~\ref{app:rem:two}), and the value \(-1/2\) is fixed by (N3a) for the planes \(k\odot V_1\), that is, only once
the gauge planes are named. To require physical modes of helicity two is therefore again to assume the graviton. An
equivalence principle would enter only through that helicity: universal coupling follows from helicity
two~\cite{Weinberg1964b}, and we know of no converse.''', 'main')])

item('M6', r'Introduction, after Theorem A: "we regard it as the stronger statement"',
r'''"STRONGER" IS THE WRONG WORD. Neither theorem implies the other (the next sentence says so), the premises are not
comparable as stated, and by both theorems they are equivalent after the fact given (A1), (A2), (A4): each implies
the common conclusion, and the conclusion satisfies both (S15). A statement that is logically equivalent to another
under the standing premises is not stronger than it. What is true: its premise does not name the internal field as
the metric, and its conclusion contains more (the operator). Also "does not name the metric" is loose: (A5') is
stated with the flat background metric (Lorentz covariance, null k, <k,k>).''',
[(r'''Theorem~\ref{intro:mainB} below does not name the metric, and we regard it as the stronger statement. Neither theorem''',
  r'''Theorem~\ref{intro:mainB} below does not assume that the internal field is the metric, and we regard it as the main
result. Neither theorem''', 'main')])

item('M7', r'Sentences elsewhere that still say the selection rests on Theorem A alone',
r'''After the reframing these read wrongly:
 (a) end of Section 2: "Apart from Theorem wn:thm:diffeo, which recovers the value through (P), the selection results
     of Sections sec:why--sec:global use only the sign" -- Section sec:widen lies in that range and contains Theorem
     wn:thm:feynman, which also recovers the value.
 (b) Section 8, below the table: "The selection rests on Theorem wn:thm:diffeo."
 (c) Remark why:rem:lookelsewhere, last sentence: same words. This sentence is generated by tools/assemble.py
     (REF_FIX, line 66, and DEDUPE, lines 87-88), not by S8_src.tex: change the string
     "the selection rests on Theorem~\\ref{wn:thm:diffeo}." to
     "the selection rests on Theorems~\\ref{wn:thm:feynman} and~\\ref{wn:thm:diffeo}." in all three places there.
 (d) Section scope:sub:bridge, first bullet: "This is Theorem intro:main, under its premises."''',
[(r'''Apart from Theorem~\ref{wn:thm:diffeo}, which recovers the value through (P), the selection results of''',
  r'''Apart from Theorems~\ref{wn:thm:diffeo} and~\ref{wn:thm:feynman}, which recover the value, the selection results of''', 'main'),
 (r'''direction. The selection rests on Theorem~\ref{wn:thm:diffeo}.''',
  r'''direction. The selection rests on Theorems~\ref{wn:thm:feynman} and~\ref{wn:thm:diffeo}, each under its premises.''', 'main'),
 (r'''is Theorem~\ref{intro:main}, under its premises.''',
  r'''is Theorem~\ref{intro:mainB} or Theorem~\ref{intro:main}, each under its premises.''', 'main')])

item('M8', r'README.md (not generated; block to append) and the title-page date',
r'''The README does not overstate what was refereed, but it is now WRONG ABOUT WHAT WAS DONE. Its last section says
"Not applied, the author's decision: presenting Theorem B as the main result", "Not addressed from the journal
report: its 3.1 ..., 3.5 (appendix with the computations)", and "Build: 45 pp". All three were overtaken by
tools/apply_lead_2026-11-18.py and tools/apply_appendix_2026-11-18.py, which the README does not mention. The header
still says "Draft of 17 November 2026, 36 pp". Append the block below (plain text, for README.md), and correct the
header line to "52 pp". The "Use of generative AI" section says "This paper was also read by such a referee"; that is
true of the paper as a whole and after this report it is true of today's additions; it does not say that the
corrections were re-read, and it should not.''',
[(r'''\date{Draft, 17 November 2026}''', r'''\date{Draft, 18 November 2026}''', 'main')],
note=r'''README block (append at the end of README.md):

## 18 Nov, last: Theorem B leads, the tension stated, Appendix A
- `tools/apply_lead_2026-11-18.py` (pre-copy `tools/S8_src_pre_lead_2026-11-18.tex`; author: "do whatever you think is
  best"): the Feynman form (Theorem B) leads in the abstract, the introduction and the conclusion (blocks E1-E3 of
  `REFEREE_SF.txt`; theorem letters kept); the tension between (A1)/(N0) and internal symmetry is stated in
  Section 1.5 and in the conclusion. This supersedes "Not applied" and the item 3.1 of "Not addressed" above.
- `tools/apply_appendix_2026-11-18.py` (pre-copy `tools/S8_src_pre_appendix_2026-11-18.tex`): new Appendix A, from
  `appendix_2026-11-18/` (drafted by a separate instance with `app_check.py`, 126 checks): full proof of
  Proposition 4.14 and the tables behind Theorems 4.3 and 4.15 and Lemma 4.4. This supersedes item 3.5 above.
- Sixth referee read (`REFEREE6_S8_2026-11-18.txt`, scripts in `referee6/`), on all of today's additions: source side,
  the lambda remark, the source and helicity remark, the lead, Appendix A. The mathematics stands. One clause false
  at n = 3, one incomplete step in the n = 3 proof, the status table, the meaning of "lambda = -1/2" (it is fixed
  only with the gauge planes), "stronger", and stale sentences are listed there. The record's "limit depends on
  direction" (rv_posthoc_output.txt) is an artefact of a rank threshold; the limit is proved direction-independent.
- Build before the sixth read: 52 pp, clean. Corrections from the sixth read: not yet applied / not re-read.''')

item('M9', r'Abstract: "The metric and the diffeomorphisms are conclusions"; "the conclusion is the same"; "with lambda=-1/2"; and the introduction, "the metric and the diffeomorphisms follow"',
r'''THREE INACCURACIES IN THE ABSTRACT, ONE IN THE INTRODUCTION.
 (a) "The metric and the diffeomorphisms are conclusions." The metric is not a conclusion: the flat Lorentzian metric
     at x is assumed throughout (the Lorentz group, null k, <k,k>, premise (A1)). What is concluded is that the
     internal field is a symmetric two-tensor, a metric perturbation, and that its gauge symmetry is that of the
     linearised diffeomorphisms. Same in the introduction: "the metric and the diffeomorphisms follow".
 (b) "the conclusion is the same" (Theorem A). It is not the same: Theorem A concludes the module, the planes and the
     form; it has no theory and so does not conclude "the theory is linearised gravity".
 (c) "with lambda=-1/2 and signature (6,4)": see M5; the parameter is defined with the gauge directions.
 Also: "Both statements concern free fields at a flat point" -- Theorem A concerns symbols, not free fields; and the
 abstract is 446 words, long for a journal (S6 gives a 300-word version that contains these corrections; if S6 is
 adopted, skip the four blocks here except the last, which is in the introduction).''',
[(r'''are null, the internal space is the space of metric variations, with \(\lambda=-1/2\) and signature \((6,4)\), and''',
  r'''are null, the internal space is the space of metric variations with the gauge directions of the diffeomorphisms, its
form is the DeWitt form with \(\lambda=-1/2\), of signature \((6,4)\), and''', 'main'),
 (r'''the theory is linearised gravity. The metric and the diffeomorphisms are conclusions. The premise is not a''',
  r'''the theory is linearised gravity. That the internal field is a metric perturbation, and that its gauge symmetry is
that of the diffeomorphisms, are conclusions. The premise is not a''', 'main'),
 (r'''those of the diffeomorphisms acting on the section built from the metric, the conclusion is the same. That premise''',
  r'''those of the diffeomorphisms acting on the section built from the metric, the internal space and its form are the
same. That premise''', 'main'),
 (r'''is close to the conclusion. We derive neither premise. Both statements concern free fields at a flat point; curved''',
  r'''is close to the conclusion. We derive neither premise. Both statements concern symbols or free fields at a flat point; curved''', 'main'),
 (r'''symmetry, and the metric and the diffeomorphisms follow. In the other, the gauge directions of the internal space are''',
  r'''symmetry, and the space of metric variations and the linearised diffeomorphisms follow. In the other, the gauge
directions of the internal space are''', 'main')])

item('M10', r'Remark wn:rem:source, the unrefereed paragraph "The same holds for a premise on the helicity", last sentence',
r'''The factual claims of the paragraph are right:
 - only Y + 1 among the eleven modules has a vector of helicity two and boost weight zero (computed on all eleven,
   explicit generators; and by hand: m_1 = m_2 = +-1 needs j_1, j_2 >= 1 integral, so (1,1) is the only type of
   dimension <= 10; W = (2,0)+(0,2) has m_2 = 0);
 - Lemma wn:lem:weights(i) does put the physical modes in weight zero and makes Q a sum of helicity sectors, and
   Q = (P_0^perp cap T_0)/P_0 by (iii), so a helicity-two mode in Q needs a helicity-two vector in T_0; this uses
   (N3a), (N3b+) and equivariance of the planes, nothing about their origin: "for gauge planes of any origin" is
   right; (N2) is used for the dimension ten and should be named;
 - Theorem wn:thm:six leaves a G_lambda, lambda < -1/4: right, but see M5: these are one module, and what (N3a) for
   k (.) V_1 fixes is the form relative to named planes.
 THE LAST SENTENCE IS NOT DEFENSIBLE AS WRITTEN: "An equivalence principle for the internal field, read as helicity
 two, is therefore again the graviton under another name." An equivalence principle is a statement about couplings
 (universality), not about helicity. Weinberg 1964 goes from helicity two (with Lorentz invariance of the S-matrix)
 to universal coupling, not back, and the converse is false as a statement about universality alone: a massless
 scalar coupled to the trace of the energy-momentum tensor (Nordstrom) couples universally to massive matter. So
 "read as helicity two" imports the conclusion into the reading. What the paragraph establishes is narrower and is
 enough: a helicity-two premise names the graviton. The replacement is the third block of M5 (same anchor; it is
 listed there because the two corrections touch adjacent sentences).''', [])

# ------------------------------------------------------------------ SHOULD
item('S1', r'Remark wn:rem:source, helicity paragraph, first sentence',
r'''Name the premises used: the dimension comes from (N2).''',
[(r'''The same holds for a premise on the helicity. Among the eleven modules only \(Y\oplus\mathbf1\) has a vector of''',
  r'''The same holds for a premise on the helicity. Among the eleven modules of dimension ten, which is the dimension that
(N2) gives, only \(Y\oplus\mathbf1\) has a vector of''', 'main')])

item('S2', r'Remark rem:lambda: "these forms are the restrictions of exactly one form on V^*"',
r'''True for n >= 4 only (Theorem fib:thm:exchange(b)); the remark is otherwise written for general n ("the sign of
1+n lambda"). For n = 3 the forms R_k vanish and the k-independent forms are the line c G*_{-1}. The rest of the
remark is right and does reconcile "invisible on shell" with the theorem: the on-shell data determine the form on
V^*, they do not require the field-space metric to be its inverse.''',
[(r'''conserved sources \(C_k\) and nothing more. The theorem says that these forms are the restrictions of exactly one''',
  r'''conserved sources \(C_k\) and nothing more. The theorem says that, for \(n\ge4\), these forms are the restrictions of exactly one''', 'main')])

item('S3', r'Lemma wn:lem:reach, statement and proof  [item (g)(2)]',
r'''THE STATEMENT IS CORRECT AS WORDED GIVEN THE STANDING HYPOTHESIS, which is declared before the lemma ("Standing
hypothesis: ..." and "Under the hypothesis, the symbol of order j+1 ..."). But the lemma is cited on its own (status
paragraph, proof of Theorem A, appendix), its first sentence lists types with |a-b| <= 1, which includes (1,0), and
"never reached" for Lambda^2 is then true only because phi_0 vanishes on Lambda^2 V_1: Hom_L(V_1 (x) V_1, Lambda^2)
is two-dimensional (xi ^ k and its dual) with a four-dimensional span at null k (recomputed: (2,4)). The statement
should say so. In the proof, "where phi_0 vanishes on it" is ambiguous: "it" must be Lambda^2 V_1 inside the SOURCE
V_1 (x) V_1, not the target type.''',
[(r'''\(V_1\) is reached at \(j=1\), by \(\langle k,\xi\rangle k\), of dimension one. \(\Lambda^2\), \(W\), \(M\) and
\(S_3\) are never reached.''',
  r'''\(V_1\) is reached at \(j=1\), by \(\langle k,\xi\rangle k\), of dimension one. \(W\), \(M\) and \(S_3\) are never
reached. \(\Lambda^2\) is not reached under the standing hypothesis: the types allow it at \(j=0\) only, through
\(\xi\otimes k\mapsto\xi\wedge k\) and its dual, and \(\varphi_0\) vanishes on \(\Lambda^2V_1\).''', 'main'),
 (r'''\(\Lambda^2\) could only occur at \(j=0\), where \(\varphi_0\) vanishes on it.''',
  r'''\(\Lambda^2\) could only occur at \(j=0\), as the image of \(\Lambda^2V_1\subset V_1\otimes V_1\), on which \(\varphi_0\)
vanishes by the standing hypothesis.''', 'main')])

item('S4', r'Proposition wn:prop:U, statement',
r'''A Feynman structure on (T,B) has B Pi symmetric by Definition wn:def:feynman. The statement first quantifies over
"every Feynman structure ... for any nondegenerate invariant form B" and then says "B Pi is symmetric exactly when
...", which is circular as worded. The appendix proves the right thing (Step 2 "uses neither B nor the symmetry of
B Pi"). State it that way.''',
[(r'''On \((\Sym^2V_1,B)\), for any nondegenerate invariant form \(B\), every Feynman structure of generic rank four is
\(E_\beta\,\Pi_{\rm dD}\,E_\beta^{-1}\), where \(E_\beta\) is the automorphism that multiplies the trace part by
\(\beta\ne0\). All of them are irreducible, and \(B\,\Pi\) is symmetric exactly when''',
  r'''On \(\Sym^2V_1\), every Lorentz-covariant polynomial \(\Pi(k)\) of degree two with
\(\Pi(k)^2=\langle k,k\rangle\Pi(k)\) and generic rank four is
\(E_\beta\,\Pi_{\rm dD}\,E_\beta^{-1}\), where \(E_\beta\) is the automorphism that multiplies the trace part by
\(\beta\ne0\). All of them have rank four at every \(k\ne0\), and for a nondegenerate invariant form \(B\), \(B\,\Pi\) is
symmetric exactly when''', 'main')])

item('S5', r'Section fib:sub:source, first limiting remark: "For a nondegenerate symmetric form the rank is enough"',
r'''Enough up to a nonzero factor: the rank gives (P), hence B = c G_{-1/2} with c != 0; the sign needs positivity (n >= 4)
and the factor the normalisation.''',
[(r'''nondegenerate symmetric form the rank is enough, by Proposition~\ref{fib:prop:dual}. Second, positivity without the''',
  r'''nondegenerate symmetric form the rank is enough, up to a nonzero factor, by Proposition~\ref{fib:prop:dual}. Second, positivity without the''', 'main')])

item('S6', r'Abstract: length and the order "first/second"',
r'''446 words. The abstract calls the Feynman form "the first" and the diffeomorphism form "the second"; the body calls
the Feynman form "a second form" (introduction, title of Section wn:sub:feynman, title of Remark wn:rem:feynman) and
letters it B. Use "In one ... In the other", as the introduction does. A shorter abstract (about 300 words) with the
corrections of M9 and M5 follows; it replaces the whole body of the abstract environment (the anchor is the present
abstract, printed in full so that the count can be checked). It is self-consistent with the body as far as I can
check: six modules (Theorem wn:thm:six), the two premises, the Maxwell + two-form caution, flat point, the listed
consequences and gaps. If only the order is to be fixed, replace "In the first," by "In one," and "In the second,"
by "In the other," (each occurs once in S8_src.tex).''',
[('@@ABSTRACT@@',
  r'''One generation of quarks and leptons, with a right-handed neutrino, is a half-spinor of a ten-dimensional quadratic
space. The space of metric variations at a point of a four-dimensional Lorentzian spacetime is also ten-dimensional,
and its DeWitt form has signature \((6,4)\), with compact type Pati--Salam. This correspondence is known. We ask which
premises distinguish the space of metrics from the other ten-dimensional spaces that could carry one generation. If
one generation is a half-spin module of a quadratic space, that space has dimension ten and signature \((6,4)\),
\((4,6)\) or definite. Null gauge directions with positive physical modes do not single out the space of metrics:
exactly six ten-dimensional bosonic Lorentz modules admit them, the module of the de~Sitter and anti-de~Sitter
algebras among them. Our main results are two conditional uniqueness theorems, for symbols or free fields at a flat
point. In one, the gauge directions are those of a free, massless, second-order gauge theory with an irreducible
gauge symmetry and no field absent from the action, in a Feynman gauge whose kinetic form is the internal form. Then
the internal space is the space of metric variations with the gauge directions of the diffeomorphisms, its form is
the DeWitt form with \(\lambda=-1/2\), and the theory is linearised gravity. The premise is not a consistency
condition: a Maxwell field with a two-form field is a healthy theory that it excludes. In the other, the gauge
directions are assumed to be null and to be those of the diffeomorphisms, and the internal space and its form are the
same; that premise is close to the conclusion. We derive neither premise, and we do not treat curved backgrounds or
interactions. The signature has known consequences: the compact type is Pati--Salam, a half-spinor is one generation
with the observed hypercharges, and reflection of the metric acts as left--right parity. The characterisation supplies
no gauge fields, no vacuum, no couplings and no number of families, and it does not explain why the physical fermions
should be spinors of this space.''', 'main')])

item('S7', r'Introduction, status paragraph: "Where a statement does, it says so."',
r'''The sentence has lost its antecedent (it referred to dependence on the four unpublished references and now follows
two sentences about the appendix). Theorem B does not depend on the unpublished references either (Proposition
prop:gaugestructure is proved here; Theorem thm:gauge is not used in its proof).''',
[(r'''Theorem~\ref{intro:main} depends on them. Theorem~\ref{intro:mainB} uses in addition''',
  r'''Theorem~\ref{intro:main} or of Theorem~\ref{intro:mainB} depends on them; where another statement does, it says so.
Theorem~\ref{intro:mainB} uses in addition''', 'main'),
 (r'''Theorem~\ref{wn:thm:feynman} and the intertwiners of Lemma~\ref{wn:lem:reach}. Where a statement does, it says
so. The research record''',
  r'''Theorem~\ref{wn:thm:feynman} and the intertwiners of Lemma~\ref{wn:lem:reach}. The research record''', 'main')])

item('S8', r'Introduction, the tension paragraph: "selected by a polarisation, which needs an observer (Definition type:polarisation)"',
r'''Checked against the body. "No part of so(6,4) commutes with the Lorentz image": TRUE (the centraliser is
(Lambda^2(Y+1))^L = 0, since Y is absolutely irreducible of orthogonal type and Y (x) 1 has no invariant; the same
sentence is in Section scope:sub:bridge). "shares with the fibre its Clifford module and an isomorphism class, and
nothing else": this is the sentence of Section scope:sub:bridge, quoted correctly, and it is there conditional on
"With an independent connection", which the introduction renders as "After that separation": acceptable. "A
Pati--Salam group acting on the fibre would act on the graviton polarisations, so its bundle is taken to be separate
(Remark wn:rem:status)": matches the remark. NOT accurate: "a polarisation, which needs an observer (Definition
type:polarisation)". The definition does not mention an observer; the text after it says that an observer supplies
one. And a polarisation does not need an observer: any G-orthogonal splitting into definite parts is one. What is
true and is the point: no polarisation is Lorentz invariant (the invariant subspaces are 0, R g, V_0 and V, and V_0
is indefinite), so choosing one breaks the Lorentz symmetry, and an observer is the natural datum that supplies
one.''',
[(r'''polarisation, which needs an observer (Definition~\ref{type:polarisation}). A Pati--Salam group acting on the fibre''',
  r'''polarisation (Definition~\ref{type:polarisation}), and no polarisation is Lorentz invariant: an observer supplies one.
A Pati--Salam group acting on the fibre''', 'main')])

item('S9', r'"the property that selects the space of metrics is the property that severs ..." (introduction and conclusion)',
r'''The Lorentz action (N0) does not select the space of metrics: it is one premise of six, and five rivals satisfy it.
It is the premise that makes the internal space spacetime-supplied. "Selects" overstates, twice.''',
[(r'''an isomorphism class, and nothing else (Section~\ref{scope:sub:bridge}). So the property that selects the space of
metrics is the property that severs its physical link to the gauge group. The statement that the internal space is''',
  r'''an isomorphism class, and nothing else (Section~\ref{scope:sub:bridge}). So the property that separates the space of
metrics from the internal space of ordinary unification is the property that severs its physical link to the gauge
group. The statement that the internal space is''', 'main'),
 (r'''(Sections~\ref{intro:sub:not} and~\ref{scope:sub:bridge}). The property that selects the space of metrics is the
property that severs its link to the gauge group.''',
  r'''(Sections~\ref{intro:sub:not} and~\ref{scope:sub:bridge}). The property that separates the space of metrics from an
ordinary internal space is the property that severs its link to the gauge group.''', 'main')])

item('S10', r'Conclusion: "the DeWitt parameter is -1/2" and the second agenda question',
r'''(a) See M5. (b) With Theorem B leading, the second question of the agenda should name its premise too; as written
the agenda asks only for the premise of Theorem A.''',
[(r'''DeWitt parameter is \(-1/2\), the signature is \((6,4)\), the compact type is Pati--Salam, reflection is left--right''',
  r'''DeWitt parameter is \(-1/2\) in the identification that takes the gauge directions to those of the diffeomorphisms,
the signature is \((6,4)\), the compact type is Pati--Salam, reflection is left--right''', 'main'),
 (r'''should the pure-gauge directions of the internal space be those of the diffeomorphisms and of nothing else? Why should the fermions of nature''',
  r'''should the pure-gauge directions of the internal space be those of an irreducible free gauge theory whose kinetic form
is the internal form, or those of the diffeomorphisms and of nothing else? Why should the fermions of nature''', 'main')])

item('S11', r'Appendix app:conv: "as the real forms of Sym^n C^2"',
r'''M, S_3 and W are the underlying real modules (realifications) of Sym^n C^2, n = 1, 3, 4, not real forms: these
complex modules of sl(2,C) regarded as a real algebra have no invariant real structure.''',
[(r'''\(S_3\) and \(W\) as the real forms of \(\Sym^n\C^2\) with \(n=1,3,4\), where rotations act by \(-i\sigma_a/2\) and''',
  r'''\(S_3\) and \(W\) as the underlying real modules of \(\Sym^n\C^2\) with \(n=1,3,4\), where rotations act by \(-i\sigma_a/2\) and''', 'app')])

item('S12', r'Remark wn:rem:feynman, after the added sentences: "A / theory with a field absent ... is excluded in the same way."',
r'''The added sentences [item (d)] are correct (recomputed: on Lambda^2 + V_1 with <,> on Lambda^2 and -<,> on V_1 the
on-shell plane k ^ V_1 + R k has dimension 4, dim(P cap P^perp) = 3, B^{-1} on the annihilator has eigenvalues
(0,0,0,1,1,1): positive semidefinite of rank 3, while dim T - 2 dim P = 2). But they were inserted before "A theory
with a field absent from its action ... is excluded in the same way", whose "same way" referred to "by
irreducibility, not by unitarity" and now follows a sentence about a count; and the source has a stray line break
after "A".''',
[(r'''A
theory with a field absent from its action, such as the scalar shifts of Remark~\ref{wn:rem:premise}, is excluded in
the same way.''',
  r'''A theory with a field absent from its action, such as the scalar shifts of Remark~\ref{wn:rem:premise}, is also
excluded by irreducibility.''', 'main')])

item('S13', r'Section fib:sub:source, after the theorem: "In a covariant gauge the numerator of the propagator differs ..."',
r'''Right in substance. In a general covariant gauge the gauge terms carry extra inverse powers of <k,k> (k_mu k_rho
eta_nu sigma/<k,k>, k k k k/<k,k>^2), so "the numerator" is not a polynomial object there; the statement is about the
propagator, and about its residue on C_k x C_k. The massive coefficient -1/(n-1) and "G*_{-1/(n-1)} is the inverse
of G_{-1}" are right (mu = -lambda/(1+n lambda) at lambda = -1; computed).''',
[(r'''numerator of the propagator differs from \(G^*_{-1/(n-2)}\) by terms with a factor \(k\) on a free index, which vanish''',
  r'''propagator differs from \(G^*_{-1/(n-2)}/\langle k,k\rangle\) by terms with a factor \(k\) on a free index, which vanish''', 'main')])

item('S14', r'Title of Section 4 and "second form"',
r'''The section title names the premise of Theorem A only, and the section now carries the lead theorem. The subsection
title "A second form: gauge planes of a free gauge theory" and the remark title "What the second form does and does
not do" are consistent with the order of the body (A, then B) and can stay if the abstract says "In one ... In the
other" (S6). Remark wn:rem:premise, Remark wn:rem:status and the first paragraph of Remark wn:rem:feynman read
correctly after the reframing; I found nothing to change in them. The table of Section 8 (row "Uniqueness") is
correct as it stands.''',
[(r'''\section{Diffeomorphisms as the only gauge redundancy}\label{sec:widen}''',
  r'''\section{The gauge directions: diffeomorphisms, or a free gauge theory}\label{sec:widen}''', 'main')])

item('S15', r'Introduction: "Neither theorem is a corollary of the other: Theorem A assumes no dynamics, and Theorem B assumes no diffeomorphisms."',
r'''True as stated: Theorem A has no action and no operator, Theorem B no diffeomorphism action, and neither set of
premises yields the other without the corresponding theorem. But the reader should be told the complementary fact,
which bears on "stronger" (M6): given (A1), (A2), (A4) the two premises are equivalent after the fact. (A3)+(A5) give
T = Sym^2 V_1, P_k = k (.) V_1, B = c G_{-1/2}, on which Pi_dD is an irreducible Feynman structure with these planes,
so (A5') holds; (A5') gives the same triple up to E, and the planes E(k (.) V_1) are the symbols of the
diffeomorphisms on the bundle of symmetric two-tensors at the section g, so (A3)+(A5) hold in that identification.''',
[(r'''is a corollary of the other: Theorem~\ref{intro:main} assumes no dynamics, and Theorem~\ref{intro:mainB} assumes no
diffeomorphisms.''',
  r'''is a corollary of the other: Theorem~\ref{intro:main} assumes no dynamics, and Theorem~\ref{intro:mainB} assumes no
diffeomorphisms. Given (A1), (A2) and (A4), the two sets of premises are nevertheless equivalent after the fact: each
implies the common conclusion, and the conclusion of each satisfies the premises of the other, once \(T\) is identified
with \(\Sym^2T_x^*X\) by the isomorphism of that conclusion.''', 'main')])

# ------------------------------------------------------------------ check anchors
problems = []
for id_, where, problem, pairs, note in items:
    for a, b, zone in pairs:
        anchor = ABSTRACT if a == '@@ABSTRACT@@' else a
        n_all = src.count(anchor)
        n_zone = (app if zone == 'app' else main).count(anchor)
        if n_all != 1 or n_zone != 1:
            problems.append((id_, n_all, n_zone, anchor[:70]))
        if anchor == b:
            problems.append((id_, 'no change', 0, anchor[:70]))
if problems:
    for p in problems: print('ANCHOR PROBLEM', p)
    sys.exit(1)
print('all', sum(len(i[3]) for i in items), 'anchors occur exactly once in tools/S8_src.tex')

def blocks(pairs):
    out = []
    for n, (a, b, zone) in enumerate(pairs, 1):
        anchor = ABSTRACT if a == '@@ABSTRACT@@' else a
        out.append(f'  --- block {n}: REPLACE (exact text, occurs once in tools/S8_src.tex' + (', after \\appendix' if zone == 'app' else '') + ') ---')
        out.append('<<<<<<< OLD'); out.append(anchor); out.append('======='); out.append(b); out.append('>>>>>>> NEW')
    return '\n'.join(out)

head = io.open(os.path.join(here, 'report_head.txt'), encoding='utf-8').read().replace('\r\n', '\n')
tail = io.open(os.path.join(here, 'report_tail.txt'), encoding='utf-8').read().replace('\r\n', '\n')
body = []
body.append('=' * 118 + '\n3. MUST ITEMS\n' + '=' * 118 + '\n')
for id_, where, problem, pairs, note in items:
    if id_ == 'S1':
        body.append('=' * 118 + '\n4. SHOULD ITEMS\n' + '=' * 118 + '\n')
    body.append(f'{id_}. {where}\n\n{problem}\n')
    if pairs: body.append(blocks(pairs) + '\n')
    if note: body.append(note + '\n')
    body.append('-' * 118 + '\n')
out = head + '\n' + '\n'.join(body) + '\n' + tail
io.open(os.path.join(here, '..', 'REFEREE6_S8_2026-11-18.txt'), 'w', encoding='utf-8', newline='\n').write(out)
print('written', len(out), 'characters')
